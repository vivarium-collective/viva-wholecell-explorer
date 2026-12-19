"""How a recorded run was launched, so one of its generations can be run again the same way.

No runner and no option is named here. In order of strength:

1. **The study's launch recipe.** A study runs its bespoke scripts from
   ``study.yaml canonical_runs[]`` -- ``{name, script, args, env}``, run as
   ``python <script> <args>`` from the workspace root by ``/viva:study run-script``.
   The entry whose ``--experiment-id`` is the run's is the run's own command line.
   It is a recipe, written by hand, so it is checked against what the run recorded
   (its ``run_config`` and ``run_identity.env``); if they disagree it is not used for
   an exact replay.
2. **The run's own record**, for a run with no recipe: the runner is the script, at
   the run's commit, that writes ``<id>_summary.json`` and whose options cover the
   run's ``run_config``; its command is rebuilt from ``run_config``. Options the run
   did not record are named.

Either way the replay is the runner's own command for one generation: started from
the saved state before it, written into the replay's own folders, never filed as a
study run. Everything else passes through unchanged, so an option added to a runner
later, or a new runner that keeps the same contract, needs no change here.

A runner is replayable when it takes ``--resume-dill``/``--start-gen``/
``--generations`` and the output options below, and runs each generation in a
``_run_gen`` function the recorder attaches to.
"""
from __future__ import annotations

import ast
import shlex
from pathlib import Path

# what a one-generation replay sets itself, whatever the run's command said
OVERRIDES = ("--cache-dir", "--out-dir", "--dill-dir", "--experiment-id", "--generations",
             "--start-gen", "--resume-dill")
# what a runner must take for one generation to be started from a saved state
NEEDS = ("--cache-dir", "--out-dir", "--experiment-id", "--generations", "--start-gen", "--seed",
         "--resume-dill", "--dill-dir")
# what only files a run somewhere: never passed (a replay must not register as a study run)
BOOKKEEPING = ("--study-dir", "--spec-id", "--dry-run")
# run_config keys that are not options the run was launched with, or that a replay sets itself
_NOT_OPTIONS = {"out_dir", "experiment_id", "dill_dir", "study_dir", "spec_id", "dry_run"}


# --------------------------------------------------------------------------- #
# a runner's options, from its source
# --------------------------------------------------------------------------- #

def runner_options(source: str) -> dict:
    """The command-line options a runner declares (``add_argument("--x", ...)``), read from its
    source without running it: ``{"--x": {"dest", "flag", "default", "append"}}``, plus
    ``"_run_gen"``: whether it has the generation loop a replay attaches its recorder to."""
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return {}
    out, has_loop = {}, False
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) and node.name == "_run_gen":
            has_loop = True
        if not (isinstance(node, ast.Call) and getattr(node.func, "attr", None) == "add_argument"):
            continue
        names = [a.value for a in node.args if isinstance(a, ast.Constant) and isinstance(a.value, str)]
        long = next((n for n in names if n.startswith("--")), None)
        if not long:
            continue
        kw = {k.arg: k.value for k in node.keywords}
        const = lambda k: kw[k].value if isinstance(kw.get(k), ast.Constant) else None  # noqa: E731
        action = const("action")
        out[long] = {"dest": const("dest") or long[2:].replace("-", "_"),
                     "flag": action in ("store_true", "store_false"), "append": action == "append",
                     "default": const("default") if "default" in kw else (False if action == "store_true" else None)}
    return {"_run_gen": has_loop, **out} if out else {}


def parse_args(args: list, options: dict) -> list:
    """A command's arguments as ``[(option, value or None)]`` by the runner's own options.
    Raises ValueError on an option the runner doesn't take."""
    out, i, args = [], 0, [str(a) for a in args]
    while i < len(args):
        tok = args[i]
        if not tok.startswith("--"):
            raise ValueError(f"unexpected argument {tok!r}")
        opt, _, val = tok.partition("=")
        if opt not in options or opt == "_run_gen":
            raise ValueError(f"the runner takes no {opt}")
        if options[opt]["flag"]:
            out.append((opt, None))
        elif val:
            out.append((opt, val))
        else:
            i += 1
            if i >= len(args):
                raise ValueError(f"{opt} has no value")
            out.append((opt, args[i]))
        i += 1
    return out


# --------------------------------------------------------------------------- #
# the study's launch recipe
# --------------------------------------------------------------------------- #

def workspace_of(path) -> "tuple[Path, Path] | None":
    """(workspace root, its studies folder) for a run folder: the nearest ``workspace.yaml``
    above it, resolved as every viva tool resolves it (``viva_workspace.WorkspacePaths``);
    without that package, its ``layout.studies`` (default ``studies``)."""
    p = Path(path).resolve()
    root = next((b for b in (p, *p.parents) if (b / "workspace.yaml").is_file()), None)
    if root is None:
        return None
    try:
        from viva_workspace import WorkspacePaths
        return root, Path(WorkspacePaths.load(root).studies)
    except Exception:                       # noqa: BLE001 -- not installed, or an older layout
        import yaml
        try:
            y = yaml.safe_load((root / "workspace.yaml").read_text(encoding="utf-8")) or {}
        except (OSError, yaml.YAMLError):
            y = {}
        return root, root / (((y.get("layout") or {}).get("studies")) or "studies")


_RECIPES: dict = {}


def _recipes_in(study_yaml: Path) -> list:
    """The canonical_runs entries of one study.yaml (memoized by mtime)."""
    import yaml
    try:
        key = (str(study_yaml), study_yaml.stat().st_mtime_ns)
    except OSError:
        return []
    if key not in _RECIPES:
        text = study_yaml.read_text(errors="replace", encoding="utf-8")
        entries = []
        if "canonical_runs:" in text:
            try:
                entries = (yaml.safe_load(text) or {}).get("canonical_runs") or []
            except yaml.YAMLError:
                entries = []
        _RECIPES[key] = [e for e in entries if isinstance(e, dict) and e.get("script")]
    return _RECIPES[key]


def _arg(args, opt):
    args = [str(a) for a in args or []]
    for i, a in enumerate(args):
        if a == opt and i + 1 < len(args):
            return args[i + 1]
        if a.startswith(opt + "="):
            return a.split("=", 1)[1]
    return None


def launch_recipe(lineage, experiment_id: str) -> "dict | None":
    """The study recipe that launched this run: the ``canonical_runs`` entry, in the run's
    workspace, whose ``--experiment-id`` is the run's. ``{study, name, script, args, env, root,
    file}``; ``{"ambiguous": [...]}`` when several studies claim it; None when none does."""
    ws = workspace_of(lineage)
    if ws is None or not ws[1].is_dir():
        return None
    root, studies = ws
    hits = []
    for sy in sorted(studies.glob("*/study.yaml")):
        for e in _recipes_in(sy):
            if _arg(e.get("args"), "--experiment-id") == experiment_id:
                hits.append({"study": sy.parent.name, "name": e.get("name"), "script": str(e["script"]),
                             "args": [str(a) for a in e.get("args") or []],
                             "env": {str(k): str(v) for k, v in (e.get("env") or {}).items()},
                             "root": str(root), "file": str(sy)})
    if len(hits) > 1:
        same = all((h["script"], h["args"], h["env"]) == (hits[0]["script"], hits[0]["args"], hits[0]["env"])
                   for h in hits)
        if not same:
            return {"ambiguous": [f"{h['study']}: {h['name']}" for h in hits]}
    return hits[0] if hits else None


def _same(a, b) -> bool:
    if a == b:
        return True
    try:
        return float(a) == float(b)
    except (TypeError, ValueError):
        return str(a) == str(b)


def _same_path(a, b, root: Path, run_dir) -> bool:
    from viva_wholecell_explorer.replays import resolve_run_path
    if a is None or b is None:
        return a is None and b is None
    if str(a) == str(b):
        return True
    ra = Path(a) if Path(a).is_absolute() else Path(root) / a
    rb = resolve_run_path(b, run_dir)
    try:
        return ra.resolve() == Path(rb).resolve()
    except OSError:
        return str(a) == str(b)


def check_recipe(recipe: dict, options: dict, cfg: dict, recorded_env, run_dir) -> list:
    """Where a recipe disagrees with what the run recorded: ``[str]``, empty when it agrees.
    Every option the recipe sets that the run's ``run_config`` also holds must match it; every
    option the run recorded a non-default value for must be in the recipe; perturbations must
    match exactly; and if the run recorded its settings, the recipe's env must be those."""
    from viva_wholecell_explorer.replays import is_replayable_setting
    try:
        parsed = parse_args(recipe["args"], options)
    except ValueError as e:
        return [f"its args don't parse with the runner's options ({e})"]
    root, bad = Path(recipe["root"]), []
    given, pert = {}, {}
    for opt, val in parsed:
        o = options[opt]
        if opt == "--perturbation":
            k, _, v = (val or "").partition("=")
            pert[k] = v
        elif o["append"]:
            given.setdefault(o["dest"], []).append(val)
        else:
            given[o["dest"]] = True if o["flag"] else val
    rec_pert = cfg.get("perturbations") or {}
    if set(pert) != set(rec_pert) or any(not _same(pert[k], rec_pert[k]) for k in pert):
        bad.append(f"perturbations: the recipe has {pert or 'none'}, the run recorded {rec_pert or 'none'}")
    for opt, o in options.items():
        if opt in ("_run_gen", "--perturbation") or opt in BOOKKEEPING:
            continue
        d = o["dest"]
        if d in _NOT_OPTIONS or d not in cfg:
            continue
        mine, theirs = given.get(d, o["default"]), cfg[d]
        if theirs is None and mine is None:
            continue
        ok = (_same_path(mine, theirs, root, run_dir) if d in ("cache_dir", "resume_dill") and mine and theirs
              else _same(mine, theirs))
        if not ok:
            bad.append(f"{opt}: the recipe has {mine!r}, the run recorded {theirs!r}")
    if isinstance(recorded_env, dict):
        a = {k: v for k, v in recipe["env"].items() if is_replayable_setting(k)}
        b = {k: str(v) for k, v in recorded_env.items() if is_replayable_setting(k)}
        for k in sorted(set(a) | set(b)):
            if a.get(k) != b.get(k):
                bad.append(f"setting {k}: the recipe has {a.get(k)!r}, the run recorded {b.get(k)!r}")
    return bad


# --------------------------------------------------------------------------- #
# which runner, when no recipe says
# --------------------------------------------------------------------------- #

def infer_runner(cfg: dict, scripts: dict) -> "tuple[str | None, list]":
    """The runner that made a run with this ``run_config``, among ``scripts`` (``{path: source}``):
    the ones that write a ``*_summary.json`` with a ``run_config``, take ``--experiment-id``,
    ``--cache-dir`` and ``--seed``, and declare an option for every option-like key the run
    recorded. Returns (path or None, the candidates considered)."""
    keys = {k for k in cfg if k not in _NOT_OPTIONS}
    cands = []
    for path, src in sorted(scripts.items()):
        if "_summary.json" not in src or "run_config" not in src:
            continue
        o = runner_options(src)
        if not all(x in o for x in ("--experiment-id", "--cache-dir", "--seed")):
            continue
        dests = {v["dest"] for k, v in o.items() if k != "_run_gen"}
        covered = {"seed", "cache_dir", "generations", "start_gen", "max_min", "resume_dill"} & keys
        if covered <= dests:
            cands.append(path)
    return (cands[0] if len(cands) == 1 else None), cands


# --------------------------------------------------------------------------- #
# the replay's command
# --------------------------------------------------------------------------- #

def runner_command(cfg: dict, options: dict, *, run_dir, generation: int, out, cache,
                   recipe: "dict | None" = None) -> "tuple[list, dict]":
    """The runner's own command for generation ``generation`` of a run: one generation, started
    from the saved state before it, into the replay's folders. From the study's recipe when there
    is one (its args pass through, less the ones a replay sets and the study filing), else rebuilt
    from the run's ``run_config``. Returns (argv, what): the options passed, the ones the run left
    unrecorded (only without a recipe: a recipe is the whole command, so an option it lacks was at
    the runner's default), and the ones left out. Raises ValueError when it can't be done."""
    from viva_wholecell_explorer.replays import resolve_run_path
    missing = [o for o in NEEDS if o not in options]
    if not options.get("_run_gen") or missing:
        raise ValueError("the run's runner cannot resume from a saved generation"
                         + (f" (it has no {', '.join(missing)})" if missing else " (no _run_gen entry point)"))
    run_dir, out = Path(run_dir), Path(out)
    start_gen = int(cfg.get("start_gen") or 1)
    if generation < start_gen:
        raise ValueError(f"the run starts at generation {start_gen}")
    if generation == start_gen:
        resume = resolve_run_path(cfg["resume_dill"], run_dir) if cfg.get("resume_dill") else None
    else:
        resume = run_dir / "gen_dills" / f"gen{generation - 1}.dill"
    if resume is not None and not Path(resume).exists():
        raise ValueError(f"no saved state {resume} to start generation {generation} from")
    argv = ["--cache-dir", str(cache), "--out-dir", str(out / "parquet"), "--experiment-id", out.name,
            "--generations", "1", "--start-gen", str(generation), "--dill-dir", str(out / "gen_dills")]
    if resume is not None:
        argv += ["--resume-dill", str(Path(resume).resolve())]
    passed, unrecorded = {}, []
    if recipe:
        root = Path(recipe["root"])
        for opt, val in parse_args(recipe["args"], options):
            if opt in OVERRIDES or opt in BOOKKEEPING:
                continue
            if val is not None and not Path(val).is_absolute() and "/" in val and (root / val).exists():
                val = str((root / val).resolve())     # the replay runs from the run's code folder
            argv += [opt] if val is None else [opt, val]
            passed.setdefault(opt, []).append(True if val is None else val)
        passed = {k: v[0] if len(v) == 1 else v for k, v in passed.items()}
    else:
        argv += ["--seed", str(int(cfg["seed"]))]
        if cfg.get("max_min") is not None and "--max-min" in options:
            argv += ["--max-min", repr(float(cfg["max_min"]))]
        pert = cfg.get("perturbations") or {}
        if pert and "--perturbation" not in options:
            raise ValueError("the run had perturbations and its runner takes none")
        for k, v in pert.items():
            argv += ["--perturbation", f"{k}={float(v)!r}"]
        for opt, o in options.items():
            if opt == "_run_gen" or opt in OVERRIDES or opt in BOOKKEEPING or opt in ("--seed", "--max-min", "--perturbation"):
                continue
            if o["dest"] not in cfg:
                unrecorded.append(opt)
                continue
            v = cfg[o["dest"]]
            if o["flag"]:
                if v:
                    argv.append(opt)
            elif isinstance(v, (list, tuple)):
                for x in v:
                    argv += [opt, str(x)]
            elif v is not None:
                argv += [opt, str(v)]
            passed[opt] = v
    return argv, {"started_from": str(resume) if resume else "cache", "passed": passed,
                  "unrecorded": unrecorded, "left_out": [o for o in BOOKKEEPING if o in options],
                  "from": "recipe" if recipe else "run_config"}


def shown(argv: list) -> str:
    return " ".join(shlex.quote(str(a)) for a in argv)

