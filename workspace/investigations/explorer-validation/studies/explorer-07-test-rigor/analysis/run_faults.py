"""Run one stage of the study: put each fault into a disposable copy of the Explorer and see whether its tests notice.

    python run_faults.py <stage> --explorer <frozen copy> --work <new folder> [--mgen <viva-mgen checkout> [--mgen-clean <untouched copy>]]
                         [--v2ecoli <disposable copy of a v2ecoli checkout> --v2ecoli-clean <untouched copy>] [--python <python>] [--ids S01,R003 | --part 2/8 | --control]

With --mgen-clean, viva-mgen is put back as it was before every run, so that nothing one fault wrote there reaches the next;
v2ecoli always is.
--control runs the unchanged code instead, and --record runs it once while noting which lines, pages and requests the tests
use (needs the coverage package in the folder named by --coverage). It takes each test file, and each checking program, by itself,
so that a value one file worked out and kept is worked out again for the next. Once recorded, a fault is tried only with
the files and programs that reach its code; the others cannot notice it. One result a fault goes to results/<stage>/<id>.json. Off GitHub every test runs
under macOS's sandbox-exec, which refuses to write anywhere but the work folder and the disposable copy, so that no fault can touch a real model.
"""
import argparse
import ast
import json
import os
import shutil
import signal
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import yaml

ANALYSIS = Path(__file__).resolve().parent
HERE = ANALYSIS / os.environ.get("STUDY7_ROUND", "")       # round 1 is this folder, round2 a folder in it: plan, faults, results
PLAN = yaml.safe_load((HERE / "plan.yaml").read_text())
STAGES = list(PLAN["stages"])


def faults() -> list[dict]:
    return [f for n in ("seeded_faults.json", "random_faults.json") if (HERE / n).is_file() for f in json.loads((HERE / n).read_text())]


def put_in(fault: dict, root: Path) -> None:
    p = root / fault["file"]
    s = p.read_text()
    if "start" in fault:
        i, j = fault["start"], fault["end"]
        if s[i:j] != fault["old"]:
            raise ValueError(f"{fault['id']}: the code at its place is not what the fault expects")
    else:
        if s.count(fault["old"]) != 1:
            raise ValueError(f"{fault['id']}: its code occurs {s.count(fault['old'])} times")
        i = s.index(fault["old"])
        j = i + len(fault["old"])
    p.write_text(s[:i] + fault["new"] + s[j:])


BLOCKED = ("Operation not permitted", "PermissionError: [Errno 1]")


def read_junit(path: Path) -> tuple[int, list[str], list[list[str]], bool, list[str]]:
    """How many tests ran, those that failed, those skipped with their reason, whether the write block explains every failure,
    and those that passed."""
    if not path.is_file():
        return 0, [], [], False, []
    ran, failed, skipped, blocked, passed = 0, [], [], [], []
    for c in ET.parse(path).iter("testcase"):
        name = f"{c.get('classname')}::{c.get('name')}"
        if c.find("skipped") is not None:
            skipped.append([name, (c.find("skipped").get("message") or "").strip()])
            continue
        ran += 1
        if c.find("failure") is not None or c.find("error") is not None:
            failed.append(name)
            blocked.append(any(b in "".join(c.itertext()) or b in str([x.attrib for x in c]) for b in BLOCKED))
        else:
            passed.append(name)
    return ran, failed, skipped, bool(blocked) and all(blocked), passed


def commands(stage: str, a, junit: Path, keep_going: bool, only: list[str] | None) -> tuple[list[list[str]], Path | None]:
    """What to run, and from which folder (None: the copy of the Explorer)."""
    if stage == "check-programs":
        with_ = {"check_server": ["--no-record"], "check_browser": ["--workspace", "."]}
        return [[a.python, "-m", f"viva_wholecell_explorer.{c}", "--cache", "out/cache", *with_[c]] for c in with_ if not only or c in only], a.v2ecoli
    return [[a.python, "-m", "pytest", "-q", "-p", "no:cacheprovider", f"--junitxml={junit}", *([] if keep_going else ["-x"]),
             *(f"--deselect={t}" for t in PLAN["left_out_tests"] + PLAN["stages"][stage].get("leave_out", [])),
             *(only or PLAN["stages"][stage].get("tests", ["tests"]))]], None


def node(name: str) -> str:
    """pytest's own name for a test, from the report's."""
    where, test = name.split("::", 1)
    return f"{where.replace('.', '/')}.py::{test}"


def place(fault: dict, code: str) -> tuple[list[int], bool]:
    """The lines of the innermost function whose body holds the fault, and True; for code outside every function (or in a
    function's first line or decorators, which run when the file is loaded), no lines and False."""
    i = fault["start"] if "start" in fault else code.index(fault["old"])
    j = fault["end"] if "end" in fault else i + len(fault["old"])
    first, last = code.count("\n", 0, i) + 1, code.count("\n", 0, max(i, j - 1)) + 1
    best = None
    for f in ast.walk(ast.parse(code)):
        if isinstance(f, (ast.FunctionDef, ast.AsyncFunctionDef)) and f.body[0].lineno <= first and last <= f.end_lineno:
            if f.body[0].lineno > f.lineno and (best is None or f.lineno > best.lineno):
                best = f
    return (list(range(best.body[0].lineno, best.end_lineno + 1)), True) if best else ([], False)


def reaching(stage: str, fault: dict, explorer: Path) -> list[str] | None:
    """The test files or programs that reach the fault's code, from the recording; None if there is no recording."""
    p = HERE / "results" / stage / "reach.json"
    if not p.is_file():
        return None
    kept = json.loads(p.read_text())
    if kept["explorer_commit"] != PLAN["explorer_commit"]:
        raise ValueError("the recording is of another version of the Explorer")
    file = fault["file"].removeprefix("src/")
    lines, inside = place(fault, (explorer / fault["file"]).read_text()) if file.endswith(".py") else ([], False)

    def reached(u: dict) -> bool:
        if u["unseen"] or file in u["read"]:
            return True
        ran = u["lines"].get(file, [])
        return bool(set(ran) & set(lines)) if inside else bool(ran)
    return [n for n, u in kept["units"].items() if reached(u)]


def one(stage: str, fault: dict | None, name: str, a) -> dict:
    """Run the stage. A failure counts only if it happens again: some tests fail now and then with no fault at all."""
    chosen = None if fault is None or getattr(a, "all_tests", False) else reaching(stage, fault, a.explorer)
    if chosen == []:
        return keep({"id": name, "stage": stage, "explorer_commit": PLAN["explorer_commit"], "outcome": "survived", "how": None, "ran": 0,
                     "failed": [], "seconds": 0, "github": a.github, "reached_by": []}, a)
    first = attempt(stage, fault, name, a, chosen)
    if chosen is not None:
        first["reached_by"] = chosen
    if fault is None or first["outcome"] != "caught":
        return keep(first, a)
    if first["failed"] and stage != "check-programs" and all("::" in x and x.split("::")[0] for x in first["failed"]):
        again = attempt(stage, fault, name, a, [node(x) for x in first["failed"]])      # the failing test by itself
        if again["outcome"] == "caught":
            return keep({**first, "confirmed": "the same test failed again by itself"}, a)
    again = attempt(stage, fault, name, a, chosen)
    if again["outcome"] == "caught" and (again["failed"] == first["failed"] or again["how"] == first["how"] != "a test failed"):
        return keep({**first, "confirmed": "the whole stage failed again in the same way"}, a)
    if again["outcome"] == "survived":
        return keep({**again, "failed_once_by_chance": first["failed"] or first["how"]}, a)
    return keep({**again, "outcome": "error", "how": f"failed in two ways: {first['failed'] or first['how']}, then {again['failed'] or again['how']}"}, a)


def keep(result: dict, a) -> dict:
    d = HERE / "results" / result["stage"]
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{result['id']}.json").write_text(json.dumps(result, indent=1, ensure_ascii=False) + "\n")
    print(f"{result['stage']} {result['id']}: {result['outcome']}{f' ({result["how"]})' if result['how'] else ''}, {result['seconds']} s", flush=True)
    return result


def attempt(stage: str, fault: dict | None, name: str, a, only: list[str] | None = None) -> dict:
    box = a.work / f"{stage}-{name}"
    if box.exists():
        shutil.rmtree(box)                          # this script's own, from an interrupted run
    (box / "tmp").mkdir(parents=True)
    code = box / "explorer"
    shutil.copytree(a.explorer, code, ignore=shutil.ignore_patterns(".git", ".venv", "__pycache__"))
    if fault:
        put_in(fault, code)
    env = {k: v for k, v in os.environ.items() if k not in ("VIVA_MGEN_REPO", "V2ECOLI_CACHE_DIR", "VIVA_WHOLECELL_EXPLORER_MODEL_REPO")
           and not k.startswith(("GITHUB_TOKEN", "ACTIONS_"))}
    env |= {"PYTHONPATH": str(code / "src"), "TMPDIR": str(box / "tmp"), "PYTHONDONTWRITEBYTECODE": "1"}
    if a.mgen_clean:
        subprocess.run(["rsync", "-a", "--delete", f"{a.mgen_clean}/", f"{a.mgen}/"], check=True)
    if stage in ("v2ecoli", "check-programs"):      # its environment is never written to, so it need not be put back
        subprocess.run(["rsync", "-a", "--delete", "--exclude=/.venv", f"{a.v2ecoli_clean}/", f"{a.v2ecoli}/"], check=True)
    where = subprocess.run([a.python, "-c", "import viva_wholecell_explorer as v; print(v.__file__)"], cwd=box, env=env,
                           capture_output=True, text=True).stdout.strip()
    if fault is None and not where.startswith(str(code)):
        sys.exit(f"the tests would load another copy of the Explorer: {where}")
    if stage != "no-model" and a.mgen:
        env["VIVA_MGEN_REPO"] = str(a.mgen)
    if stage in ("v2ecoli", "check-programs"):
        env["V2ECOLI_CACHE_DIR"] = str(a.v2ecoli / "out/cache")
        env["PYTHONPATH"] += os.pathsep + str(a.v2ecoli)            # the model's code from the copy, not the checkout it came from
        env["PYTHONUTF8"] = "1"     # with the model loaded, the text encoding now and then becomes ASCII, and tests that read files fail
        env["NUMBA_CACHE_DIR"] = str(a.work / "numba")              # the model's compiled functions, kept from run to run
        # Libraries keep small lists in the home folder, where writing is refused; without these, every program the Explorer starts
        # makes Matplotlib's list of fonts again, and a table takes 20 s instead of 10.
        env |= {"MPLCONFIGDIR": str(a.work / "matplotlib"), "BIGRAPH_SCHEMA_CACHE_DIR": str(a.work / "bigraph")}
        for d in ("numba", "matplotlib", "bigraph"):
            (a.work / d).mkdir(exist_ok=True)
    if a.record:                                    # the tests' own copy of the page says which pages and functions it opened
        page = code / "src/viva_wholecell_explorer/static/index.html"
        page.write_text(page.read_text().replace("</body>", (ANALYSIS / "use" / "page.html").read_text() + "</body>"))
        (box / "use").mkdir()
        (box / "coveragerc").write_text(f"[run]\nbranch = False\nparallel = True\ndata_file = {box}/use/lines\n"
                                        "source_pkgs = viva_wholecell_explorer\n  viva_wholecell_explorer_builders\nsigterm = True\n"
                                        # programs the Explorer starts run a copy of it: their lines count as the original's
                                        + "[paths]\n" + "".join(f"at{p} =\n  {code}/src/viva_wholecell_explorer{p}\n  */viva_wholecell_explorer{p}\n"
                                                                 for p in ("", "_builders")))
        env |= {"PYTHONPATH": os.pathsep.join([str(ANALYSIS / "use"), str(a.coverage), env["PYTHONPATH"]]),
                "EXPLORER_USE_LOG": str(box / "use/used.jsonl"), "EXPLORER_USE_SRC": str(code / "src"), "COVERAGE_PROCESS_START": str(box / "coveragerc")}
    junit, log = box / "junit.xml", box / "log"
    cmds, cwd = commands(stage, a, junit, fault is None, only)
    guard = []
    if not a.github:
        t = Path(subprocess.run(["getconf", "DARWIN_USER_TEMP_DIR"], capture_output=True, text=True).stdout.strip()).resolve()
        (box / "guard.sb").write_text(f'(version 1)\n(allow default)\n(deny file-write*)\n(allow file-write* (subpath "{box.resolve()}")'
                                      ' (literal "/dev/null") (literal "/dev/tty") (literal "/dev/dtracehelper"))\n'
                                      # Chrome makes a small folder of its own there, whatever TMPDIR says, and does not start without
                                      + f'(allow file-write* (regex #"^{t}/\\.?(com|org)\\.(google\\.Chrome|chromium)[^/]*"))\n'
                                      + (f'(allow file-write* (subpath "{a.work / "numba"}") (subpath "{a.work / "matplotlib"}") (subpath "{a.work / "bigraph"}")'
                                         f' (subpath "{a.v2ecoli}"))\n'
                                         f'(deny file-write* (subpath "{a.v2ecoli / ".venv"}"))\n' if a.v2ecoli else ""))
        guard = ["sandbox-exec", "-f", str(box / "guard.sb")]
    t0, codes, late = time.time(), [], False
    with open(log, "w") as out:
        for c in cmds:
            p = subprocess.Popen([*guard, *c], cwd=cwd or code, env=env, stdout=out, stderr=subprocess.STDOUT, start_new_session=True)
            try:
                codes.append(p.wait(max(1, PLAN["timeout_s"][stage] - (time.time() - t0))))
            except subprocess.TimeoutExpired:
                late = True
            try:
                os.killpg(p.pid, signal.SIGKILL)    # whatever the tests left running, and only that
            except ProcessLookupError:
                pass
            if late or (codes[-1] and fault):
                break
    ran, failed, skipped, blocked, passed = read_junit(junit)
    text = log.read_text(errors="replace")
    if stage == "check-programs":
        failed = [x.strip() for x in text.splitlines() if x.strip().startswith("FAIL")]
        ran = sum(x.strip().startswith(("PASS", "FAIL")) for x in text.splitlines())
        blocked = any(b in text for b in BLOCKED)
        passed = [x.strip()[4:].strip() for x in text.splitlines() if x.strip().startswith("PASS")]
    if late:
        outcome, how = "caught", "did not end in time"
    elif not any(codes):
        outcome, how = ("survived", None) if ran else ("error", "no test ran")
    elif blocked and not a.github:                  # the write block noticed, not a test: never counted as caught by itself
        outcome, how = "error", "only the write block stopped it: try it where writing is allowed (a throwaway copy)"
    elif failed:
        outcome, how = "caught", "a test failed"
    elif stage != "check-programs" and ("while loading conftest" in text or "during collection" in text):
        outcome, how = "caught", "the tests could not be loaded"
    else:
        outcome, how = "error", f"exit codes {codes}"
    result = {"id": name, "stage": stage, "explorer_commit": PLAN["explorer_commit"], "outcome": outcome, "how": how, "ran": ran,
              "failed": failed[:20], "seconds": round(time.time() - t0, 1), "github": a.github}
    if fault is None:
        result["skipped"] = skipped
    if outcome == "error":
        result["end_of_log"] = text[-1500:]
    if a.record:
        for c in (["combine", "-q"], ["json", "-q", "-o", str(box / "use/lines.json")]):
            subprocess.run([a.python, "-m", "coverage", *c, f"--rcfile={box / 'coveragerc'}"], env=env | {"PYTHONPATH": str(a.coverage)}, check=True)
        lines = json.loads((box / "use/lines.json").read_text())["files"]
        result["use"] = {"lines": {k.split("explorer/src/")[-1]: {"run": v["executed_lines"], "not_run": v["missing_lines"]} for k, v in lines.items()},
                         "used": [json.loads(x) for x in sorted(set((box / "use/used.jsonl").read_text().splitlines()))], "passed": passed}
    shutil.rmtree(box, ignore_errors=True)
    return result


def record(stage: str, a) -> int:
    """Each test file or program by itself: what it reaches (reach.json), and all of them together (used.json)."""
    every = (["check_server", "check_browser"] if stage == "check-programs" else
             sorted(x for t in PLAN["stages"][stage].get("tests", ["tests"])
                    for x in ([t] if t.endswith(".py") else [f"{t}/{p.name}" for p in (a.explorer / t).glob("test_*.py")])))
    units, lines, used, passed, bad = {}, {}, {}, set(), []
    for n in every:
        r = attempt(stage, None, "record", a, [n])
        u = r.pop("use")
        print(f"recorded {n}: {r['outcome']} {r['how'] or ''}, {r['ran']} ran, {r['seconds']} s{''.join(f'; {x}' for x in r['failed'])}", flush=True)
        if r["failed"] or (r["ran"] and r["outcome"] != "survived"):         # a file whose tests are all skipped runs none
            bad.append(n)
        units[n] = {"seconds": r["seconds"], "ran": r["ran"], "lines": {k: v["run"] for k, v in u["lines"].items() if v["run"]},
                    "read": sorted({x["read"] for x in u["used"] if "read" in x}), "unseen": [x["unseen"] for x in u["used"] if "unseen" in x]}
        for k, v in u["lines"].items():
            both = lines.setdefault(k, [set(), set()])
            both[0] |= set(v["run"])
            both[1] |= set(v["run"]) | set(v["not_run"])
        used |= {json.dumps(x, sort_keys=True): x for x in u["used"] if not {"read", "unseen"} & set(x)}
        passed |= set(u["passed"])
    if bad:
        print("not kept, because the unchanged code did not pass:", ", ".join(bad))
        return 1
    d = HERE / "results" / stage
    d.mkdir(parents=True, exist_ok=True)
    (d / "reach.json").write_text(json.dumps({"explorer_commit": PLAN["explorer_commit"], "units": units}) + "\n")
    (d / "used.json").write_text(json.dumps({
        "explorer_commit": PLAN["explorer_commit"], "lines": {k: {"run": sorted(r), "not_run": sorted(e - r)} for k, (r, e) in lines.items()},
        "used": [used[k] for k in sorted(used)], "passed": sorted(passed)}, indent=1).replace(str(Path.home()), "~") + "\n")
    return 0


def outcome(stage: str, name: str) -> str | None:
    p = HERE / "results" / stage / f"{name}.json"
    return json.loads(p.read_text())["outcome"] if p.is_file() else None


def to_do(stage: str, ids: str | None = None, part: str | None = None) -> list[dict]:
    """The faults this stage still has to try, or one equal share of them. The shares are of all the faults, so that a fault
    stays with the same job through every stage, whatever the others found."""
    share = faults()
    if part:
        k, n = map(int, part.split("/"))
        share = share[k - 1::n]
    before = STAGES[:STAGES.index(stage)]
    return [f for f in share if (not ids or f["id"] in ids.split(",")) and outcome(stage, f["id"]) not in ("caught", "survived")
            and all(outcome(s, f["id"]) == "survived" for s in before)]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("stage", choices=STAGES)
    for x in ("--explorer", "--work"):
        ap.add_argument(x, type=Path, required=True)
    for x in ("--mgen", "--mgen-clean", "--v2ecoli", "--v2ecoli-clean"):
        ap.add_argument(x, type=Path)
    ap.add_argument("--python", default=sys.executable)
    ap.add_argument("--ids")
    ap.add_argument("--part", help="2/8: the second of eight equal shares")
    ap.add_argument("--control", action="store_true")
    ap.add_argument("--record", action="store_true")
    ap.add_argument("--coverage", type=Path)
    ap.add_argument("--all-tests", action="store_true", help="every test for every fault, whatever the recording says")
    a = ap.parse_args()
    a.github = os.environ.get("GITHUB_ACTIONS") == "true"
    a.work, a.explorer = a.work.resolve(), a.explorer.resolve()
    a.mgen, a.mgen_clean, a.v2ecoli, a.v2ecoli_clean = (p and p.resolve() for p in (a.mgen, a.mgen_clean, a.v2ecoli, a.v2ecoli_clean))
    if a.stage in ("v2ecoli", "check-programs") and not (a.v2ecoli and a.v2ecoli_clean and (a.v2ecoli / "DISPOSABLE").is_file()):
        sys.exit("this stage writes in --v2ecoli and puts it back from --v2ecoli-clean: both must be copies, marked by a file DISPOSABLE")
    if not a.github and sys.platform != "darwin":
        sys.exit("off GitHub this needs macOS, whose sandbox-exec keeps a fault from writing outside the work folder")
    if (a.explorer / "COMMIT").read_text().strip() != PLAN["explorer_commit"]:
        sys.exit("the copy of the Explorer is not the frozen version (its COMMIT file says so)")
    a.work.mkdir(parents=True, exist_ok=True)
    if a.record:
        return record(a.stage, a)
    if a.control:                                   # one already passed on this version is not run again
        return int(any([outcome(a.stage, i) != "survived" and one(a.stage, None, i, a)["outcome"] != "survived"
                        for i in (f"control-{k + 1}" for k in range(PLAN["control_repeats"]))]))
    if [outcome(a.stage, f"control-{k + 1}") for k in range(PLAN["control_repeats"])] != ["survived"] * PLAN["control_repeats"]:
        sys.exit(f"the unchanged code has not yet passed {a.stage} {PLAN['control_repeats']} times")
    for f in to_do(a.stage, a.ids, a.part):
        one(a.stage, f, f["id"], a)
    return 0


if __name__ == "__main__":
    sys.exit(main())
