"""Does a model work in the Explorer? A conformance check every model family must pass.

Three kinds of check, each reporting what it found and a few examples of what failed:

* **views** -- what the model's builders write: every entry has the fields and a known kind, each species
  belongs to one entry, reactions and complexes name only species that exist, the regulation view's genes,
  RNAs and proteins have pages, processes are wired, and the model's identity is complete;
* **recording** -- a recorded run's ledger: every recorded step closes, every recorded species has a page
  or is listed in the recording's metadata, every credited process is one of the model's, and starting
  counts are the model's;
* **pages** -- what the Explorer's server answers, from an Explorer this module starts: every molecule page
  loads; with the run open, a page shows run data if and only if the species was recorded, with the
  ledger's counts; and the lists show a blank, never 0, for species a recording does not cover.

Run against a model checkout and its build (and, optionally, a recording):

    python -m viva_wholecell_explorer.conformance --model-repo <checkout> --cache <build> [--run <run dir>]

The view and recording checks take plain data (``check_views``, ``check_recording``), so the tests can
show each one catching the mistake it is for. ``check_pages`` needs a running Explorer
(``explorer_server``).
"""
from __future__ import annotations

import argparse
import contextlib
import json
import os
import socket
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path

#: the kinds of entry a name index may hold (catalog.py and the pages know each)
KINDS = {"metabolite", "protein", "modified protein", "complex", "RNA", "mRNA", "tRNA", "rRNA", "charged tRNA",
         "transcription unit", "unique molecule", "other"}
REQUIRED = ("name", "kind", "compartments", "texts")
#: a count a page shows and the ledger's agree to within this
RTOL, ATOL = 1e-6, 1e-6
EXAMPLES = 5


@dataclass
class Check:
    area: str
    name: str
    ok: bool
    detail: str = ""
    examples: list = field(default_factory=list)
    #: a notice reports what the model's own data says, which the pages show as it is (a reaction naming
    #: a molecule the cell keeps no count of): listed, with examples, but not a failure of the Explorer
    notice: bool = False


@dataclass
class Report:
    checks: list = field(default_factory=list)

    def add(self, area, name, failures, total=None, detail=""):
        """One check: ``failures`` is the list of what failed (empty: passed)."""
        failures = list(failures)
        what = detail or (f"{total - len(failures)} of {total}" if total is not None else "")
        self.checks.append(Check(area, name, not failures, what, failures[:EXAMPLES]))
        return not failures

    def notice(self, area, name, found, total=None):
        """What the model's data says, reported (with examples) but not counted as a failure."""
        found = list(found)
        if found:
            self.checks.append(Check(area, name, True, f"{len(found)} of {total}" if total is not None else str(len(found)),
                                     found[:EXAMPLES], notice=True))

    @property
    def ok(self) -> bool:
        return all(c.ok for c in self.checks)

    def failed(self) -> list:
        return [c for c in self.checks if not c.ok]

    def text(self) -> str:
        out = []
        for c in self.checks:
            tag = "NOTE" if c.notice else ("PASS" if c.ok else "FAIL")
            out.append(f"  {tag}  [{c.area}] {c.name}{f'  ({c.detail})' if c.detail else ''}")
            out += [f"          e.g. {e}" for e in c.examples]
        n_bad, n_note = len(self.failed()), sum(c.notice for c in self.checks)
        out.append(f"\n{len(self.checks) - n_bad - n_note} passed, {n_bad} failed, {n_note} notices about the model's data")
        return "\n".join(out)


def _base(species: str) -> str:
    return species.split("[", 1)[0]


def index_species(index: dict) -> dict:
    """species id -> the entry it belongs to."""
    out = {}
    for eid, e in index["entries"].items():
        for c in e.get("compartments") or []:
            out.setdefault(c["species"], eid)
    return out


# --------------------------------------------------------------------------- #
# the model's views
# --------------------------------------------------------------------------- #

def check_views(index: dict, regulation: "dict | None" = None, catalog: "dict | None" = None,
                identity: "dict | None" = None, report: "Report | None" = None) -> Report:
    r = report or Report()
    entries = index["entries"]
    n = len(entries)
    def missing(e):
        need = REQUIRED if e.get("in_model") and e.get("kind") != "unique molecule" else ("name", "kind", "texts")
        return any(not e.get(k) and e.get(k) != 0 for k in need)
    r.add("views", "every entry has a name, a kind and search texts, and the model's molecules their compartments",
          [eid for eid, e in entries.items() if missing(e)], n)
    r.add("views", "every entry's kind is one the pages know",
          [f"{eid}: {e.get('kind')}" for eid, e in entries.items() if e.get("kind") not in KINDS], n)
    owners: dict = {}
    for eid, e in entries.items():
        for c in e.get("compartments") or []:
            owners.setdefault(c["species"], []).append(eid)
    r.add("views", "each species belongs to one entry",
          [f"{sp}: {ids}" for sp, ids in owners.items() if len(ids) > 1], len(owners))
    r.add("views", "each entry's species are named after it (<entry>[<compartment>])",
          [sp for sp, ids in owners.items() if _base(sp) != ids[0]], len(owners))
    species = set(owners)
    rx = index.get("reactions") or {}
    other = [(rid, sp) for rid, x in rx.items() for sp in x.get("stoich") or {} if sp not in species]
    r.notice("views", "reactions name a species the cell keeps no count of (shown by name, unlinked)",
             [f"{rid}: {sp}" for rid, sp in other if _base(sp) not in entries], len(rx))
    r.notice("views", "reactions name a molecule in another compartment than the model keeps it in, or one marked not in the model",
             [f"{rid}: {sp} (the model's: {[c['species'] for c in entries[_base(sp)].get('compartments') or []] or 'none'})"
              for rid, sp in other if _base(sp) in entries], len(rx))
    r.add("views", "reaction catalysts are species the model has",
          [f"{rid}: {c}" for rid, x in rx.items() for c in x.get("catalysts") or [] if c not in species], len(rx))
    if regulation:
        mons = regulation.get("monomers") or {}
        r.add("views", "every protein of the regulation view has a page",
              [m for m, x in mons.items() if x.get("id", f"{m}[c]") not in species and m not in entries], len(mons))
        tus = regulation.get("tus") or []
        r.add("views", "every transcription unit of the regulation view has a page",
              [t["id"] for t in tus if t["id"] not in species and _base(t["id"]) not in entries], len(tus))
        cplx = regulation.get("complexes") or {}
        r.add("views", "complexes are made of proteins the model has",
              [f"{c}: {s['monomer']}" for c, subs in cplx.items() for s in subs
               if s["monomer"] not in entries and _base(s["monomer"]) not in entries], len(cplx))
    if catalog:
        procs = catalog.get("processes") or {}
        r.add("views", "every process is wired to the cell (has inputs or outputs)",
              [p for p, x in procs.items() if not (x.get("inputs") or x.get("outputs"))], len(procs))
    if identity is not None:
        org = (identity or {}).get("organism") or {}
        r.add("views", "the model names its organism", [] if org.get("name") else ["no organism in model_identity"])
        procs = set(((catalog or {}).get("processes") or {}))
        bad = []
        for _, target in (identity or {}).get("examples") or []:
            kind, _, rest = str(target).partition(":")
            ok = (rest in rx) if kind == "reaction" else (rest in procs or not catalog) if kind == "process" \
                else target in entries
            if not ok:
                bad.append(target)
        r.add("views", "every example on the front page opens", bad, len((identity or {}).get("examples") or []))
    return r


# --------------------------------------------------------------------------- #
# a recording
# --------------------------------------------------------------------------- #

def explained_species(meta: dict) -> set:
    """Recorded species a recording itself says are no single gene's own (and why): keys of the model's that name no
    single gene, protein entries of non-coding genes."""
    keys = meta.get("unmatched_gene_keys") or {}
    return set(meta.get("non_coding_protein_entries") or []) | {f"{k}[c]" for k in keys} | \
        {f"{k}_MONOMER[c]" for k in keys}


def check_recording(index: dict, run, catalog: "dict | None" = None, report: "Report | None" = None) -> Report:
    """``run``: a ``run_view.RunLedger``."""
    import numpy as np
    r = report or Report()
    meta = run.meta
    tc = meta.get("tick_checks") or {}
    r.add("recording", "the recording covers some time", [] if len(run.times) else ["no verified step"])
    r.add("recording", "every recorded step closes (initial + changes = the model's amounts)",
          [f"{f.get('time')}: {f.get('mismatched_species')} species" for f in tc.get("failures") or []]
          or (["a step failed its check"] if tc.get("bulk_failed") else []),
          detail=f"{tc.get('n', 0)} steps checked")
    r.add("recording", "each molecule is listed once (one listed twice has no count in the Explorer)",
          [f"{s}: listed {n} times" for s, n in run.repeated_ids.items()], len(run.bulk_ids))
    owners = index_species(index)
    explained = explained_species(meta)
    r.add("recording", "every recorded species has a page, or the recording says why not",
          [s for s in run.bulk_ids if s not in owners and s not in explained], len(run.bulk_ids))
    # a name that is no single gene's own may have a page of its own that says so (``kept_as``), never a gene's
    r.add("recording", "species the recording says are no single gene's are on no gene's page",
          [s for s in explained if s in owners and s in set(run.bulk_ids)
           and not ((index["entries"][owners[s]].get("kept_as") or {}).get("why"))], len(explained))
    if catalog:
        procs = set((catalog.get("processes") or {}))
        r.add("recording", "every process credited in the ledger is one of the model's",
              [w["path"] for w in run.writers if w["path"] not in procs and w["path"].split("/")[-1] not in
               {p.split("/")[-1] for p in procs}], len(run.writers))
    bad = []
    for i, sp in enumerate(run.bulk_ids):
        eid = owners.get(sp)
        if eid is None:
            continue
        comp = next((c for c in index["entries"][eid]["compartments"] if c["species"] == sp), {})
        want = comp.get("count")
        if want is not None and not np.isclose(float(run.initial[i]), float(want), rtol=1e-6, atol=0.5):
            bad.append(f"{sp}: page {want}, recording {float(run.initial[i]):.4g}")
    r.add("recording", "starting counts are the model's (molecule pages and recording agree)", bad, len(run.bulk_ids))
    return r


# --------------------------------------------------------------------------- #
# the Explorer's pages
# --------------------------------------------------------------------------- #

def _get(base, path, timeout=300):
    try:
        with urllib.request.urlopen(base + path, timeout=timeout) as resp:
            return resp.status, json.loads(resp.read())
    except urllib.error.HTTPError as e:
        try:
            return e.code, json.loads(e.read())
        except Exception:                  # noqa: BLE001
            return e.code, None
    except Exception as e:                 # noqa: BLE001 -- refused, timed out: a failure
        return None, str(e)


def _q(x) -> str:
    return urllib.parse.quote(str(x), safe="")


def _sample(items: list, n: "int | None") -> list:
    """Every item, or ``n`` spread evenly over them (deterministic)."""
    if not n or n >= len(items):
        return items
    step = len(items) / n
    return [items[int(i * step)] for i in range(n)]


def check_pages(base: str, index: dict, run=None, sample: "int | None" = None,
                report: "Report | None" = None) -> Report:
    """``base``: a running Explorer reading this model (and, with ``run``, with that run in its runs folder)."""
    import numpy as np
    r = report or Report()
    entries = index["entries"]
    ids = _sample(sorted(entries), sample)
    r.add("pages", "every molecule page loads",
          [f"{eid}: {code}" for eid in ids for code in [_get(base, f"/api/entity?id={_q(eid)}")[0]] if code != 200],
          len(ids))
    if run is None:
        return r
    # the run menu lists it (a run that opens by its address but breaks the list cannot be picked)
    code, listing = _get(base, "/api/runs")
    names = [x.get("name") for x in (listing or {}).get("runs") or []] if code == 200 and isinstance(listing, dict) else []
    r.add("pages", "the run is in the Explorer's run list",
          [] if run.name in names else [f"/api/runs: {code} {(listing or {}).get('error', '') if isinstance(listing, dict) else listing}"
                                        if code != 200 else f"{run.name} not among {len(names)} listed"])
    recorded = run.species_index
    ends = {s: float(run.initial[i] + run.delta[run.offsets[i]:run.offsets[i + 1]][
        run.tick[run.offsets[i]:run.offsets[i + 1]] < len(run.times)].sum()) for s, i in recorded.items()}
    shown_wrong, missing, count_wrong, no_reason = [], [], [], []
    for eid in ids:
        code, rm = _get(base, f"/api/run-molecule?id={_q(eid)}&run={_q(run.name)}")
        if code != 200:
            missing.append(f"{eid}: {code}")
            continue
        got = {x.get("species"): x for x in (rm or {}).get("species") or [] if x}
        if not got and not (rm or {}).get("not_recorded"):
            no_reason.append(eid)
        for c in entries[eid]["compartments"]:
            sp = c["species"]
            if (sp in recorded) != (sp in got):
                shown_wrong.append(f"{sp}: recorded {sp in recorded}, shown {sp in got}")
            elif sp in got and got[sp].get("tu_mrna"):
                # an mRNA transcription unit (the E. coli models): a finished mRNA stays a unique molecule, so
                # its bulk count is 0 throughout and the page shows the RNA-counts listener's transcripts instead
                continue
            elif sp in got:
                g = got[sp]
                counts = g.get("count") or []
                if not counts or not np.isclose(counts[-1], ends[sp], rtol=RTOL, atol=ATOL):
                    count_wrong.append(f"{sp}: page's count ends at {counts[-1] if counts else None}, ledger {ends[sp]:.6g}")
                if g.get("final") is not None and not np.isclose(g["final"], ends[sp], rtol=RTOL, atol=ATOL):
                    count_wrong.append(f"{sp}: page's final count {g['final']}, ledger {ends[sp]:.6g}")
                if g.get("net") is not None and g.get("initial") is not None and \
                        not np.isclose(g["initial"] + g["net"], ends[sp], rtol=RTOL, atol=ATOL):
                    count_wrong.append(f"{sp}: initial + net {g['initial'] + g['net']:.6g}, ledger {ends[sp]:.6g}")
                bins = sum(sum(x.get("values") or []) for x in ((g.get("bins") or {}).get("series") or []))
                if (g.get("bins") or {}).get("series") and g.get("net") is not None and \
                        not np.isclose(bins, g["net"], rtol=RTOL, atol=max(ATOL, 1e-6 * abs(g["net"]))):
                    count_wrong.append(f"{sp}: the When chart's bins add up to {bins:.6g}, not the net change {g['net']:.6g}")
    r.add("pages", "with the run open, every molecule's run section answers", missing, len(ids))
    r.add("pages", "a page shows run data if and only if the species was recorded", shown_wrong, len(ids))
    r.add("pages", "the counts a page shows are the ledger's", count_wrong, len(ids))
    r.add("pages", "a molecule the run did not record says why (not_recorded)", no_reason, len(ids))
    # the lists: a species a recording does not cover is blank there, never a 0
    for kind in ("metabolites", "complexes", "proteins"):
        code, cat = _get(base, f"/api/catalog?kind={kind}&size=100000&run={_q(run.name)}")
        if code != 200:
            continue
        has_cols = any(c.get("key") == "start" for c in (cat or {}).get("columns") or [])
        listed = [row["id"] for row in (cat or {}).get("rows") or []]
        covered = [x for x in listed if any(c["species"] in recorded for c in (entries.get(x) or {}).get("compartments") or [])]
        r.add("pages", f"the {kind} list has run columns when the run recorded its {kind}",
              [] if has_cols or not covered else [f"{len(covered)} of {len(listed)} recorded, no run columns"])
        if not has_cols:
            continue
        fake, wrong = [], []
        for row in cat.get("rows") or []:
            e = entries.get(row["id"])
            sps = [c["species"] for c in (e or {}).get("compartments") or []] or [f"{row['id']}[c]"]
            have = [s for s in sps if s in recorded]
            if not have:
                if row.get("start") is not None or row.get("end") is not None:
                    fake.append(f"{row['id']}: {row.get('start')} -> {row.get('end')}")
            elif row.get("end") is not None and kind != "proteins":
                want = sum(ends[s] for s in have)
                if not np.isclose(row["end"], want, rtol=RTOL, atol=ATOL):
                    wrong.append(f"{row['id']}: list {row['end']}, ledger {want:.6g}")
        n_rows = len(cat.get("rows") or [])
        r.add("pages", f"the {kind} list is blank, not 0, for species the run did not record", fake, n_rows)
        if kind != "proteins":
            r.add("pages", f"the {kind} list's run counts are the ledger's", wrong, n_rows)
    return r


def _free_port() -> int:
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


@contextlib.contextmanager
def explorer_server(repo, cache, runs_dir=None, index_dir=None, python=None, extra_args=()):
    """An Explorer reading this model, on a free port, for the page checks; stopped on leaving.
    ``extra_args``: more options for it (``--compare-with ...``)."""
    tmp = Path(tempfile.mkdtemp(prefix="explorer-conformance-"))
    runs_dir = Path(runs_dir) if runs_dir else tmp / "runs"
    runs_dir.mkdir(parents=True, exist_ok=True)
    index_dir = Path(index_dir) if index_dir else tmp / "index"
    port = _free_port()
    cmd = [python or sys.executable, "-m", "viva_wholecell_explorer", "--model-repo", str(repo), "--cache", str(cache),
           "--port", str(port), "--runs-dir", str(runs_dir), "--index-dir", str(index_dir),
           "--lineages-dir", str(tmp / "lineages")] + [str(x) for x in extra_args]
    log = open(tmp / "explorer.log", "wb")
    # this module's own code first on the path: the Explorer checked is the one doing the checking, whatever
    # folder the caller is in (a relative PYTHONPATH would point elsewhere from the server's folder)
    own = str(Path(__file__).resolve().parents[1])
    env = dict(os.environ, PYTHONUNBUFFERED="1",
               PYTHONPATH=os.pathsep.join([own] + [p for p in os.environ.get("PYTHONPATH", "").split(os.pathsep) if p]))
    srv = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, env=env)
    base = f"http://127.0.0.1:{port}"
    try:
        for _ in range(1200):
            if _get(base, "/api/meta", timeout=2)[0] == 200:
                break
            if srv.poll() is not None:
                raise RuntimeError("the Explorer exited:\n" + (tmp / "explorer.log").read_text(encoding="utf-8")[-3000:])
            time.sleep(0.5)
        else:
            raise RuntimeError("the Explorer did not start")
        yield base
    finally:
        srv.terminate()
        try:
            srv.wait(10)
        except subprocess.TimeoutExpired:
            srv.kill()
        log.close()


def model_views(repo, cache, index_dir) -> dict:
    """The model's views, built (or reused) by its own builders, as the Explorer builds them."""
    from viva_wholecell_explorer import builders
    out = {}
    for view in ("name_index", "regulation", "process_catalog", "model_identity"):
        try:
            out[view] = builders.build_now(view, cache, repo, index_dir)
        except builders.BuildFailed as e:
            out[view] = None
            out.setdefault("_unbuilt", {})[view] = str(e).splitlines()[0][:200]
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m viva_wholecell_explorer.conformance", description=__doc__.splitlines()[0])
    ap.add_argument("--model-repo", required=True, help="the model's checkout")
    ap.add_argument("--cache", required=True, help="the model build")
    ap.add_argument("--run", default=None, help="a recorded run's folder, to check it and its pages")
    ap.add_argument("--sample", type=int, default=None, help="check this many molecule pages, spread over them (default: all)")
    ap.add_argument("--index-dir", default=None, help="where the views are built (default: a temporary folder)")
    a = ap.parse_args(argv)
    from viva_wholecell_explorer.run_view import RunLedger
    from viva_wholecell_explorer import checkout
    repo, cache = Path(a.model_repo).resolve(), Path(a.cache).resolve()
    checkout.set_default(repo)
    index_dir = Path(a.index_dir) if a.index_dir else Path(tempfile.mkdtemp(prefix="explorer-conformance-index-"))
    v = model_views(repo, cache, index_dir)
    r = Report()
    if v.get("name_index") is None:
        print(f"the model's name index could not be built: {v.get('_unbuilt')}")
        return 1
    check_views(v["name_index"], v.get("regulation"), v.get("process_catalog"), v.get("model_identity"), r)
    run = RunLedger(a.run) if a.run else None
    if run is not None:
        check_recording(v["name_index"], run, v.get("process_catalog"), r)
    with explorer_server(repo, cache, runs_dir=Path(a.run).resolve().parent if a.run else None, index_dir=index_dir) as base:
        check_pages(base, v["name_index"], run, a.sample, r)
    print(r.text())
    return 0 if r.ok else 1


if __name__ == "__main__":
    sys.exit(main())
