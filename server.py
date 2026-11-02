"""Local HTTP server for the v2ecoli Explorer.

    python -m v2ecoli.browser --cache out/cache_main_9d146009_minimal

Endpoints (all GET, JSON):
    /api/meta                 index provenance (cache, sim_data hash, medium)
    /api/search?q=..&limit=N  ranked candidates for a free-text query
    /api/entity?id=..         one molecule: names, kind, compartments, counts
    /api/reactions?id=..      every reaction it takes part in or catalyses
    /api/runs                 recorded ledger runs available
    /api/run-molecule?id=..&run=..   count over time and what changed it, per species
    /api/run-order?run=..            the usual sequence of process calls in a tick
    /api/tick-trace?run=..&species=..&tick=N   one species' count through one tick
    /api/process?path=..&run=..      one process: contract, wiring, shared stores, run activity
    /api/process-map?run=..&exclude=A,B&only=X&unique=1   who feeds whom, through shared pools
"""
from __future__ import annotations

import argparse
import json
import threading
import traceback
import webbrowser
from functools import partial
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import numpy as np

from v2ecoli.browser.name_index import REACTION_TYPES, NameIndex, load_or_build
from v2ecoli.browser import catalog as catalog_mod
from v2ecoli.browser import process_catalog
from v2ecoli.browser import regulation as regulation_mod
from v2ecoli.browser import run_view
from v2ecoli.browser.run_view import ExchangeFluxes, MetabolismFluxes, ReactionRates, RunLedger, discover_runs

STATIC = Path(__file__).parent / "static"


class Model:
    """Everything that describes one ParCa cache: the name index, the process
    catalog and the regulation table. Loaded on first use, once."""

    def __init__(self, cache, index_dir="out/browser", flat_dir=None, index=None,
                 catalog=None, regulation=None):
        self.cache = Path(cache).resolve()
        self.index_dir, self.flat_dir = index_dir, flat_dir
        self._index = index
        self._catalog_fn, self._regulation_fn = catalog, regulation
        self._lock = threading.Lock()
        self._cat = self._reg = None

    @property
    def index(self) -> NameIndex:
        with self._lock:
            if self._index is None:
                self._index = load_or_build(self.cache, index_dir=self.index_dir, flat_dir=self.flat_dir)
            return self._index

    def catalog(self):
        if self._catalog_fn is not None:
            return self._catalog_fn()
        with self._lock:
            if self._cat is None:
                self._cat = process_catalog.load_or_build(self.cache, index_dir=self.index_dir)
            return self._cat

    def regulation(self):
        if self._regulation_fn is not None:
            return self._regulation_fn()
        with self._lock:
            if self._reg is None:
                self._reg = regulation_mod.load_or_build(self.cache, index_dir=self.index_dir)
            return self._reg

    def warm(self):
        """Build everything in the background so the first page is fast."""
        def go():
            for f in (lambda: self.index, self.catalog, self.regulation):
                try:
                    f()
                except Exception as exc:          # a cache that cannot load reports on use
                    print(f"  model {self.cache.name}: {type(exc).__name__}: {exc}")
        threading.Thread(target=go, daemon=True).start()


class Models:
    """One Model per cache directory; runs recorded from a different cache get
    that cache's model, so names and indices always match the run."""

    def __init__(self, default: Model):
        self.default = default
        self._by_cache = {default.cache: default}
        self._lock = threading.Lock()

    def for_cache(self, cache) -> Model:
        key = Path(cache).resolve()
        with self._lock:
            m = self._by_cache.get(key)
            if m is None:
                m = self._by_cache[key] = Model(key, self.default.index_dir, self.default.flat_dir)
                m.warm()
            return m


class RunRegistry(dict):
    """The recorded runs the Explorer lists, by name. ``refresh()`` picks up
    runs recorded (or replayed) after the server started, so a finished replay
    appears without a restart; models for new caches are warmed as they come."""

    def __init__(self, dirs=(), extra=(), models: "Models | None" = None):
        super().__init__()
        self.dirs = [Path(d) for d in dirs]
        self.models = models
        self._lock = threading.Lock()
        runs = [RunLedger(d) for d in extra]
        for d in self.dirs:
            runs += discover_runs(d)
        self._add(runs)

    def _add(self, runs):
        # newest recorder format first, so the default run carries order data
        for r in sorted(runs, key=lambda r: (-r.version, r.name)):
            if r.name not in self:
                self[r.name] = r
                if self.models is not None and \
                        Path(r.meta["cache_dir"]).resolve() != self.models.default.cache:
                    self.models.for_cache(r.meta["cache_dir"])

    def refresh(self):
        with self._lock:
            new = []
            for d in self.dirs:
                if not d.exists():
                    continue
                for meta in d.glob("*/meta.json"):
                    if meta.parent.name not in self and (meta.parent / "ledger.npz").exists():
                        try:
                            new.append(RunLedger(meta.parent))
                        except Exception:     # a run still being written: next time
                            continue
            self._add(new)
        return self


def lineage_info(path, runs: dict) -> dict:
    """A multigen lineage (run_condition_multigen_parquet output): its config,
    the generations whose saved state exists, what history it kept, and the
    Explorer replays already made from it."""
    d = Path(path).resolve()
    if not d.is_dir():
        return {"error": f"no run folder at {path}"}
    summ = next(d.glob("*_summary.json"), None)
    cfg, completed = {}, None
    if summ is not None:
        try:
            sj = json.loads(summ.read_text())
        except ValueError:
            sj = {}
        cfg = sj.get("run_config") or {}
        completed = sj.get("generations_completed")
    states = sorted(int(p.stem[3:]) for p in (d / "gen_dills").glob("gen*.dill") if p.stem[3:].isdigit())
    start = int(cfg.get("start_gen", 1) or 1)
    # generation N starts from gen{N-1}.dill (the first from the cache)
    replayable = sorted({start} | {g + 1 for g in states}) if summ is not None else []
    # only generations the run itself made: there is no original to check beyond
    last = start + int(completed) - 1 if completed else (max(states) if states else None)
    if last is not None:
        replayable = [g for g in replayable if g <= last]
    history = ("full history" if any(d.glob("*/history")) else
               "distilled" if (d / "distilled.pq").exists() else "saved states only")
    replays = []
    for r in runs.values():
        rp = r.meta.get("replay") or {}
        if rp.get("source_run") and Path(rp["source_run"]).resolve() == d:
            c = rp.get("check") or {}
            replays.append({"name": r.name, "generation": rp.get("generation"),
                            "identical": c.get("identical") if c.get("compared") else None,
                            "check": c})
    replays.sort(key=lambda x: x["generation"] or 0)
    try:
        rel = d.relative_to(Path.cwd())
    except ValueError:
        rel = d
    return {
        "path": str(d), "name": d.name, "experiment_id": cfg.get("experiment_id", d.name),
        "seed": cfg.get("seed"), "cache_dir": cfg.get("cache_dir"), "perturbations": cfg.get("perturbations") or {},
        "generations": cfg.get("generations"), "history": history, "saved_states": states,
        "replayable": replayable, "replays": replays, "is_lineage": summ is not None,
        "command": f"python scripts/replay_generation.py --run {rel} --generation {{N}}",
    }


class Handler(BaseHTTPRequestHandler):
    def __init__(self, *args, models: "Models", runs: dict | None = None, **kwargs):
        self.models = models
        self.runs = runs or {}
        self._use(models.default)
        super().__init__(*args, **kwargs)

    def log_message(self, fmt, *args):   # keep the terminal quiet
        pass

    def _send(self, status, body: bytes, ctype: str):
        self.send_response(status)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _json(self, obj, status=200):
        self._send(status, json.dumps(obj).encode(), "application/json")

    def _use(self, model: "Model"):
        self.model = model
        self.index = model.index
        self.catalog = model.catalog          # callables, built lazily
        self.regulation = model.regulation

    def do_GET(self):
        # One guard for every endpoint: a handler that raises (a stale cache,
        # a failed composite/catalog build, a bad id) returns a JSON 500 with
        # the message instead of resetting the connection, so the UI can show
        # what went wrong. Without this the client just sees a dropped request.
        try:
            self._route()
        except BrokenPipeError:
            raise
        except Exception as e:
            traceback.print_exc()
            try:
                self._json({"error": f"{type(e).__name__}: {e}"}, 500)
            except Exception:
                pass

    def _route(self):
        url = urlparse(self.path)
        qs = {k: v[0] for k, v in parse_qs(url.query).items()}
        # a request about a run is answered from the model of the cache that run used
        if qs.get("run") and qs["run"] not in self.runs and hasattr(self.runs, "refresh"):
            self.runs.refresh()
        run = self.runs.get(qs.get("run", ""))
        if run is not None:
            self._use(self.models.for_cache(run.meta["cache_dir"]))
        if url.path in ("/", "/index.html"):
            self._send(200, (STATIC / "index.html").read_bytes(), "text/html; charset=utf-8")
        elif url.path == "/api/meta":
            self._json(self.index.meta)
        elif url.path == "/api/search":
            try:
                limit = max(1, min(int(qs.get("limit", 12)), 50))
            except ValueError:
                limit = 12
            q = qs.get("q", "")
            results = self.index.search(q, limit)
            procs = []
            # Process matches need the composite catalog, which builds the
            # baseline (and so validates the cache). If that fails, still return
            # the molecule/reaction matches we already have rather than failing
            # the whole search.
            if self.catalog is not None and len(q.strip()) >= 3:
                try:
                    proc_hits = process_catalog.search(self.catalog(), q)
                except Exception:
                    traceback.print_exc()
                    proc_hits = []
                for p in proc_hits:
                    procs.append({"id": "process:" + p["path"], "name": p["label"], "kind": "process",
                                  "process_kind": p["kind"], "in_model": True, "in_medium": False,
                                  "n_reactions": 0, "total_count": 0, "compartments": [],
                                  "matched": {"how": "process", "text": p["process_class"].rsplit(".", 1)[-1],
                                              "exact": True}})
            rx_strong, rx_weak = [], []
            qs_ = q.strip()       # an id: has - or _, or is all capitals (ATPSYN), not 'alaT'
            id_like = any(ch in qs_ for ch in "-_") or (qs_.isupper() and len(qs_) >= 4)
            for tier, rid, how in self.index.search_reactions(q):
                r = self.index.reactions[rid]
                item = {"id": "reaction:" + rid, "name": self.index.reaction_text(rid), "kind": "reaction",
                        "reaction_type": REACTION_TYPES.get(r["type"], r["type"]), "in_model": True,
                        "in_medium": False, "n_reactions": 0, "total_count": 0, "compartments": [],
                        "rid": rid, "catalysts": [self.index.entries.get(c.split("[")[0], {}).get("short", c)
                                                  for c in r["catalysts"]][:3],
                        "matched": {"how": "reaction id" if how == rid else how,
                                    "text": rid if how == rid else
                                    (", ".join(self.index.entries.get(c.split("[")[0], {}).get("name", c)
                                               for c in r["catalysts"]) if how == "enzyme" else q),
                                    "exact": tier == 0}}
                if tier == 1 and not id_like:
                    continue          # 'alaT' inside MALATE is not a reaction match
                (rx_strong if tier <= 1 else rx_weak).append(item)
            # a process whose name starts with the query is usually what it means: list it first;
            # other process matches follow the molecules. A reaction-id query puts its
            # reactions next, otherwise reactions follow molecules
            ql = q.strip().lower()
            p_first = [x for x in procs if x["name"].lower().startswith(ql)]
            p_rest = [x for x in procs if x not in p_first]
            self._json({"q": q, "results": p_first + rx_strong + results + p_rest + rx_weak})
        elif url.path == "/api/reactions":
            eid = qs.get("id", "")
            if eid not in self.index.entries:
                self._json({"error": "unknown id"}, 404)
            else:
                self._json(self._reactions(eid, qs))
        elif url.path == "/api/runs":
            if hasattr(self.runs, "refresh"):
                self.runs.refresh()
            out = []
            for r in self.runs.values():
                cache = Path(r.meta["cache_dir"]).resolve()
                out.append(dict(r.summary(), model=cache.name,
                                model_default=cache == self.models.default.cache,
                                cache_exists=(cache / "simData.cPickle").exists(),
                                generation=r.meta.get("generation", 1),
                                replay=r.meta.get("replay")))
            self._json({"runs": out})
        elif url.path == "/api/run-molecule":
            self._json(*self._run_molecule(qs))
        elif url.path == "/api/run-order":
            run = self._run(qs)
            if run is None or not run.has_order:
                self._json({"error": "run has no order data"}, 404)
            else:
                self._json(dict(run.order(), run=run.name))
        elif url.path == "/api/tick-trace":
            run = self._run(qs)
            sp = qs.get("species", "")
            if run is None or not run.has_order or sp not in run.species_index:
                self._json({"error": "unknown run/species or no order data"}, 404)
            else:
                try:
                    tick = int(qs.get("tick", 0))
                except ValueError:
                    tick = 0
                self._json(run.tick_trace(sp, tick))
        elif url.path == "/api/process":
            self._json(*self._process(qs))
        elif url.path == "/api/process-map":
            run = self._run(qs)
            if run is None:
                self._json({"error": "no recorded runs"}, 404)
            else:
                split = lambda k: {x for x in qs.get(k, "").split(",") if x}
                m = run.process_map(exclude=split("exclude"), only=split("only") or None,
                                    unique=qs.get("unique", "1") != "0")
                for l in m["links"]:
                    for sp in l["species"]:
                        b = sp["species"].rsplit("[", 1)[0]
                        sp["id"] = b
                        sp["name"] = self.index.entries.get(b, {}).get("short", b)
                self._json(dict(m, run=run.summary()))
        elif url.path == "/api/processes":
            cat = self.catalog() if self.catalog else {"processes": {}}
            self._json({"processes": [{k: p[k] for k in ("path", "label", "kind", "process_class")}
                                      for p in cat["processes"].values()]})
        elif url.path == "/api/catalog":
            self._json(*self._catalog(qs))
        elif url.path == "/api/media":
            self._json(*self._media(qs))
        elif url.path == "/api/cell":
            self._json(*self._cell(qs))
        elif url.path == "/api/lineage":
            if hasattr(self.runs, "refresh"):
                self.runs.refresh()
            info = lineage_info(qs.get("dir", ""), self.runs)
            self._json(info, 404 if "error" in info else 200)
        elif url.path == "/api/reaction":
            self._json(*self._reaction(qs))
        elif url.path == "/api/expression":
            self._json(*self._expression(qs))
        elif url.path == "/api/entity":
            e = self.index.entity(qs.get("id", ""))
            self._json(e if e else {"error": "unknown id"}, 200 if e else 404)
        else:
            self._json({"error": "not found"}, 404)


    def _run(self, qs):
        return self.runs.get(qs.get("run", "")) or next(iter(self.runs.values()), None)

    _cell_cache: dict = {}

    def _cell(self, qs):
        """The whole cell over a run: masses, volume, growth, replication."""
        run = self._run(qs)
        if run is None:
            return {"error": "no recorded runs"}, 404
        if not run_view.CellSeries.available(run):
            return {"error": "this run kept no listener history (record it with parquet output)",
                    "run": run.name}, 404
        cs = self._cell_cache.get(run.name)
        if cs is None:
            cs = self._cell_cache[run.name] = run_view.CellSeries(run)
        rnd = lambda a: [None if not np.isfinite(v) else round(float(v), 6) for v in a]
        return {"run": run.name, "summary": run.summary(), "time": rnd(cs.time),
                "series": {k: rnd(v) for k, v in cs.series.items()}, "units": cs.units,
                "events": cs.events(), "cell": cs.summary(), "divided": bool(run.meta.get("divided"))}, 200

    def _run_molecule(self, qs):
        run = self._run(qs)
        if run is None:
            return {"error": "no recorded runs"}, 404
        eid = qs.get("id", "")
        e = self.index.entries.get(eid)
        if e is None:
            return {"error": "unknown id"}, 404
        if eid.startswith("unique:"):
            v = run.unique(eid.split(":", 1)[1])
            return {"run": run.summary(),
                    "matches_index": run.meta["sim_data_sha256"] == self.index.meta.get("sim_data_sha256"),
                    "species": [dict(v, partition=[], metabolism=None)] if v else []}, 200
        species = []
        for c in e["compartments"]:
            v = run.species(c["species"])
            if v is not None:
                v["partition"] = run.partition(c["species"])
                v["metabolism"] = self._metabolism_split(run, c["species"])
                species.append(v)
        wu = run.writer_unique()
        for v in species:
            for w in v["writers"]:
                if w["writer"] in wu:
                    w["unique"] = wu[w["writer"]]
        return {"run": run.summary(),
                "matches_index": run.meta["sim_data_sha256"] == self.index.meta.get("sim_data_sha256"),
                "species": [s for s in species if s is not None]}, 200


    def _process(self, qs):
        if self.catalog is None:
            return {"error": "no process catalog"}, 404
        cat = self.catalog()
        path = qs.get("path", "")
        p = cat["processes"].get(path)
        if p is None:
            return {"error": "unknown process"}, 404
        out = dict(p)
        out["shared_stores"] = _shared_stores(cat, path)
        run = self._run(qs)
        if run is not None:
            v = run.process(path)
            if v is not None:
                names = lambda sp: dict(sp, name=self.index.entries.get(sp["species"].rsplit("[", 1)[0], {}).get("short", sp["species"]),
                                        id=sp["species"].rsplit("[", 1)[0])
                v["molecules"] = [names(m) for m in v["molecules"]]
                if v.get("partition"):
                    for k in ("short", "unused", "top"):
                        v["partition"][k] = [names(m) for m in v["partition"][k]]
                if run.has_order:
                    o = run.order()
                    v["order"] = [{"path": s["path"], "label": s["label"], "kind": s["kind"]} for s in o["steps"]]
            out["run"] = run.summary()
            out["activity"] = v
        return out, 200

    _flux_cache: dict = {}
    _rate_cache: dict = {}

    def _rates_for(self, qs, out):
        flags = (self.catalog().get("flags") if self.catalog else None) or {}
        run = self._run(qs)
        if run is None or run.meta.get("sim_data_sha256") != self.index.meta.get("sim_data_sha256") \
                or not MetabolismFluxes.available(run):
            return None, run
        rates = self._rate_cache.get(run.name)
        if rates is None:
            try:
                rates = self._rate_cache[run.name] = ReactionRates(run, flags.get("kinetic_reactions"))
            except Exception as exc:
                out["rate_error"] = f"{type(exc).__name__}: {exc}"
                return None, run
        out["run"] = run.name
        return rates, run

    def _enrich(self, r, rates):
        """Sources, rate constants, kinetics and run rate for one reaction."""
        from v2ecoli.browser.provenance import definition_of
        srcs = (self.regulation() if self.regulation else {}).get("sources") or {}
        rsrc = srcs.get("reactions") or {}
        kind = {"complexation": "complexation", "equilibrium": "equilibrium",
                "metabolic": "metabolic"}.get(r.get("type"))
        if kind:
            d = definition_of(rsrc, kind, r["id"], r.get("base"))
            if d:
                r["definition"] = d
        if r.get("type") == "complexation" and rsrc.get("complexation"):
            r["complexation"] = rsrc["complexation"]
        if r.get("type") != "metabolic":
            b = (srcs.get("binding") or {}).get(r["id"])
            if b:
                r["binding"] = b
            return r
        kin = srcs.get("kinetics") or {}
        k = kin.get(r["id"]) or kin.get(r["id"] + " (reverse)")
        if k:
            r["kinetics"] = k
        if rates is not None:
            r["rate"] = rates.of(r["id"])
        return r

    _catalog_cache: dict = {}

    def _catalog_rows(self, kind, qs):
        """(columns, rows, filters, summary) for one category, model and run."""
        out: dict = {}
        rates, run = self._rates_for(qs, out)
        run_ok = run is not None and run.meta.get("sim_data_sha256") == self.index.meta.get("sim_data_sha256")
        key = (id(self.index), run.name if run_ok else None, kind)
        hit = self._catalog_cache.get(key)
        if hit is not None:
            return hit, (run.name if run_ok else None)
        if kind == "metabolites":
            mf = None
            if rates is not None:
                mf = self._flux_cache.get(run.name) or MetabolismFluxes(run)
                self._flux_cache[run.name] = mf
            built = catalog_mod.metabolites(self.index, run if run_ok else None, mf, rates)
        elif kind == "proteins":
            series = None
            reg = self.regulation()
            if run_ok and regulation_mod.ExpressionSeries.available(run):
                series = self._expr_cache.get(run.name) or regulation_mod.ExpressionSeries(run, reg)
                self._expr_cache[run.name] = series
            built = catalog_mod.proteins(self.index, reg, run if run_ok else None, series)
        elif kind == "reactions":
            built = catalog_mod.reactions(self.index, self.regulation(), rates)
        elif kind == "complexes":
            built = catalog_mod.complexes(self.index, self.regulation(), run if run_ok else None)
        elif kind == "tus":
            series = None
            reg = self.regulation()
            if run_ok and regulation_mod.ExpressionSeries.available(run):
                series = self._expr_cache.get(run.name) or regulation_mod.ExpressionSeries(run, reg)
                self._expr_cache[run.name] = series
            built = catalog_mod.tus(self.index, reg, series)
        elif kind == "tfs":
            series = None
            reg = self.regulation()
            if run_ok and regulation_mod.ExpressionSeries.available(run):
                series = self._expr_cache.get(run.name) or regulation_mod.ExpressionSeries(run, reg)
                self._expr_cache[run.name] = series
            built = catalog_mod.tfs(self.index, reg, series)
        elif kind == "processes":
            built = catalog_mod.processes(self.catalog(), run if run_ok else None)
        elif kind == "unique":
            built = catalog_mod.unique(self.index, self.catalog() if self.catalog else {}, run if run_ok else None)
        elif kind == "parameters":
            sub = qs.get("sub") or "scalars"
            key = (id(self.index), None, kind, sub)       # no run columns; one table per subcategory
            hit = self._catalog_cache.get(key)
            if hit is not None:
                return hit, None
            built = catalog_mod.parameters(self.index, self.regulation(), self.catalog(), sub)
            self._catalog_cache[key] = built
            return built, None
        else:
            return None, None
        self._catalog_cache[key] = built
        return built, (run.name if run_ok else None)

    def _catalog(self, qs):
        kind = qs.get("kind", "")
        if kind == "counts":
            reg = self.regulation()
            n_met = sum(1 for e in self.index.entries.values()
                        if e.get("kind") in catalog_mod.METABOLITE_KINDS and e.get("in_model"))
            n_cplx = self._catalog_rows("complexes", {})[0][3]["total"]      # same rule as the page
            return {"metabolites": n_met, "proteins": len(reg["monomers"]), "complexes": n_cplx,
                    "tus": len(reg["tus"]),
                    "reactions": len(self.index.reactions), "tfs": len(reg["tfs"]),
                    "processes": len(self.catalog()["processes"]),
                    "unique": sum(1 for k in self.index.entries if k.startswith("unique:")),
                    "parameters": sum(catalog_mod.param_counts(reg, self.catalog(), self.index).values())}, 200
        built, run_name = self._catalog_rows(kind, qs)
        if built is None:
            return {"error": f"unknown category {kind!r}", "kinds": list(catalog_mod.KINDS)}, 404
        cols, rows, filters, summary = built
        try:
            page = max(0, int(qs.get("page", 0)))
            size = max(1, min(int(qs.get("size", 100)), 500))
        except ValueError:
            page, size = 0, 100
        fl = [f for f in qs.get("f", "").split(",") if f]
        total, page_rows = catalog_mod.query(rows, qs.get("q", ""), fl, qs.get("sort") or None,
                                             qs.get("dir", "desc") != "asc", page, size)
        out = {"kind": kind, "title": catalog_mod.KINDS[kind], "columns": cols, "filters": filters,
               "summary": summary, "total": total, "page": page, "size": size, "rows": page_rows,
               "run": run_name}
        if kind == "parameters":
            counts = catalog_mod.param_counts(self.regulation(), self.catalog(), self.index)
            out["sub"] = qs.get("sub") or "scalars"
            out["subs"] = [{"key": k, "label": lab, "help": h, "count": counts.get(k, 0)}
                           for k, lab, h in catalog_mod.PARAM_SUBS]
        return out, 200

    _exch_cache: dict = {}

    def _media(self, qs):
        """The medium (recipe, or the run's), the model's conditions, and the
        run's exchange with the environment."""
        reg = self.regulation()
        md = reg.get("media") or {}
        name = lambda b: self.index.entries.get(b, {}).get("short", b)
        cond = md.get("condition")
        out = {"condition": cond, "conditions": [], "tf_conditions": [], "run": None, "exchange": None}
        for c, v in (md.get("conditions") or {}).items():
            out["conditions"].append(dict(v, name=c, current=c == cond))
        for tf, v in (md.get("tf_conditions") or {}).items():
            t = next((x for x in reg["tfs"] if x["id"] == tf), {})
            g = t.get("gene") or tf
            out["tf_conditions"].append(dict(v, tf=tf, name=g[:1].upper() + g[1:]))
        run = self._run(qs)
        media_id = qs.get("medium") or (md.get("conditions", {}).get(cond, {}) or {}).get("nutrients")
        if run is not None and run.meta.get("sim_data_sha256") == self.index.meta.get("sim_data_sha256") \
                and run.meta.get("parquet_dir") and Path(run.meta["parquet_dir"]).exists():
            ex = self._exch_cache.get(run.name)
            if ex is None:
                try:
                    ex = self._exch_cache[run.name] = ExchangeFluxes(run, md.get("exchange_ids") or [])
                except Exception as exc:
                    out["exchange_error"] = f"{type(exc).__name__}: {exc}"
            if ex is not None:
                out["run"] = run.name
                if not qs.get("medium") and ex.media_ids:
                    media_id = ex.media_ids[0]
                out["run_media"] = ex.media_ids
                rows = []
                for i, sid in enumerate(ex.ids):
                    b = sid.rsplit("[", 1)[0]
                    rows.append({"species": sid, "id": b, "name": name(b), "mean": float(ex.mean[i]),
                                 "lo": float(ex.lo[i]), "hi": float(ex.hi[i])})
                rows.sort(key=lambda r: -abs(r["mean"]))
                out["exchange"] = rows
        recipe = (md.get("media") or {}).get(media_id) or {}
        out["medium"] = media_id
        out["media_ids"] = sorted((md.get("media") or {}).keys())
        out["composition"] = sorted(
            ({"id": k, "name": name(k), "mM": v, "unlimited": v is None} for k, v in recipe.items()),
            key=lambda r: (not r["unlimited"] and not r["mM"], r["name"].lower()))
        return out, 200

    def _reactions(self, eid, qs):
        rxns = self.index.reactions_of(eid)
        out = {"id": eid, "reactions": rxns}
        rates, _ = self._rates_for(qs, out)
        for r in rxns:
            self._enrich(r, rates)
        flags = (self.catalog().get("flags") if self.catalog else None) or {}
        out["kinetic_objective_weight"] = flags.get("kinetic_objective_weight")
        rsrc = ((self.regulation() if self.regulation else {}).get("sources") or {}).get("reactions") or {}
        seen = set()
        out["removed"] = [x for x in (rsrc.get("removed") or {}).get(eid, [])
                          if not (x["id"] in seen or seen.add(x["id"]))]
        return out

    def _reaction(self, qs):
        rid = qs.get("id", "")
        r = self.index.reaction(rid)
        if r is None:
            return {"error": "unknown reaction"}, 404
        out = {}
        rates, run = self._rates_for(qs, out)
        self._enrich(r, rates)
        flags = (self.catalog().get("flags") if self.catalog else None) or {}
        out.update(reaction=r, text=self.index.reaction_text(rid),
                   kinetic_objective_weight=flags.get("kinetic_objective_weight"))
        base = r.get("base") or rid
        out["instances"] = [{"id": x, "catalysts": [c["short"] for c in self.index.reaction(x)["catalysts"]]}
                            for x in self.index.instances_of(base) if x != rid][:20]
        if base != rid and base in self.index.reactions:
            out["parent"] = base
        series = rates.series(rid) if rates is not None and r.get("type") == "metabolic" else None
        if series:
            out["series"] = series
            v = np.asarray(series["rate"])
            out["stats"] = {"mean": float(v.mean()), "peak": float(v[np.argmax(np.abs(v))]) if len(v) else 0.0,
                            "turnovers": float(np.abs(v).sum()), "net": float(v.sum()),
                            "active_frac": float((np.abs(v) > 0.5).mean()) if len(v) else 0.0,
                            "n_ticks": int(len(v))}
        if run is not None:
            out["participants"] = self._reaction_participants(run, r, series)
            out["enzymes"] = self._reaction_enzymes(run, r, series)
        return out, 200

    @staticmethod
    def _bins(v, n=48):
        v = np.asarray(v, float)
        if not len(v):
            return []
        edges = np.linspace(0, len(v), min(n, len(v)) + 1).astype(int)
        return [float(v[a:b].mean()) for a, b in zip(edges[:-1], edges[1:])]

    def _reaction_participants(self, run, r, series):
        """Each molecule's count over the run and, for an FBA reaction, its
        share of all FBA flux making / using that molecule over the run
        (rate x stoichiometry summed per reaction, from the metabolism split)."""
        out = []
        mf = None
        if series:
            mf = self._flux_cache.get(run.name)
            if mf is None:
                try:
                    mf = self._flux_cache[run.name] = MetabolismFluxes(run)
                except Exception:
                    mf = None
        for side, ps in (("reactant", r["left"]), ("product", r["right"])):
            for p in ps:
                c = run.bulk_counts(p["species"])
                row = {"species": p["species"], "id": p["id"], "short": p["short"], "side": side,
                       "coeff": p.get("coeff", 1), "compartment": p["compartment"]}
                if c is not None and len(c):
                    row.update(first=float(c[0]), last=float(c[-1]), spark=self._bins(c))
                if series and mf is not None:
                    sp = mf.split(p["species"], top=100000)
                    if sp:
                        me = next((x for x in sp["reactions"] if x["reaction"] == r["id"]), None)
                        tot_made = sum(x["made"] for x in sp["reactions"])
                        tot_used = sum(x["used"] for x in sp["reactions"])
                        if me:
                            row["made_here"], row["used_here"] = me["made"], me["used"]
                            row["fba_made"], row["fba_used"] = tot_made, tot_used
                            row["n_fba_reactions"] = sp["n_reactions"]
                out.append(row)
        return out

    def _reaction_enzymes(self, run, r, series):
        srcs = (self.regulation() if self.regulation else {}).get("sources") or {}
        k = (srcs.get("kinetics") or {}).get(r["id"]) or {}
        kcat = (k.get("kcat_range") or [None, None])[1] if k.get("used_in_fba") else None
        out = []
        for c in r["catalysts"]:
            cnt = run.bulk_counts(c["species"])
            if cnt is None:
                continue
            row = {"species": c["species"], "id": c["id"], "short": c["short"],
                   "first": float(cnt[0]), "last": float(cnt[-1]), "mean": float(cnt.mean()), "spark": self._bins(cnt)}
            if kcat and series and len(r["catalysts"]) == 1:
                cap = kcat * cnt[: len(series["rate"])]
                with np.errstate(divide="ignore", invalid="ignore"):
                    used = np.abs(np.asarray(series["rate"])) / cap
                ok = np.isfinite(used)
                row["kcat"] = kcat
                row["capacity_mean"] = float(cap.mean())
                row["used_frac"] = float(used[ok].mean()) if ok.any() else None
            out.append(row)
        return out
    _expr_cache: dict = {}
    _gene_maps: dict = {}

    def _genes(self):
        """EcoCyc gene frame -> symbol and the entity to link (protein first)."""
        gm = Handler._gene_maps.setdefault(id(self.index), {})
        if not gm:
            best = {}
            for eid, e in self.index.entries.items():
                g = e.get("gene")
                if not g or not g.get("id"):
                    continue
                r = 0 if "protein" in (e.get("kind") or "") else 1
                if g["id"] not in best or r < best[g["id"]][0]:
                    best[g["id"]] = (r, {"symbol": g.get("symbol") or g["id"], "entity": eid,
                                         "url": g.get("url")})
            gm.update({k: v[1] for k, v in best.items()})
        return gm

    def _expression(self, qs):
        if self.regulation is None:
            return {"error": "no regulation table"}, 404
        eid = qs.get("id", "")
        e = self.index.entries.get(eid)
        if e is None:
            return {"error": "unknown id"}, 404
        reg = self.regulation()
        flags = (self.catalog().get("flags") if self.catalog else None) or {}
        run = self._run(qs)
        series = None
        if run is not None and run.meta.get("sim_data_sha256") == self.index.meta.get("sim_data_sha256") \
                and regulation_mod.ExpressionSeries.available(run):
            series = self._expr_cache.get(run.name)
            if series is None:
                try:
                    series = self._expr_cache[run.name] = regulation_mod.ExpressionSeries(run, reg)
                except Exception as exc:
                    series = None
                    flags = dict(flags, series_error=f"{type(exc).__name__}: {exc}")
        symbol = (e.get("gene") or {}).get("symbol")
        v = regulation_mod.expression_view(reg, eid, symbol, series=series,
                                           autoreg_wired=bool(flags.get("dnaa_autoreg_wired")))
        if v is None:
            return {"id": eid, "none": True}, 200
        genes = self._genes()
        name = lambda b: self.index.entries.get(b, {}).get("short", b)

        def gene(gid):
            g = genes.get(gid)
            return {"id": gid, "symbol": g["symbol"] if g else gid,
                    "entity": g["entity"] if g else None, "url": g["url"] if g else None}
        for t in v["tus"]:
            t["genes"] = [gene(g) for g in t["genes"]]
            t["name"] = name(t["id"].rsplit("[", 1)[0])
            for x in t["tfs"]:
                x["name"] = name(x["id"])
            if t.get("attenuated"):
                adj = reg["tus"][t["index"]]["attenuation_adj"]
                t["attenuation_adj"] = adj
        for c in v["cistrons"]:
            c["gene"] = gene(c["gene_id"])
        if v["tf"]:
            v["tf"]["name"] = name(v["tf"]["id"])
            for x in v["tf"]["targets"] + v["tf"]["listed_unfitted"]:
                x["genes"] = [gene(g) for g in x["genes"]]
        if v["subunits"]:
            for x in v["subunits"]:
                x["name"] = name(x["monomer"])
                x["gene"] = (self.index.entries.get(x["monomer"], {}).get("gene") or {}).get("symbol")
        if v["monomer"] and v["monomer"].get("run"):
            for p in v["monomer"]["run"]["parts"]:
                b = p["where"].rsplit("[", 1)[0]
                if p["kind"] == "bound TF":
                    p["name"], p["id"] = f"{name(b)} on promoters", b
                else:
                    p["name"] = name(b) if p["kind"] in ("free", "complex") else p["where"].replace("_", " ")
                    p["id"] = b if p["kind"] in ("free", "complex") else None
        if v["monomer"]:
            held = {sid for sid, _ in reg["membership"].get(eid, [])}
            bad = [x for x in reg.get("not_unpacked", []) if any(k in held for k, c in x["stoich"].items() if c < 0)]
            v["listener_overcount"] = [x["reaction"] for x in bad]
            v["listener_overcount_products"] = sorted({k for x in bad for k, c in x["stoich"].items()
                                                       if c > 0 and k.rsplit("[", 1)[0] != eid
                                                       and k not in reg["membership"].get(eid, [])
                                                       and not any(k == sid for sid, _ in reg["membership"].get(eid, []))})
        v["flags"] = {k: x for k, x in flags.items() if k != "kinetic_reactions"}
        v["run"] = run.summary() if series is not None else None
        v["not_unpacked"] = reg.get("not_unpacked", [])
        return v, 200

    def _metabolism_split(self, run, species_id):
        if not MetabolismFluxes.available(run):
            return None
        mf = self._flux_cache.get(run.name)
        if mf is None:
            try:
                mf = self._flux_cache[run.name] = MetabolismFluxes(run)
            except Exception as exc:          # parquet missing/odd: say so, don't 500
                return {"error": f"{type(exc).__name__}: {exc}"}
        split = mf.split(species_id)
        if split is None:
            return None
        for r in split["reactions"]:
            r["equation"] = self._equation(r["reaction"])
            rx = self.index.reactions.get(r["reaction"])
            r["ecocyc"] = rx.get("ecocyc") if rx else None
        return split

    def _equation(self, rid):
        r = self.index.reactions.get(rid)
        if r is None:
            return None
        side = lambda sign: " + ".join(
            (f"{abs(c):g} " if abs(c) != 1 else "") + self.index._participant(sp)["short"]
            + (f"[{sp.rsplit('[', 1)[1]}" if not sp.endswith("[c]") else "")
            for sp, c in r["stoich"].items() if (c > 0) == sign)
        return f"{side(False)} {'⇌' if r['reversible'] else '→'} {side(True)}"


COMMON_STORE_MIN = 9   # a store wired to more processes than this is "common"


def _overlap(a: str, b: str) -> bool:
    """Same store, or one nested in the other (allocate vs allocate/<process>)."""
    return a == b or a.startswith(b + "/") or b.startswith(a + "/")


def _shared_stores(cat: dict, path: str) -> dict:
    """Stores this process is wired to read or write, and which other processes
    are wired to the same store (or a parent / child of it). Stores nearly
    every process is wired to (bulk, listeners, global_time ...) are returned
    separately as `common`, so the specific channels stand out.

    This is wiring, not activity: a port wired to a store may not write to it
    every tick (bulk activity is in the run ledger instead)."""
    procs = {q: p for q, p in cat["processes"].items() if p["kind"] != "unique update"}
    me = cat["processes"][path]
    channels, common = [], []
    for st in sorted(set(me["inputs"].values()) | set(me["outputs"].values())):
        if st.startswith("{"):
            continue
        # listeners are wired to read nearly everything; leave them out of the lists
        writers = [p["label"] for q, p in procs.items() if q != path and p["kind"] != "listener"
                   and any(_overlap(st, v) for v in p["outputs"].values())]
        readers = [p["label"] for q, p in procs.items() if q != path and p["kind"] != "listener"
                   and any(_overlap(st, v) for v in p["inputs"].values())]
        row = {"store": st, "reads": st in me["inputs"].values(), "writes": st in me["outputs"].values(),
               "other_writers": writers, "other_readers": readers}
        # listeners read almost everything; they do not make a store "common"
        active = {p["label"] for q, p in procs.items() if q != path and p["kind"] not in ("listener", "infrastructure")
                  and p["label"] in set(writers) | set(readers)}
        (common if len(active) >= COMMON_STORE_MIN else channels).append(row)
    return {"channels": channels, "common": common}


def make_server(index: NameIndex | None = None, host="127.0.0.1", port=8334, runs=None, catalog=None,
                regulation=None, models: "Models | None" = None) -> ThreadingHTTPServer:
    if models is None:
        models = Models(Model(index.meta.get("cache_dir", "."), index=index,
                              catalog=catalog, regulation=regulation))
    if not isinstance(runs, RunRegistry):
        reg = RunRegistry(models=models)
        reg._add(list(runs or []))
        runs = reg
    return ThreadingHTTPServer((host, port), partial(Handler, models=models, runs=runs))


def main(argv=None):
    p = argparse.ArgumentParser(description="v2ecoli Explorer")
    p.add_argument("--cache", required=True, help="ParCa cache dir (simData.cPickle + initial_state.json)")
    p.add_argument("--index-dir", default="out/browser", help="where the built name index is kept")
    p.add_argument("--flat-dir", default=None, help="vEcoli flat files (default: installed package)")
    p.add_argument("--host", default="127.0.0.1")
    p.add_argument("--port", type=int, default=8334)
    p.add_argument("--open", action="store_true", help="open a browser tab")
    p.add_argument("--runs-dir", default="out/browser/runs",
                   help="folder of recorded ledger runs (python -m v2ecoli.browser.ledger)")
    p.add_argument("--run", action="append", default=[], help="an extra recorded run dir (repeatable)")
    a = p.parse_args(argv)

    default = Model(a.cache, index_dir=a.index_dir, flat_dir=a.flat_dir)
    index = default.index
    default.warm()
    models = Models(default)
    runs = RunRegistry(dirs=[a.runs_dir], extra=a.run, models=models)
    srv = make_server(host=a.host, port=a.port, runs=runs, models=models)
    url = f"http://{a.host}:{a.port}/"
    print(f"v2ecoli Explorer: {url}  ({index.meta['n_entries']:,} entries, "
          f"sim_data {index.meta['sim_data_sha256'][:12]}; {len(runs)} recorded run(s))")
    if a.open:
        threading.Timer(0.5, webbrowser.open, (url,)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
