"""Which of one model's molecules, reactions and processes are which of another's.

Any two models: two builds (branches) of one model, two models of one organism, or models of different
organisms. Only what both models' own views say is used, and every pair records what it rests on (its
``basis``), strongest first:

* **same id**: the two models name things in one scheme (the same family, or the same linked database);
* **same gene**: proteins by their gene's symbol; transcription units and transcription factors by
  their genes; complexes by matched subunits in the same numbers;
* **same name**: metabolites by name or synonym;
* **same participants**: reactions whose matched participants, and coefficients, are the same;
* **same name** (processes): the name the pages show; a shared name says only that.

Only one-to-one pairs are made. A key that names more than one thing on either side pairs nothing, and the
items are listed as ambiguous rather than guessed (viva-mgen gives the symbol ``dnaB`` to two genes).
"""
from __future__ import annotations

import re
from collections import defaultdict

from viva_wholecell_explorer.catalog import METABOLITE_KINDS, base_of

#: the roles a process can have: the vocabulary every model's process catalog uses (``processes[].roles``,
#: declared by the model's own builder with its reason), so two models' processes can be grouped by what they
#: are for. key -> label
ROLES = {
    "replication": "Replication",
    "replication_initiation": "Replication initiation",
    "chromosome": "Chromosome structure & maintenance",
    "transcription": "Transcription",
    "transcriptional_regulation": "Transcriptional regulation",
    "rna_processing": "RNA processing & modification",
    "rna_decay": "RNA decay",
    "translation": "Translation",
    "trna_charging": "tRNA charging",
    "protein_maturation": "Protein maturation & activation",
    "complexation": "Complexation",
    "protein_decay": "Protein degradation",
    "metabolism": "Metabolism",
    "environment": "Environment & medium",
    "growth_division": "Growth & division",
    "envelope_host": "Cell envelope & host interaction",
    "allocation": "Resource allocation",
    "infrastructure": "Infrastructure",
}

#: roles that say what a process is not (bookkeeping: listeners, state updates, emitters, clocks): shown, never
#: paired across models, since bookkeeping is how a simulator is built, not something the cell does
UNPAIRED_ROLES = {"infrastructure"}

#: the lists a match is made for, in the front page's order
KINDS = ("metabolites", "proteins", "complexes", "tus", "tfs", "reactions", "processes")

BASIS = {
    "id": "same id",
    "gene": "same gene symbol",
    "genes": "same genes",
    "subunits": "identical subunit stoichiometry",
    "cofactors": "identical subunit and cofactor stoichiometry",
    "name": "same name",
    "synonym": "same name or synonym",
    "participants": "same participants",
    "process": "same name (function not compared)",
}


def _clean(text) -> str:
    """A name, compared: without markup, case or surrounding space."""
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", str(text or ""))).strip().lower()


def _symbols(text) -> set:
    """A gene symbol field, as symbols ("spx, yjbD" names two)."""
    return {s.strip().lower() for s in str(text or "").split(",") if s.strip()}


def one_to_one(keys_a: dict, keys_b: dict) -> tuple[dict, set, set]:
    """Pair items by their keys: ``keys_x``: item -> set of keys. A pairs with B when every key of A that B's
    side has points at B alone, and B's keys point back at A alone. Returns (a -> b, ambiguous a, ambiguous b)."""
    by_a, by_b = defaultdict(set), defaultdict(set)
    for a, ks in keys_a.items():
        for k in ks:
            by_a[k].add(a)
    for b, ks in keys_b.items():
        for k in ks:
            by_b[k].add(b)
    pairs, amb_a, amb_b = {}, set(), set()
    for a, ks in keys_a.items():
        shared = [k for k in ks if k in by_b]
        if not shared:
            continue
        bs = set().union(*(by_b[k] for k in shared))
        as_ = set().union(*(by_a[k] for k in shared))
        if len(bs) == 1 and as_ == {a}:
            b = next(iter(bs))
            back = [k for k in keys_b[b] if k in by_a]
            if set().union(*(by_a[k] for k in back)) == {a}:
                pairs[a] = b
                continue
        amb_a.add(a)
        amb_b |= bs
    return pairs, amb_a, amb_b - set(pairs.values())


class Side:
    """What one model's views say, for matching: its index, regulation and catalog."""

    def __init__(self, index, reg, cat, same_scheme: bool):
        self.index, self.reg, self.cat, self.same_scheme = index, reg, cat, same_scheme
        self.entries = index.entries

    def ids(self, kind) -> list:
        e, reg = self.entries, self.reg
        if kind == "metabolites":
            return [k for k, x in e.items() if x.get("kind") in METABOLITE_KINDS and x.get("in_model")]
        if kind == "proteins":
            return list(reg["monomers"])
        if kind == "complexes":                  # as the Complexes list has them
            from viva_wholecell_explorer import catalog as catalog_mod
            return [r["id"] for r in catalog_mod.complexes(self.index, reg)[1]]
        if kind == "tus":
            return [base_of(t["id"]) for t in reg["tus"]]
        if kind == "tfs":
            return [t["id"] for t in reg["tfs"]]
        if kind == "reactions":
            return list(self.index.reactions)
        if kind == "processes":
            return ["process:" + k for k in (self.cat.get("processes") or {})]
        return []

    def name(self, kind, i) -> str:
        if kind == "processes":
            p = (self.cat.get("processes") or {}).get(i.split(":", 1)[1], {})
            return p.get("label") or i
        x = self.entries.get(i) or {}
        return x.get("short") or x.get("name") or i

    def roles(self) -> dict:
        """process id -> the roles its model declares for it (the known ones: ``ROLES``)."""
        procs = self.cat.get("processes") or {}
        return {"process:" + k: [r for r in (p.get("roles") or []) if r in ROLES] for k, p in procs.items()
                if any(r in ROLES for r in (p.get("roles") or []))}

    def gene_symbols(self) -> dict:
        """gene id -> its symbols, from the entries that carry a gene (proteins, RNAs)."""
        out = {}
        for x in self.entries.values():
            g = x.get("gene") or {}
            if g.get("id") and g.get("symbol"):
                out.setdefault(g["id"], _symbols(g["symbol"]))
        return out


def match(a: Side, b: Side) -> dict:
    """Every list's pairs: kind -> {"pairs": {a_id: {"id", "name", "basis"}}, "only_a": [...], "only_b": [...],
    "ambiguous_a": [...], "ambiguous_b": [...]}. Later kinds build on earlier ones (complexes on proteins,
    reactions on everything they name)."""
    out: dict = {}
    by_species: dict = {}                        # a's entry -> b's entry, for reactions

    def record(kind, pairs: dict, basis: dict, amb_a=(), amb_b=()):
        ids_a, ids_b = a.ids(kind), b.ids(kind)
        taken = set(pairs.values())
        out[kind] = {
            "pairs": {x: {"id": y, "name": b.name(kind, y), "basis": BASIS[basis[x]]} for x, y in pairs.items()},
            "only_a": [x for x in ids_a if x not in pairs],
            "only_b": [{"id": y, "name": b.name(kind, y)} for y in ids_b if y not in taken],
            "ambiguous_a": sorted(set(amb_a) - set(pairs)), "ambiguous_b": sorted(set(amb_b) - taken),
            "n_a": len(ids_a), "n_b": len(ids_b)}

    def by_id(kind) -> tuple[dict, dict]:
        """Same id, when both models name things in one scheme."""
        if not (a.same_scheme and b.same_scheme):
            return {}, {}
        common = set(a.ids(kind)) & set(b.ids(kind))
        return {x: x for x in common}, {x: "id" for x in common}

    def keyed(kind, keys_a, keys_b, label):
        pairs, basis = by_id(kind)
        rest_a = {k: v for k, v in keys_a.items() if k not in pairs and v}
        taken = set(pairs.values())
        rest_b = {k: v for k, v in keys_b.items() if k not in taken and v}
        p, amb_a, amb_b = one_to_one(rest_a, rest_b)
        pairs.update(p)
        basis.update({x: label(x) for x in p})
        record(kind, pairs, basis, amb_a, amb_b)

    # proteins, by their gene's symbol
    def prot_keys(side):
        return {m: _symbols(((side.entries.get(m) or {}).get("gene") or {}).get("symbol")) for m in side.ids("proteins")}
    keyed("proteins", prot_keys(a), prot_keys(b), lambda x: "gene")
    prot = {x: v["id"] for x, v in out["proteins"]["pairs"].items()}

    # metabolites, by name (and synonyms)
    def met_keys(side):
        keys, primary = {}, {}
        for m in side.ids("metabolites"):
            x = side.entries[m]
            primary[m] = _clean(x.get("name"))
            keys[m] = {primary[m]} | {_clean(t[1]) for t in x.get("texts") or [] if t[0] == "synonym"
                                       and not str(t[1]).startswith("formula ")}
            keys[m].discard("")
        return keys, primary
    ka, pa = met_keys(a)
    kb, pb = met_keys(b)
    keyed("metabolites", ka, kb, lambda x: "name")
    for x, v in out["metabolites"]["pairs"].items():          # by name, or only through a synonym
        if v["basis"] == BASIS["name"] and pa.get(x) != pb.get(v["id"]):
            v["basis"] = BASIS["synonym"]

    # complexes, by matched subunits in the same numbers, and the small molecules their formation binds
    # (DnaA-ATP and DnaA-ADP hold one DnaA each: told apart by the ATP or ADP their reaction binds)
    met = {x: v["id"] for x, v in out["metabolites"]["pairs"].items()}

    def cofactors(side) -> dict:
        """complex -> the small molecules (base id, count) it is made with: the components its model lists for
        it (``entries[c]["components"]``), else the metabolites its formation reaction consumes."""
        mets = set(side.ids("metabolites"))
        listed = {c: [(m, float(n)) for m, n in x["components"]]
                  for c, x in side.entries.items() if x.get("components")}
        subs = {c: {s["monomer"] for s in v} for c, v in (side.reg.get("complexes") or {}).items()}
        got: dict = {}
        for x in side.index.reactions.values():
            st = {base_of(s): float(c) for s, c in (x.get("stoich") or {}).items()}
            for prod, c in st.items():
                if c <= 0 or prod in mets or prod in listed:
                    continue
                consumed = {m for m, k in st.items() if k < 0}
                # its formation binds its own subunits (DnaA + ADP -> DnaA-ADP), not another complex's change
                # (DnaA-ATP + water -> DnaA-ADP + Pi): that reaction is preferred when there are several
                own = bool(subs.get(prod)) and subs[prod] <= consumed
                if prod not in got or (own and not got[prod][0]):
                    got[prod] = (own, [(m, -k) for m, k in st.items() if k < 0 and m in mets])
        return {**{c: v for c, (_, v) in got.items()}, **listed}

    cof_a, cof_b = cofactors(a), cofactors(b)
    with_cof: set = set()

    def cplx_keys(side, rename, rename_met, cof):
        comps = side.reg.get("complexes") or {}
        keys = {}
        for c in side.ids("complexes"):
            subs = comps.get(c) or []
            mapped = [(rename(s["monomer"]), s["n"]) for s in subs]
            extra = [("met", rename_met(m), n) for m, n in cof.get(c) or []]
            if subs and all(m for m, _ in mapped) and all(m for _, m, _ in extra):
                keys[c] = {frozenset(mapped + extra)}
                if extra and side is a:
                    with_cof.add(c)
            else:
                keys[c] = set()
        return keys
    keyed("complexes", cplx_keys(a, prot.get, met.get, cof_a), cplx_keys(b, lambda m: m, lambda m: m, cof_b),
          lambda x: "cofactors" if x in with_cof else "subunits")

    # transcription units, by their genes
    def tu_keys(side, rename=lambda s: s):
        sym, keys = side.gene_symbols(), {}
        for t in side.reg["tus"]:
            genes = [sym.get(side.reg["cistrons"][c]["gene_id"]) for c in t["cistrons"]]
            keys[base_of(t["id"])] = ({frozenset().union(*genes)} if genes and all(genes) else set())
        return keys
    keyed("tus", tu_keys(a), tu_keys(b), lambda x: "genes")

    # transcription factors, by their gene
    def tf_keys(side):
        return {t["id"]: _symbols(t.get("gene")) for t in side.reg["tfs"]}
    keyed("tfs", tf_keys(a), tf_keys(b), lambda x: "gene")

    # reactions, by their matched participants and coefficients
    for kind in ("metabolites", "proteins", "complexes"):
        by_species.update({x: v["id"] for x, v in out[kind]["pairs"].items()})

    def rx_keys(side, rename):
        keys = {}
        for r, x in side.index.reactions.items():
            st = [(rename(base_of(s)), float(c)) for s, c in (x.get("stoich") or {}).items()]
            keys[r] = {frozenset(st)} if st and all(s for s, _ in st) else set()
        return keys
    keyed("reactions", rx_keys(a, by_species.get), rx_keys(b, lambda s: s), lambda x: "participants")

    # processes, by the name the pages show; where both models say what their processes are for (roles), by
    # role instead: every process of one role has the other model's processes of that role as its counterparts
    def proc_keys(side):
        return {i: {_clean(side.name("processes", i))} for i in side.ids("processes")}
    pairs, basis = by_id("processes")
    if a.roles() and b.roles() and not (a.same_scheme and b.same_scheme):
        record("processes", pairs, basis)
        role_pairs(out["processes"], a, b)
        return out
    p, amb_a, amb_b = one_to_one({k: v for k, v in proc_keys(a).items() if k not in pairs},
                                 {k: v for k, v in proc_keys(b).items() if k not in set(pairs.values())})
    pairs.update(p)
    basis.update({x: "process" for x in p})
    record("processes", pairs, basis, amb_a, amb_b)
    return out


def role_pairs(m: dict, a: "Side", b: "Side") -> None:
    """Fill a processes match (``m``) by role: each process of ``a`` with a role ``b`` has too gets the processes
    of ``b`` of that role as its counterparts (the first as its pair, all in ``peers``), with the role named in
    its basis. Many to one: transcript initiation and transcript elongation both have transcription."""
    ra, rb = a.roles(), b.roles()
    by_role: dict = {}
    for q, rs in rb.items():
        for r in rs:
            by_role.setdefault(r, []).append(q)
    covered = set()
    for p, rs in ra.items():
        if p in m["pairs"]:
            continue
        shared = [r for r in rs if r in by_role and r not in UNPAIRED_ROLES]
        if not shared:
            continue
        peers = list(dict.fromkeys(q for r in shared for q in by_role[r]))
        covered.update(peers)
        m["pairs"][p] = {"id": peers[0], "name": ", ".join(b.name("processes", q) for q in peers),
                         "basis": "same role: " + ", ".join(ROLES.get(r, r) for r in shared),
                         "peers": peers, "roles": shared, "how": "role"}
    covered.update(v["id"] for v in m["pairs"].values())
    m["only_a"] = [x for x in a.ids("processes") if x not in m["pairs"]]
    m["only_b"] = [{"id": y, "name": b.name("processes", y)} for y in b.ids("processes") if y not in covered]


def summary(matched: dict) -> dict:
    """Per list: how many are in both, in one model only, and ambiguous."""
    return {k: {"both": len(v["pairs"]), "only_a": len(v["only_a"]), "only_b": len(v["only_b"]),
                "ambiguous": len(v["ambiguous_a"])} for k, v in matched.items()}



BASIS["action"] = "overlapping sets of species produced and consumed, in the compared runs"


def process_profile(run, rename) -> dict:
    """What each process of a run did: writer path -> {(molecule, "made" | "used"): amount}, each molecule
    named as the other model names it (``rename``: this model's entity -> the other's, or None: left out)."""
    import numpy as np
    out: dict = {}
    paths = [w.get("path") or w.get("label") for w in run.writers]
    for sp, i in run.species_index.items():
        other = rename(base_of(sp))
        if not other:
            continue
        lo, hi = int(run.offsets[i]), int(run.offsets[i + 1])
        if hi <= lo:
            continue
        w, d = np.asarray(run.writer[lo:hi]), np.asarray(run.delta[lo:hi], dtype=float)
        for k in np.unique(w):
            dk = d[w == k]
            for side, amt in (("made", dk[dk > 0].sum()), ("used", -dk[dk < 0].sum())):
                if amt > 0:
                    prof = out.setdefault(paths[int(k)], {})
                    prof[(other, side)] = prof.get((other, side), 0.0) + float(amt)
    return out


def match_processes_by_action(prof_a: dict, prof_b: dict, threshold: float = 0.3, min_shared: int = 5) -> dict:
    """Processes paired by what they did in a run of each model: the molecules each made and the molecules each
    used (both named in the other model's terms). Two processes are alike by the share of the smaller one's
    (molecule, made | used) that the other has too -- the overlap coefficient, so a model that acts on more
    molecules is not marked down for it. One to one, best first: a pair needs at least ``min_shared`` molecules
    in common and an overlap of at least ``threshold``. Returns a_path -> {"id": b_path, "score", "shared"}."""
    cand = []
    for a, x in prof_a.items():
        for b, y in prof_b.items():
            shared = len(set(x) & set(y))
            if shared >= min_shared:
                sc = shared / min(len(x), len(y))
                if sc >= threshold:
                    cand.append((sc, shared, a, b))
    out, taken = {}, set()
    for sc, shared, a, b in sorted(cand, reverse=True):
        if a in out or b in taken:
            continue
        out[a] = {"id": b, "score": round(sc, 3), "shared": shared}
        taken.add(b)
    return out
