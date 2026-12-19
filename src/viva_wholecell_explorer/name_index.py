"""Name index for the Whole-Cell Explorer: plain-language search over model species.

A user types a common name ("glucose", "DnaA", "b3702", "30S ribosome") and gets
ranked candidate *molecules*. Each molecule is one base id (``ATP``) that may
exist as several model species, one per compartment (``ATP[c]``, ``ATP[p]``).

Built by the model's own code (``viva_wholecell_explorer_builders.v2ecoli.name_index``, run in the model's
checkout by ``viva_wholecell_explorer.builders``); this module searches it. Sources:

* ``simData.cPickle`` -- the bulk id list (what exists in the model), common
  names and synonyms (``sim_data.common_names``), molecule kinds (translation /
  transcription / complexation / equilibrium / two-component), reaction
  participation (``metabolism.reaction_stoich`` and ``reaction_catalysts``) and
  the medium exchange map (``external_state.env_to_exchange_map``).
* ``initial_state.json`` -- initial counts per species, and the unique-molecule
  types (active ribosomes, RNAP, DnaA boxes ...), which are not bulk species.
* flat ``genes.tsv`` / ``rnas.tsv`` -- gene symbols, b-numbers and ECK numbers,
  joined gene -> RNA -> monomer so a gene name finds its RNA and protein.
* flat ``metabolites.tsv`` / ``proteins.tsv`` -- names that exist in EcoCyc but
  not in the model, reported as "not in model" rather than dropped.

The ranking is deliberately explainable: every hit carries the text it matched
and how (gene symbol, synonym, word match ...).
"""
from __future__ import annotations

import bisect
import collections
import difflib
import hashlib
import json
import numpy as np
import os
import re
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

from viva_wholecell_explorer import builders
from viva_wholecell_explorer_builders.v2ecoli.names import (  # noqa: F401 -- shared with the builder; used here and by importers
    INDEX_VERSION, REACTION_TYPES, COMPARTMENTS, UNIQUE_MOLECULES, GREEK, HOW_LABEL, HOW_RANK, KIND_WORDS, clean, key, _STEREO, loose_key, stem, words, _PROTEIN_NAME, short_label, ECOCYC_URL, ecocyc_ref, base_of, compartment_of)


# the kind of an entry for a name only the model's reactions use (NameIndex._add_reaction_only)
REACTION_ONLY_KIND = "in reactions only"


@dataclass
class NameIndex:
    """Searchable catalogue of model molecules, over the name-index view (:func:`load_or_build`)."""

    entries: dict[str, dict]
    meta: dict = field(default_factory=dict)
    # reaction id -> {type, stoich {species: coeff}, reversible, catalysts, base}
    reactions: dict[str, dict] = field(default_factory=dict)

    def __post_init__(self):
        for e in self.entries.values():                # a gene's symbol may carry its database's markup (<i>leuZ</i>)
            g = e.get("gene") or {}
            if g.get("symbol"):
                g["symbol"] = clean(g["symbol"])
        # molecule (base id) -> reaction ids it takes part in / catalyses
        self._takes_part = collections.defaultdict(list)
        self._catalyses = collections.defaultdict(list)
        for rid, r in self.reactions.items():
            for b in dict.fromkeys(base_of(sp) for sp in r["stoich"]):
                self._takes_part[b].append(rid)
            for b in dict.fromkeys(base_of(c) for c in r["catalysts"]):
                self._catalyses[b].append(rid)
        self._add_reaction_only()
        self._exact = collections.defaultdict(list)   # key -> [(entry_id, how, text)]
        self._loose = collections.defaultdict(list)
        self._texts = []                               # (entry_id, how, text, words)
        self._vocab = collections.defaultdict(set)     # word -> {text idx}
        for eid, e in self.entries.items():
            for how, text in e["texts"]:
                k = key(text)
                if not k:
                    continue
                self._exact[k].append((eid, how, text))
                lk = loose_key(text)
                if lk and lk != k:
                    self._loose[lk].append((eid, how, text))
                ti = len(self._texts)
                self._texts.append((eid, how, text))
                for w in set(words(text)):
                    self._vocab[w].add(ti)
        self._vocab_sorted = sorted(self._vocab)

    def _add_reaction_only(self) -> None:
        """An entry for each name the model's reactions use that the model does not list as a molecule.

        A reaction may name a generic class ("Acceptor"), a carrier-bound or a modified form that the model
        keeps no count of: it takes part in the reactions but has no amount of its own. Its entry says only
        what the model gives: its id, the compartments and reactions it appears in, and ``total_count``
        None (no count, which is not a count of 0). ``reaction_only`` marks it; ``in_model`` stays False,
        so nothing that reads the model's molecules counts it among them."""
        self.entries = dict(self.entries)                # the loaded view stays as the model built it
        species: dict[str, set] = {}
        for r in self.reactions.values():
            for sp in list(r["stoich"]) + list(r["catalysts"]):
                b = base_of(sp)
                if b not in self.entries:
                    species.setdefault(b, set()).add(sp)
        for b, sps in species.items():
            self.entries[b] = {
                "name": b, "short": b, "kind": REACTION_ONLY_KIND, "reaction_only": True,
                "in_model": False, "in_medium": False, "medium_mM": None, "medium_unlimited": False,
                "exchangeable": False, "exchange_species": [], "total_count": None,
                "n_reactions": len(self._takes_part.get(b, ())), "n_catalyzed": len(self._catalyses.get(b, ())),
                "compartments": [{"tag": compartment_of(sp), "label": COMPARTMENTS.get(compartment_of(sp), compartment_of(sp)),
                                  "species": sp, "count": None} for sp in sorted(sps)],
                "texts": [["id", b]],
            }

    # -- persistence -------------------------------------------------------- #

    def save(self, path: Path) -> None:
        """Write atomically: a temp file in the same dir, then rename over."""
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        fd, tmp = tempfile.mkstemp(dir=path.parent, suffix=".tmp")
        with os.fdopen(fd, "w") as fh:
            json.dump({"meta": self.meta, "reactions": self.reactions,     # the model's own entries only
                       "entries": {k: e for k, e in self.entries.items() if not e.get("reaction_only")}}, fh)
        with open(tmp, encoding="utf-8") as fh:   # verify it parses before replacing anything
            json.load(fh)
        os.replace(tmp, path)

    @classmethod
    def load(cls, path: Path) -> "NameIndex":
        with open(path, encoding="utf-8") as fh:
            d = json.load(fh)
        return cls(entries=d["entries"], meta=d["meta"], reactions=d.get("reactions", {}))

    # -- search ------------------------------------------------------------- #

    def _word_hits(self, q: str) -> dict[int, None]:
        """Text indices whose words prefix-match every query word."""
        qws = words(q)
        if not qws:
            return {}
        result = None
        for qw in qws:
            lo = bisect.bisect_left(self._vocab_sorted, qw)
            hits = set()
            for w in self._vocab_sorted[lo:]:
                if not w.startswith(qw):
                    break
                hits |= self._vocab[w]
            result = hits if result is None else result & hits
            if not result:
                return {}
        return dict.fromkeys(result)

    def search(self, q: str, limit: int = 12) -> list[dict]:
        """``_search``, plus kind words: 'dnaA mRNA' searches 'dnaA' and keeps
        mRNAs / transcription units; 'alaT tRNA' keeps tRNAs. If nothing of
        that kind matches, the plain results are returned."""
        ws = (q or "").split()
        kinds, rest = set(), []
        for w in ws:
            k = KIND_WORDS.get(w.lower())
            if k and len(ws) > 1:
                kinds |= k
            else:
                rest.append(w)
        if kinds and rest:
            hits = [r for r in self._search(" ".join(rest), limit=200) if r["kind"] in kinds]
            if hits:
                return hits[:limit]
        return self._search(q, limit)

    def _search(self, q: str, limit: int = 12) -> list[dict]:
        """Ranked candidates for a free-text query.

        Tiers (lower is better): exact match on an id/gene/name/synonym (0),
        same after dropping stereo prefixes (1), all query words found in one
        name (2), close spelling (3). Within a tier, molecules the model
        actually uses come first: exchanged with the medium, then present at
        t=0, then by number of reactions.
        """
        q = (q or "").strip()
        if not q:
            return []
        best: dict[str, tuple] = {}

        def offer(eid, tier, how, text):
            rank = (tier, HOW_RANK.get(how, 4))
            if eid not in best or rank < best[eid][0]:
                best[eid] = (rank, how, text)

        k = key(q)
        for eid, how, text in self._exact.get(k, ()):
            offer(eid, 0, how, text)
        for eid, how, text in self._loose.get(loose_key(q), ()):
            offer(eid, 1, how, text)
        for ti in self._word_hits(q):
            eid, how, text = self._texts[ti]
            # A name that *starts* with the query reads as a closer match.
            tier = 2 if key(text).startswith(k) else 2.5
            offer(eid, tier, how, text)
        if not best and len(k) >= 4:
            for m in difflib.get_close_matches(k, self._exact.keys(), n=5, cutoff=0.8):
                for eid, how, text in self._exact[m]:
                    offer(eid, 3, how, text)

        def order(item):
            eid, (rank, how, text) = item
            e = self.entries[eid]
            strong = rank[0] < 2          # exact, or exact once stereo prefixes drop
            # For word matches, prefer names the query covers more of
            # ("DnaA-ATP" over "DnaA initiator-associating protein DiaA").
            coverage = len(k) / max(len(key(text)), 1)
            return (not e["in_model"], not strong, rank[0] >= 3,
                    0 if strong else -round(coverage, 1),
                    not e["in_medium"], (e["total_count"] or 0) <= 0,     # None: the model build keeps no starting state
                    -e["n_reactions"], rank[1], len(e["name"]))

        out = []
        for eid, (rank, how, text) in sorted(best.items(), key=order)[:limit]:
            e = self.entries[eid]
            out.append({
                "id": eid,
                "name": e["name"],
                "kind": e["kind"],
                "in_model": e["in_model"],
                "reaction_only": e.get("reaction_only", False),
                "in_medium": e["in_medium"],
                "medium_mM": e["medium_mM"],
                "medium_unlimited": e.get("medium_unlimited", False),
                "n_reactions": e["n_reactions"],
                "total_count": e["total_count"],
                "compartments": e["compartments"],
                "matched": {"how": HOW_LABEL.get(how, how), "text": clean(text),
                            "exact": rank[0] < 2},
            })
        return out

    def entity(self, eid: str) -> dict | None:
        e = self.entries.get(eid)
        if e is None:
            return None
        d = {k: v for k, v in e.items() if k != "texts"}
        d["id"] = eid
        d["synonyms"] = sorted({clean(t) for how, t in e["texts"] if how == "synonym"})
        d["gene_names"] = sorted({clean(t) for how, t in e["texts"] if how == "gene"})
        return d

    def _participant(self, species: str, coeff=None) -> dict:
        b = base_of(species)
        e = self.entries.get(b, {})
        tag = compartment_of(species)
        # has_page: the model lists it as a molecule, so the Explorer has a page for it. A reaction may name
        # something the model does not (a generic "Acceptor", a carrier-bound or modified form): the page
        # shows it as written, without a link
        out = {"species": species, "id": b, "name": e.get("name", b),
               "short": e.get("short", e.get("name", b)), "has_page": b in self.entries,
               "compartment": tag, "compartment_label": COMPARTMENTS.get(tag, tag)}
        if coeff is not None:
            out["coeff"] = abs(coeff)
        return out

    def reaction(self, rid: str, role: str | None = None) -> dict | None:
        """One reaction as an equation with linked participants."""
        r = self.reactions.get(rid)
        if r is None:
            return None
        st = r["stoich"]
        return {
            "id": rid,
            "type": r["type"],
            "type_label": REACTION_TYPES.get(r["type"], r["type"]),
            "base": r.get("base") if r.get("base") not in (None, rid) else None,
            "reversible": r["reversible"],
            "role": role,
            "left": [self._participant(sp, c) for sp, c in st.items() if c < 0],
            "right": [self._participant(sp, c) for sp, c in st.items() if c > 0],
            "catalysts": [self._participant(c) for c in r["catalysts"]],
            "ecocyc": r.get("ecocyc"),
            "moves": self.moves(rid),
            "transport": r.get("transport"),
            "crosses": self.crossing(rid),
            "checks": self.compartment_checks(rid),
        }

    def moves(self, rid: str) -> list[dict]:
        """Molecules this reaction carries across a membrane: the same
        molecule used up in one compartment and made in another, as written
        (reactant side -> product side). Empty for a reaction that stays in one
        compartment."""
        r = self.reactions.get(rid)
        if r is None or r.get("transport") is False:     # not on the model's transport list
            return []
        by: dict = {}
        for sp, c in r["stoich"].items():
            by.setdefault(base_of(sp), []).append((compartment_of(sp), c))
        out = []
        for b, parts in by.items():
            src = [t for t, c in parts if c < 0]
            dst = [t for t, c in parts if c > 0]
            if not src or not dst or set(src) == set(dst):
                continue
            e = self.entries.get(b) or {}
            out.append({"id": b, "name": e.get("short") or e.get("name") or b, "has_page": b in self.entries,
                        "from": src[0], "to": dst[0],
                        "from_label": COMPARTMENTS.get(src[0], src[0]), "to_label": COMPARTMENTS.get(dst[0], dst[0]),
                        "membrane": "-".join(sorted({src[0], dst[0]}))})
        return out

    # small molecules that ride along (energy, protons, water) and the PTS's
    # phospho-carrier proteins: never what a crossing is "about"
    CROSSING_SKIP = {"ATP", "ADP", "AMP", "Pi", "PPI", "PROTON", "WATER", "NAD", "NADH", "NADP", "NADPH",
                     "CO-A", "CARBON-DIOXIDE", "OXYGEN-MOLECULE", "AMMONIUM", "GTP", "GDP",
                     "Hpr-Histidine", "Hpr-pi-phospho-L-histidines", "PTS-I-Histidines", "PTS-I-pi-phospho-L-histidines"}
    SOLUBLE = {"c", "p", "e"}

    def crossing(self, rid: str) -> dict | None:
        """The Explorer's own classification, beyond the model's transport list:
        a metabolic reaction that takes a small molecule from one soluble
        compartment and releases a different one in another -- the molecule is
        converted as it crosses (PTS phosphorylation, an ABC transporter that
        releases another form of the sugar). Membrane species (``[i]``, e.g.
        quinones) are left out, so enzymes working at a membrane are not counted.
        None when the reaction is on the model's list or does not cross."""
        r = self.reactions.get(rid)
        if r is None or r["type"] != "metabolic" or r.get("transport"):
            return None
        sp = [(s, c) for s, c in r["stoich"].items() if compartment_of(s) != "i"]
        rc = {compartment_of(s) for s, c in sp if c < 0}
        pc = {compartment_of(s) for s, c in sp if c > 0}
        src_only, dst_only = rc - pc, pc - rc
        if not src_only and not dst_only:
            return None
        frm, to = (src_only or rc - dst_only), (dst_only or pc - src_only)
        if not frm or not to or frm == to or not frm <= self.SOLUBLE or not to <= self.SOLUBLE:
            return None
        small = lambda s: ((self.entries.get(base_of(s)) or {}).get("kind") == "metabolite"
                           and base_of(s) not in self.CROSSING_SKIP)
        taken = [s for s, c in sp if c < 0 and compartment_of(s) in frm and small(s)]
        given = [s for s, c in sp if c > 0 and compartment_of(s) in to and small(s)
                 and base_of(s) not in {base_of(x) for x in taken}]
        if not taken or not given:
            return None
        f, t = sorted(frm)[0], sorted(to)[0]
        nm = lambda s: (self.entries.get(base_of(s)) or {}).get("short") or base_of(s)
        return {"from": f, "to": t, "from_label": COMPARTMENTS.get(f, f), "to_label": COMPARTMENTS.get(t, t),
                "membrane": "-".join(sorted({f, t})),
                "taken": [{"id": base_of(s), "name": nm(s), "has_page": base_of(s) in self.entries} for s in taken],
                "given": [{"id": base_of(s), "name": nm(s), "has_page": base_of(s) in self.entries} for s in given]}

    # ---------------------------------------------------------------- compartment checks
    MEMBRANE_COMPARTMENTS = {"i", "m", "o"}
    _tcs = None

    def _two_component_systems(self) -> list[dict]:
        """two_component_systems.tsv rows (HK, RR, LIGAND, line) -- ParCa puts
        every LIGAND in the periplasm in every equilibrium reaction."""
        if self._tcs is None:              # read with the model (none: no ligand rule, the generic checks run)
            self._tcs = self.meta.get("two_component_systems") or []
        return self._tcs

    def _ligand_rule_ref(self):
        """The ParCa line that puts two-component ligands in the periplasm."""
        return self.meta.get("ligand_rule_ref")

    def compartment_checks(self, rid: str) -> list[dict]:
        """Compartment assignments in a reaction that look wrong, each with why.

        * ligand rule -- ParCa's equilibrium builder puts every two-component
          ligand in the periplasm, in every equilibrium reaction; outside that
          ligand's own sensing reaction this moves the molecule by accident;
        * stray species -- one soluble species alone in a compartment, the rest
          elsewhere, with no membrane enzyme and not a transport reaction;
        * sensor compartment -- a sensing reaction whose sensor is not a
          membrane protein."""
        r = self.reactions.get(rid)
        if r is None:
            return []
        st = r["stoich"]
        out = []
        nm = lambda s: (self.entries.get(base_of(s)) or {}).get("short") or base_of(s)
        tcs = self._two_component_systems() if r["type"] == "equilibrium" else []
        bases = {base_of(s) for s in st}
        for t in tcs:
            lig = t["ligand"]
            hit = [s for s in st if base_of(s) == lig and compartment_of(s) == "p"]
            if not hit:
                continue
            if t["hk"] in bases:
                hk = next(s for s in st if base_of(s) == t["hk"])
                if compartment_of(hk) not in self.MEMBRANE_COMPARTMENTS:
                    out.append({"level": "note", "rule": "sensor", "species": hk,
                                "text": f"{nm(hk)} senses {nm(hit[0])} in the periplasm but is placed in the "
                                        f"{COMPARTMENTS.get(compartment_of(hk), compartment_of(hk))}, not a membrane.",
                                "source": t["source"]})
                continue
            out.append({"level": "warn", "rule": "ligand", "species": hit[0],
                        "text": f"{nm(hit[0])} is placed in the periplasm although this reaction is not its sensing "
                                f"reaction: {nm(hit[0])} is a two-component ligand ({t['hk']}), and ParCa puts every "
                                f"two-component ligand in the periplasm in every equilibrium reaction.",
                        "source": t["source"], "rule_source": self._ligand_rule_ref()})
        if not any(c["rule"] == "ligand" for c in out) and not r.get("transport") and not self.crossing(rid) \
                and not any(c["rule"] == "sensor" for c in out):
            sol = [s for s in st if compartment_of(s) in self.SOLUBLE]
            comps = collections.Counter(compartment_of(s) for s in sol)
            membrane_enzyme = any(compartment_of(c) in self.MEMBRANE_COMPARTMENTS for c in r["catalysts"])
            if len(comps) == 2 and not membrane_enzyme and r["type"] != "complexation":
                (main, n_main), (odd, n_odd) = comps.most_common()
                if n_odd == 1 and n_main >= 2:
                    s_odd = next(s for s in sol if compartment_of(s) == odd)
                    out.append({"level": "warn", "rule": "stray", "species": s_odd,
                                "text": f"Compartment mismatch: {nm(s_odd)} is in the {COMPARTMENTS.get(odd, odd)}, the other "
                                        f"{n_main} soluble species in the {COMPARTMENTS.get(main, main)}; no membrane "
                                        f"catalyst or transport annotated."})
        return out

    def reaction_text(self, rid: str) -> str:
        r = self.reaction(rid)
        side = lambda ps: " + ".join((f"{p['coeff']:g} " if p.get("coeff", 1) != 1 else "") + p["short"]
                                     + (f"[{p['compartment']}]" if p.get("compartment") else "") for p in ps)
        arrow = " ⇌ " if r["reversible"] else " → "
        return side(r["left"]) + arrow + side(r["right"])

    def instances_of(self, base: str) -> list[str]:
        return sorted(rid for rid, r in self.reactions.items() if r.get("base") == base)

    def search_reactions(self, q: str, limit: int = 6) -> list[tuple[int, str, str]]:
        """Reactions matching a query: (tier, reaction id, what matched).

        Tiers: 0 the id (or the reaction it is an instance of) is the query;
        1 the id contains it; 2 every word is in an enzyme's name; 3 every word
        (two or more) names a participant. A single molecule name alone is left
        to the molecule results, so 'pyruvate' does not list 89 reactions.
        """
        ql = q.strip().lower()
        words = [w for w in re.split(r"\s+", ql) if w]
        if len(ql) < 3 or not words:
            return []
        if getattr(self, "_rx_hay", None) is None:
            hay = {}
            for rid, r in self.reactions.items():
                cat = " | ".join(self.entries.get(base_of(c), {}).get("name", "") + " " +
                                 self.entries.get(base_of(c), {}).get("short", "") for c in r["catalysts"])
                parts = " | ".join(self.entries.get(base_of(sp), {}).get("short", base_of(sp)) + " " +
                                   self.entries.get(base_of(sp), {}).get("name", "") for sp in r["stoich"])
                hay[rid] = (rid.lower(), str(r.get("base") or "").lower(), cat.lower(), parts.lower())
            self._rx_hay = hay
        hits = []
        for rid, (i, b, cat, parts) in self._rx_hay.items():
            if ql in (i, b):
                hits.append((0, rid, rid))
            elif ql.replace(" ", "") in i:
                hits.append((1, rid, rid))
            elif cat and all(w in cat for w in words):
                hits.append((2, rid, "enzyme"))
            elif len(words) > 1 and all(w in parts for w in words):
                hits.append((3, rid, "participants"))
        hits.sort(key=lambda h: (h[0], "__" in h[1], len(h[1]), h[1]))
        return hits[:limit]

    def reactions_of(self, eid: str) -> list[dict]:
        """Every reaction a molecule takes part in or catalyses, as equations.

        ``role`` is from the molecule's point of view, reading the reaction in
        its forward direction: consumed, produced, reversible (either, depending on
        the direction it runs), transported (consumed in one compartment and
        produced in another), or catalyst.
        """
        out = []
        roles = {}
        for rid in self._takes_part.get(eid, ()):
            st = self.reactions[rid]["stoich"]
            signs = {np.sign(c) for sp, c in st.items() if base_of(sp) == eid}
            if signs == {-1, 1}:
                roles[rid] = "transported"
            elif self.reactions[rid]["reversible"]:
                roles[rid] = "reversible"     # consumed or produced, depending on direction
            else:
                roles[rid] = "consumed" if signs == {-1} else "produced"
        for rid in self._catalyses.get(eid, ()):
            roles.setdefault(rid, "catalyst")
        for rid, role in roles.items():
            out.append(self.reaction(rid, role))
        type_order = list(REACTION_TYPES)
        role_order = ["consumed", "produced", "reversible", "transported", "catalyst"]
        out.sort(key=lambda x: (type_order.index(x["type"]), role_order.index(x["role"]), x["id"]))
        return out


# --------------------------------------------------------------------------- #
# building
# --------------------------------------------------------------------------- #


def file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_or_build(cache_dir, index_dir=None, flat_dir=None, repo=None, skip_verify=None, settings=None) -> NameIndex:
    """The name index of ``cache_dir`` as ``repo``'s code builds it (default: the model's checkout),
    built once per model build and code (blocks while it builds; raises ``builders.BuildFailed``)."""
    if skip_verify is None:
        skip_verify = os.environ.get("V2ECOLI_SKIP_CACHE_VERIFY") == "1"
    view = builders.build_now("name_index", cache_dir, repo, index_dir, skip_verify,
                              opts={"flat_dir": str(flat_dir)} if flat_dir else None, settings=settings)
    return NameIndex(entries=view["entries"], meta=view["meta"], reactions=view.get("reactions", {}))
