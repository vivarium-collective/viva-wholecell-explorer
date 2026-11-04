"""Name index for the v2ecoli Explorer: plain-language search over model species.

A user types a common name ("glucose", "DnaA", "b3702", "30S ribosome") and gets
ranked candidate *molecules*. Each molecule is one base id (``ATP``) that may
exist as several model species, one per compartment (``ATP[c]``, ``ATP[p]``).

Sources, all read from a ParCa cache directory plus the vEcoli flat files:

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
import html
import importlib.util
import json
import math
import os
import re
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

INDEX_VERSION = 3

REACTION_TYPES = {
    "metabolic": "metabolic reaction",
    "complexation": "complex formation",
    "equilibrium": "binding equilibrium",
    "two_component": "two-component signalling",
}

COMPARTMENTS = {
    "c": "cytosol",
    "p": "periplasm",
    "e": "extracellular",
    "i": "inner membrane",
    "m": "membrane",
    "o": "outer membrane",
    "l": "pilus",
    "j": "cell projection",
    "s": "flagellum",
}

# Unique molecules are tracked as individual records, not bulk counts. They are
# searchable so "ribosome" or "RNA polymerase" reaches the assembled machine.
UNIQUE_MOLECULES = {
    "active_ribosome": ("active ribosome (70S, translating)",
                        ["70S ribosome", "ribosome", "translating ribosome"]),
    "active_RNAP": ("active RNA polymerase (transcribing)",
                    ["RNAP", "RNA polymerase holoenzyme", "transcribing RNA polymerase"]),
    "active_replisome": ("active replisome", ["replisome", "replication fork"]),
    "RNA": ("RNA transcripts (individually tracked)", ["transcript", "nascent RNA"]),
    "DnaA_box": ("DnaA box (chromosomal DnaA binding site)", ["DnaA binding site", "DnaA box"]),
    "oriC": ("origin of replication (oriC)", ["oriC", "replication origin"]),
    "full_chromosome": ("full chromosome", ["chromosome"]),
    "chromosome_domain": ("chromosome domain", []),
    "chromosomal_segment": ("chromosomal segment", []),
    "promoter": ("promoter (chromosomal)", ["promoter"]),
    "gene": ("gene (chromosomal copy)", ["gene copy"]),
}

GREEK = {"α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta", "ε": "epsilon",
         "κ": "kappa", "σ": "sigma", "ω": "omega", "ψ": "psi"}

# How a text was matched, best first. Used for ranking and shown to the user.
HOW_LABEL = {
    "cistron": "gene RNA id",
    "carries": "gene on this unit",
    "id": "model id",
    "gene": "gene name",
    "name": "name",
    "synonym": "synonym",
}
HOW_RANK = {"id": 0, "gene": 1, "name": 2, "synonym": 3, "cistron": 4, "carries": 5}

# words that say what kind of molecule a query means ("dnaA mRNA", "alaT tRNA")
KIND_WORDS = {
    "mrna": {"mRNA", "transcription unit"}, "mrnas": {"mRNA", "transcription unit"},
    "transcript": {"mRNA", "transcription unit"}, "transcripts": {"mRNA", "transcription unit"},
    "rna": {"mRNA", "transcription unit", "RNA", "tRNA", "rRNA"},
    "operon": {"transcription unit"}, "tu": {"transcription unit"},
    "trna": {"tRNA", "charged tRNA"}, "rrna": {"rRNA"},
    "protein": {"protein", "modified protein"}, "complex": {"complex"},
}


# --------------------------------------------------------------------------- #
# text normalisation
# --------------------------------------------------------------------------- #

def clean(text) -> str:
    """Strip EcoCyc HTML markup and entities; spell out Greek letters."""
    s = html.unescape(re.sub(r"<[^>]+>", "", str(text)))
    for g, w in GREEK.items():
        s = s.replace(g, w)
    return s.strip()


def key(text) -> str:
    """Compact match key: lowercase alphanumerics only ("DnaA-ATP" -> "dnaaatp")."""
    return re.sub(r"[^a-z0-9]", "", clean(text).lower())


_STEREO = re.compile(r"^((alpha|beta|[dlrs]|dl)-)+", re.I)


def loose_key(text) -> str:
    """Key with hyphenated stereo prefixes dropped ("beta-D-glucose" -> "glucose").

    Only *hyphenated* prefixes are removed, so "dATP" never collapses to "ATP".
    """
    return key(_STEREO.sub("", clean(text)))


def stem(word: str) -> str:
    """Tiny suffix stemmer so "ribosome" meets "ribosomal"."""
    for _ in range(2):
        for suf in ("al", "es", "s", "e"):
            if word.endswith(suf) and len(word) - len(suf) >= 4:
                word = word[: -len(suf)]
                break
    return word


def words(text) -> list[str]:
    return [stem(w) for w in re.findall(r"[a-z0-9]+", clean(text).lower())]


_PROTEIN_NAME = re.compile(r"[A-Z][a-z]{2}[A-Z0-9]{0,2}")


def short_label(name: str, gene_symbol=None, synonyms=()) -> str:
    """A compact label for equations: "chromosomal replication initiator protein
    DnaA" -> "DnaA". Names of 28 characters or fewer are kept whole."""
    if len(name) <= 28:
        return name
    last = name.split()[-1]
    if _PROTEIN_NAME.fullmatch(last):
        return last
    if gene_symbol:
        return gene_symbol[0].upper() + gene_symbol[1:]
    alts = [clean(x) for x in synonyms]
    alts = [x for x in alts if 2 <= len(x) < len(name) and not re.fullmatch(r"(b|ECK)\d+", x)]
    return min(alts, key=len) if alts else name


ECOCYC_URL = "https://ecocyc.org/ECOLI/NEW-IMAGE?object={}"


def ecocyc_ref(model_id: str, kind: str, added: set, gene_id=None) -> dict:
    """How a model id maps to EcoCyc. Most model ids ARE EcoCyc frame ids; the
    exceptions are said explicitly instead of producing a dead link."""
    if kind == "unique molecule":
        return {"id": None, "url": None,
                "note": "A model construct (individually tracked records), not an EcoCyc object."}
    if model_id in added:
        return {"id": None, "url": None,
                "note": "Added by vEcoli (a *_added flat file); it may not exist in EcoCyc."}
    if model_id.endswith("_RNA"):          # cistron RNA named after its gene
        gid = model_id[: -len("_RNA")]
        return {"id": gid, "url": ECOCYC_URL.format(gid),
                "note": "Model name for this gene's RNA; the link opens the EcoCyc gene."}
    if model_id.startswith("charged-") and model_id.endswith("-tRNA"):
        tid = model_id[len("charged-"):]
        return {"id": tid, "url": ECOCYC_URL.format(tid),
                "note": "The model's aminoacylated form; the link opens the EcoCyc tRNA."}
    return {"id": model_id, "url": ECOCYC_URL.format(model_id), "note": None}


def base_of(species_id: str) -> str:
    return species_id.rsplit("[", 1)[0]


def compartment_of(species_id: str) -> str:
    return species_id.rsplit("[", 1)[1].rstrip("]") if "[" in species_id else ""


# --------------------------------------------------------------------------- #
# the index
# --------------------------------------------------------------------------- #

@dataclass
class NameIndex:
    """Searchable catalogue of model molecules. Build with :func:`build_name_index`."""

    entries: dict[str, dict]
    meta: dict = field(default_factory=dict)
    # reaction id -> {type, stoich {species: coeff}, reversible, catalysts, base}
    reactions: dict[str, dict] = field(default_factory=dict)

    def __post_init__(self):
        # molecule (base id) -> reaction ids it takes part in / catalyses
        self._takes_part = collections.defaultdict(list)
        self._catalyses = collections.defaultdict(list)
        for rid, r in self.reactions.items():
            for b in dict.fromkeys(base_of(sp) for sp in r["stoich"]):
                self._takes_part[b].append(rid)
            for b in dict.fromkeys(base_of(c) for c in r["catalysts"]):
                self._catalyses[b].append(rid)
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

    # -- persistence -------------------------------------------------------- #

    def save(self, path: Path) -> None:
        """Write atomically: a temp file in the same dir, then rename over."""
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        fd, tmp = tempfile.mkstemp(dir=path.parent, suffix=".tmp")
        with os.fdopen(fd, "w") as fh:
            json.dump({"meta": self.meta, "entries": self.entries,
                       "reactions": self.reactions}, fh)
        with open(tmp) as fh:   # verify it parses before replacing anything
            json.load(fh)
        os.replace(tmp, path)

    @classmethod
    def load(cls, path: Path) -> "NameIndex":
        with open(path) as fh:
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
                    not e["in_medium"], e["total_count"] <= 0,
                    -e["n_reactions"], rank[1], len(e["name"]))

        out = []
        for eid, (rank, how, text) in sorted(best.items(), key=order)[:limit]:
            e = self.entries[eid]
            out.append({
                "id": eid,
                "name": e["name"],
                "kind": e["kind"],
                "in_model": e["in_model"],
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
        out = {"species": species, "id": b, "name": e.get("name", b),
               "short": e.get("short", e.get("name", b)),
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
            out.append({"id": b, "name": e.get("short") or e.get("name") or b,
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
                "taken": [{"id": base_of(s), "name": nm(s)} for s in taken],
                "given": [{"id": base_of(s), "name": nm(s)} for s in given]}

    # ---------------------------------------------------------------- compartment checks
    MEMBRANE_COMPARTMENTS = {"i", "m", "o"}
    _tcs = None

    def _two_component_systems(self) -> list[dict]:
        """two_component_systems.tsv rows (HK, RR, LIGAND, line) -- ParCa puts
        every LIGAND in the periplasm in every equilibrium reaction."""
        if self._tcs is None:
            try:
                from v2ecoli.browser.provenance import Sources
                src = Sources()
                self._tcs = [{"hk": (r.get("molecules") or {}).get("HK"), "ligand": (r.get("molecules") or {}).get("LIGAND"),
                              "source": src.ref("two_component_systems", r["_line"])}
                             for r in src.table("two_component_systems")]
            except Exception:      # sources unavailable: no ligand rule, the generic checks still run
                self._tcs = []
        return self._tcs

    def _ligand_rule_ref(self):
        """The ParCa line that puts two-component ligands in the periplasm."""
        try:
            from v2ecoli.browser.provenance import code_ref
            return code_ref("v2ecoli/processes/parca/reconstruction/ecoli/dataclasses/process/equilibrium.py",
                            "Assume 2CS ligands are in periplasm")
        except Exception:
            return None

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
                                "text": f"{nm(s_odd)} is in the {COMPARTMENTS.get(odd, odd)} while the other "
                                        f"{n_main} species are in the {COMPARTMENTS.get(main, main)}, and no membrane "
                                        f"enzyme or transport explains the crossing."})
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

def load_sim_data(path):
    """Load a ParCa ``simData.cPickle`` read-only, through the repo's allowlisted
    loader (``LoadSimData``) rather than a new pickle import. ``condition=None``
    keeps the cache's own condition instead of resetting it to "basal"; no
    other patch (internal shifts, mar regulon) is requested."""
    from v2ecoli.library.sim_data import LoadSimData
    return LoadSimData(sim_data_path=str(path), condition=None).sim_data


def default_flat_dir() -> Path:
    spec = importlib.util.find_spec("reconstruction")
    if spec is None or not spec.submodule_search_locations:
        raise FileNotFoundError("vEcoli 'reconstruction' package not installed; pass flat_dir")
    return Path(list(spec.submodule_search_locations)[0]) / "ecoli" / "flat"


def _read_tsv(path: Path) -> list[dict]:
    rows = [line.rstrip("\n").split("\t") for line in open(path) if not line.startswith("#")]
    header = [h.strip('"') for h in rows[0]]
    return [dict(zip(header, r)) for r in rows[1:]]


def _json_list(s) -> list:
    try:
        v = json.loads(s)
    except (TypeError, ValueError):
        return []
    return v if isinstance(v, list) else []


def _unstring(s) -> str:
    return (s or "").strip().strip('"')


def file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _decode_structured(blob) -> list:
    """Rows of a ``{"__numpy_structured__": ...}`` blob from initial_state.json."""
    return blob.get("data", []) if isinstance(blob, dict) else []


def _unique_counts(unique_state: dict) -> dict[str, int]:
    counts = {}
    for name, blob in unique_state.items():
        arr = blob.get("array", blob) if isinstance(blob, dict) else blob
        if not isinstance(arr, dict):
            continue
        fields = [f[0] for f in arr.get("dtype", [])]
        rows = arr.get("data", [])
        if "_entryState" in fields:
            i = fields.index("_entryState")
            counts[name] = int(sum(1 for r in rows if r[i]))
        else:
            counts[name] = len(rows)
    return counts


def build_name_index(cache_dir, flat_dir=None) -> NameIndex:
    """Build the index from a ParCa cache directory (``simData.cPickle`` +
    ``initial_state.json``) and the vEcoli flat files."""
    cache_dir = Path(cache_dir)
    flat_dir = Path(flat_dir) if flat_dir else default_flat_dir()
    sim_data_path = cache_dir / "simData.cPickle"
    sd = load_sim_data(sim_data_path)
    with open(cache_dir / "initial_state.json") as fh:
        init = json.load(fh)

    bulk_ids = [str(i) for i in sd.internal_state.bulk_molecules.bulk_data["id"]]
    counts0 = {str(r[0]): int(r[1]) for r in _decode_structured(init.get("bulk", {}))}

    names = dict(sd.common_names._common_names)
    # some "names" are curation notes copied from an input file ("Reaction
    # required to produce 1CS TF ..."); they are not names, so fall back to the id
    for k, v in list(names.items()):
        if str(v).lower().startswith(("reaction required", "removed ", "added to ")):
            names[k] = None
    syns = sd.common_names._synonyms

    # ---- kinds -------------------------------------------------------------
    def bases(seq):
        return {base_of(str(x)) for x in seq}

    proc = sd.process
    monomers = bases(proc.translation.monomer_data["id"])
    tus = bases(proc.transcription.rna_data["id"])
    cistrons = bases(proc.transcription.cistron_data["id"])
    # Equilibrium "complexes" are the products of its reactions -- but a reaction
    # with several products is not complex formation (DNAA-INTRINSIC-HYDROLYSIS-
    # RXN makes DnaA-ADP + Pi + H+), so only single-product reactions count;
    # otherwise phosphate and H+ would be labelled complexes.
    eq_S = proc.equilibrium.stoich_matrix()
    eq_S = eq_S.toarray() if hasattr(eq_S, "toarray") else np.asarray(eq_S)
    eq_names = [str(x) for x in proc.equilibrium.molecule_names]
    eq_complexes = {base_of(eq_names[int(np.flatnonzero(col > 0)[0])])
                    for col in eq_S.T if int((col > 0).sum()) == 1}
    complexes = (bases(proc.complexation.ids_complexes)
                 | eq_complexes
                 | bases(proc.two_component_system.complex_to_monomer.keys()))
    flat_metabolites = {_unstring(r["id"]): r for r in _read_tsv(flat_dir / "metabolites.tsv")}
    if (flat_dir / "metabolites_added.tsv").exists():
        for r in _read_tsv(flat_dir / "metabolites_added.tsv"):
            flat_metabolites.setdefault(_unstring(r["id"]), r)
    modified = {_unstring(r["id"]) for r in _read_tsv(flat_dir / "modified_proteins.tsv")}
    rna_rows = {_unstring(r["id"]): r for r in _read_tsv(flat_dir / "rnas.tsv")}

    def kind_of(b):
        if b in monomers:
            return "protein"
        if b in modified:
            return "modified protein"
        if b in complexes or "CPLX" in b:
            return "complex"
        if b in tus or b in cistrons:
            rtype = _unstring(rna_rows.get(b, {}).get("type", ""))
            if b in tus and b not in cistrons:
                return "transcription unit"
            return {"mRNA": "mRNA", "tRNA": "tRNA", "rRNA": "rRNA"}.get(rtype, "RNA")
        if b in flat_metabolites:
            return "metabolite"
        if b.startswith("charged-") and b.endswith("-tRNA"):
            return "charged tRNA"
        return "other"

    # ---- reactions ---------------------------------------------------------
    # Metabolic reaction ids come in forward / "<id> (reverse)" pairs; merge each
    # pair into one reversible reaction. Ids that instantiate a generic EcoCyc
    # reaction for particular substrates stay separate, with the generic id kept
    # as ``base``.
    met = proc.metabolism
    to_base = met.reaction_id_to_base_reaction_id
    reactions: dict[str, dict] = {}
    for rid, stoich in met.reaction_stoich.items():
        is_rev = rid.endswith(" (reverse)")
        fid = rid[: -len(" (reverse)")] if is_rev else rid
        r = reactions.setdefault(fid, {
            "type": "metabolic", "stoich": None, "reversible": False,
            "catalysts": [], "base": to_base.get(fid, to_base.get(rid)),
        })
        if is_rev:
            r["reversible"] = True
            if r["stoich"] is None:
                # Provisional: if no forward id ever appears, the model runs this
                # reaction ONLY in its "(reverse)" direction (e.g. pyruvate kinase,
                # PEP + ADP -> pyruvate + ATP), so keep that stoichiometry as is.
                r["stoich"] = {k: float(v) for k, v in stoich.items()}
                r["_from_reverse"] = True
        else:
            if r.get("_from_reverse"):
                r["reversible"] = True
            r["stoich"] = {k: float(v) for k, v in stoich.items()}
            r.pop("_from_reverse", None)
        for c in met.reaction_catalysts.get(rid, []):
            if c not in r["catalysts"]:
                r["catalysts"].append(c)
    for r in reactions.values():
        if r.pop("_from_reverse", None):
            r["reversible"] = False     # only the reverse direction exists in the model
    # the model's own transport list (ParCa _build_transport_reactions: the same
    # metabolite as a substrate and a product, in different compartments)
    tr = getattr(met, "transport_reactions", None)
    if tr is not None:
        tr = {str(x)[: -len(" (reverse)")] if str(x).endswith(" (reverse)") else str(x) for x in tr}
        for fid, r in reactions.items():
            r["transport"] = fid in tr

    def add_matrix(kind, rxn_ids, mol_names, S, reversible):
        S = np.asarray(S)
        for j, rid in enumerate(rxn_ids):
            col = S[:, j]
            reactions[str(rid)] = {
                "type": kind, "base": None, "reversible": reversible, "catalysts": [],
                "stoich": {str(mol_names[i]): float(col[i]) for i in np.nonzero(col)[0]},
            }

    add_matrix("complexation", proc.complexation.ids_reactions,
               proc.complexation.molecule_names, proc.complexation.stoich_matrix(), False)
    add_matrix("equilibrium", proc.equilibrium.rxn_ids,
               proc.equilibrium.molecule_names, proc.equilibrium.stoich_matrix(), True)
    add_matrix("two_component", proc.two_component_system.rxn_ids,
               proc.two_component_system.molecule_names,
               proc.two_component_system.stoich_matrix(), False)

    n_rxn = collections.Counter()
    n_cat = collections.Counter()
    for r in reactions.values():
        for b in {base_of(sp) for sp in r["stoich"]}:
            n_rxn[b] += 1
        for b in {base_of(c) for c in r["catalysts"]}:
            n_cat[b] += 1

    # The medium of the cache's condition (basal -> "minimal"): which molecules
    # are actually present in it, and at what concentration (mM).
    ext = sd.external_state
    media_id = sd.conditions.get(sd.condition, {}).get("nutrients", "minimal")
    media = ext.saved_media.get(media_id, {})
    medium_conc = {}
    for env_id, conc in media.items():
        species = ext.env_to_exchange_map.get(env_id)
        if species and float(conc) > 0:
            medium_conc[base_of(species)] = float(conc)
    exchangeable = {base_of(v) for v in ext.env_to_exchange_map.values()}
    # the species metabolism trades with the medium (mostly [p]; ammonium is [c])
    exchange_species = collections.defaultdict(list)
    for v in sorted(set(ext.env_to_exchange_map.values())):
        exchange_species[base_of(v)].append(v)

    # ---- gene symbols -> RNA and protein ids -------------------------------
    rna_to_monomers = {k: _json_list(r.get("monomer_ids")) for k, r in rna_rows.items()}
    gene_texts = collections.defaultdict(list)
    gene_symbol = {}
    gene_frame = {}
    for g in _read_tsv(flat_dir / "genes.tsv"):
        aliases = [_unstring(g.get("symbol"))] + _json_list(g.get("synonyms"))
        aliases = [a for a in aliases if a]
        for rna in _json_list(g.get("rna_ids")):
            for target in [rna] + rna_to_monomers.get(rna, []):
                gene_texts[target].extend(aliases)
                if aliases:
                    gene_symbol.setdefault(target, aliases[0])
                gene_frame.setdefault(target, _unstring(g.get("id")))

    # ---- ids vEcoli added on top of EcoCyc ------------------------------------
    added_ids: set = set()
    added_rxns: set = set()
    for fname in ("metabolites_added.tsv", "transcription_units_added.tsv"):
        if (flat_dir / fname).exists():
            added_ids |= {_unstring(r["id"]) for r in _read_tsv(flat_dir / fname)}
    for fname in ("complexation_reactions_added.tsv", "equilibrium_reactions_added.tsv"):
        if (flat_dir / fname).exists():
            for r in _read_tsv(flat_dir / fname):
                try:
                    st = json.loads(r.get("stoichiometry") or "{}")
                except ValueError:
                    st = {}
                added_ids |= {base_of(k) for k, v in st.items() if v > 0}
    if (flat_dir / "metabolic_reactions_added.tsv").exists():
        added_rxns = {_unstring(r["id"]) for r in _read_tsv(flat_dir / "metabolic_reactions_added.tsv")}
    for r in reactions.values():
        if r["type"] == "metabolic":
            base = r.get("base")
            if base in added_rxns:
                r["ecocyc"] = {"id": None, "url": None, "note": "Added by vEcoli; may not exist in EcoCyc."}
            elif base:
                r["ecocyc"] = {"id": base, "url": ECOCYC_URL.format(base), "note": None}
        else:
            r["ecocyc"] = {"id": None, "url": None,
                           "note": "A model reaction id; see the complex it forms."}

    # ---- transcription units: the genes (cistrons) each one carries ---------
    tu_carries: dict = collections.defaultdict(list)
    try:
        tr = sd.process.transcription
        rna = tr.rna_data.fullArray() if hasattr(tr.rna_data, "fullArray") else tr.rna_data
        cis = tr.cistron_data.fullArray() if hasattr(tr.cistron_data, "fullArray") else tr.cistron_data
        M = tr.cistron_tu_mapping_matrix.tocsc()
        for u, tu_id in enumerate(rna["id"]):
            for c in M[:, u].nonzero()[0]:
                cid = str(cis["id"][c])
                tu_carries[base_of(str(tu_id))].append(("cistron", cid))
                for a in gene_texts.get(cid, [])[:1]:
                    tu_carries[base_of(str(tu_id))].append(("carries", a))
    except Exception:            # an old sim_data without the mapping: no extra texts
        tu_carries = {}

    # ---- model species ----------------------------------------------------
    by_base = collections.defaultdict(list)
    for sid in bulk_ids:
        by_base[base_of(sid)].append(sid)

    entries: dict[str, dict] = {}
    for b, sids in by_base.items():
        name = clean(names.get(b) or b)
        texts = [("id", b), ("name", names.get(b) or b)]
        short = clean(short_label(name, gene_symbol.get(b), syns.get(b, [])))   # synonyms carry EcoCyc markup
        texts += [("synonym", s) for s in syns.get(b, []) if s and s != b]
        texts += [("gene", a) for a in dict.fromkeys(gene_texts.get(b, []))]
        texts += [t for t in dict.fromkeys(tu_carries.get(b, ())) if t[1] != b]
        comps = [{
            "tag": compartment_of(s),
            "label": COMPARTMENTS.get(compartment_of(s), compartment_of(s)),
            "species": s,
            "count": counts0.get(s, 0),
        } for s in sids]
        kind = kind_of(b)
        gid = gene_frame.get(b)
        entries[b] = {
            "name": name,
            "short": short,
            "kind": kind,
            "ecocyc": ecocyc_ref(b, kind, added_ids),
            "gene": ({"id": gid, "symbol": gene_symbol.get(b), "url": ECOCYC_URL.format(gid)}
                     if gid else None),
            "in_model": True,
            "in_medium": b in medium_conc,
            # an unlimited medium component is stored as inf; JSON has no infinity,
            # so it is said explicitly (an inf here blanked the molecule's page)
            "medium_mM": (medium_conc.get(b) if b in medium_conc and math.isfinite(medium_conc[b]) else None),
            "medium_unlimited": bool(b in medium_conc and not math.isfinite(medium_conc[b])),
            "exchangeable": b in exchangeable,
            "exchange_species": exchange_species.get(b, []),
            "n_reactions": int(n_rxn[b]),
            "n_catalyzed": int(n_cat[b]),
            "total_count": int(sum(c["count"] for c in comps)),
            "compartments": comps,
            "texts": texts,
        }

    # ---- unique molecules -------------------------------------------------
    ucounts = _unique_counts(init.get("unique", {}))
    for utype, n in ucounts.items():
        label, extra = UNIQUE_MOLECULES.get(utype, (utype.replace("_", " "), []))
        entries[f"unique:{utype}"] = {
            "name": label,
            "kind": "unique molecule",
            "ecocyc": ecocyc_ref(utype, "unique molecule", set()),
            "gene": None,
            "in_model": True,
            "in_medium": False,
            "medium_mM": None,
            "exchangeable": False,
            "n_reactions": 0,
            "n_catalyzed": 0,
            "total_count": int(n),
            "compartments": [],
            "texts": [("id", utype), ("name", label)] + [("synonym", s) for s in extra],
        }

    # ---- known to EcoCyc, absent from the model ---------------------------
    def add_absent(eid, name, synonyms, kind):
        if eid in entries or not eid:
            return
        entries[eid] = {
            "name": clean(name or eid),
            "kind": kind,
            "ecocyc": ecocyc_ref(eid, kind, set()),
            "gene": None,
            "in_model": False,
            "in_medium": False,
            "medium_mM": None,
            "exchangeable": False,
            "n_reactions": 0,
            "n_catalyzed": 0,
            "total_count": 0,
            "compartments": [],
            "texts": [("id", eid), ("name", name or eid)]
                     + [("synonym", s) for s in synonyms if s],
        }

    for mid, r in flat_metabolites.items():
        add_absent(mid, _unstring(r.get("common_name")), _json_list(r.get("synonyms")), "metabolite")
    for r in _read_tsv(flat_dir / "proteins.tsv"):
        add_absent(_unstring(r["id"]), _unstring(r.get("common_name")),
                   _json_list(r.get("synonyms")), "protein")

    meta = {
        "index_version": INDEX_VERSION,
        "cache_dir": str(cache_dir.resolve()),
        "sim_data_sha256": file_sha256(sim_data_path),
        "flat_dir": str(flat_dir),
        "n_species": len(bulk_ids),
        "n_entries": len(entries),
        "condition": sd.condition,
        "media_id": media_id,
        "compartments": COMPARTMENTS,
    }
    meta["n_reactions"] = len(reactions)
    return NameIndex(entries=entries, meta=meta, reactions=reactions)


def load_or_build(cache_dir, index_dir=None, flat_dir=None) -> NameIndex:
    """Reuse a saved index whose sim_data hash matches the cache; else rebuild.

    Keyed on the file hash of ``simData.cPickle`` itself, not the cache's
    ``inputs_hash`` (which does not see edits to the pickle), and on the hash
    of this module's source.
    """
    cache_dir = Path(cache_dir)
    digest = file_sha256(cache_dir / "simData.cPickle")
    # Also key on this module's own source, so a change to how the index is
    # built can never be served from an index saved by the old code.
    code = file_sha256(Path(__file__))
    index_dir = Path(index_dir) if index_dir else Path("out") / "browser"
    path = index_dir / f"name_index_{digest[:16]}_{code[:8]}_v{INDEX_VERSION}.json"
    if path.exists():
        idx = NameIndex.load(path)
        if idx.meta.get("sim_data_sha256") == digest and idx.meta.get("code_sha256") == code:
            return idx
    idx = build_name_index(cache_dir, flat_dir=flat_dir)
    idx.meta["code_sha256"] = code
    idx.save(path)
    return idx
