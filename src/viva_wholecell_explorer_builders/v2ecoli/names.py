"""Names, kinds and text helpers for v2ecoli molecules (standard library only).

Shared by the name-index builder and the viewer's search (viva_wholecell_explorer.name_index).
"""
from __future__ import annotations

import html
import re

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


def not_in_ecocyc(version) -> str:
    return (f"Not in EcoCyc {version or ''}".rstrip() + ": the model's data uses an id EcoCyc has since retired.")


def ecocyc_ref(model_id: str, kind: str, added: set, gene_id=None, constructs=frozenset(),
               unphosphorylated=None, missing=frozenset(), release=None) -> dict:
    """How a model id maps to EcoCyc. Most model ids ARE EcoCyc frame ids; the
    exceptions are said explicitly instead of producing a dead link.

    ``constructs``: the model's own bookkeeping pools (sim_data's polymerized subunits, the
    full chromosome), which EcoCyc has no object for. ``unphosphorylated``: phosphorylated
    two-component forms the model makes -> the form its two-component table starts from.
    ``missing``: ids not in EcoCyc ``release`` (ecocyc_release.py's list): kept, but not linked."""
    def link(i):
        return None if i in missing else ECOCYC_URL.format(i)
    if kind == "unique molecule":
        return {"id": None, "url": None,
                "note": "A model construct (individually tracked records), not an EcoCyc object."}
    if model_id in constructs:
        return {"id": None, "url": None,
                "note": "A model construct (a pool the model keeps for its own accounting), not an EcoCyc object."}
    base = (unphosphorylated or {}).get(model_id)
    if base:
        own = link(model_id)
        return {"id": model_id, "url": own,
                "note": ("The model's phosphorylated form, from its two-component systems; "
                         + (f"EcoCyc may file it only under the unphosphorylated {base}." if own else
                            f"EcoCyc {release or ''} has it only as the unphosphorylated {base}.".replace("  ", " "))),
                "also": {"id": base, "url": link(base)}}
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
    if model_id in missing:
        return {"id": model_id, "url": None, "note": not_in_ecocyc(release)}
    return {"id": model_id, "url": ECOCYC_URL.format(model_id), "note": None}


def base_of(species_id: str) -> str:
    return species_id.rsplit("[", 1)[0]


def compartment_of(species_id: str) -> str:
    return species_id.rsplit("[", 1)[1].rstrip("]") if "[" in species_id else ""


# --------------------------------------------------------------------------- #
# the index
# --------------------------------------------------------------------------- #
