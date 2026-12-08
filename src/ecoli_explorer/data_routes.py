"""Where each data file goes: from the file ParCa reads to the parts of the model and the cell's
processes that use it -- "Follow this file" on the Explorer's "How the model works" page.

Read from the code, not written by hand:

- which files are loaded, and as what: the loader itself (``KnowledgeBaseEcoli``) is run with the
  options ParCa's step 1 passes it, on a bundle that records every file it opens; its own
  ``removed_data`` / ``added_data`` / ``modified_data`` say which files are merged into another;
- which code reads each loaded table: every ``raw_data.<table>`` in the reconstruction code, and the
  class or function it is in;
- where that code's result goes: the ``self.<attr> = Class(raw_data, ...)`` lines that build
  ``sim_data``, step 1's scatter (``out = {port: sim_data.<attr>}``), the steps' declared ports and
  the cell's configuration code (``model_flow.part_users``).

A file this cannot place says so ("not read by any code"), with the reason when the code gives one
(an option step 1 switches off); nothing is filled in.
"""
from __future__ import annotations

from ecoli_explorer.checkout import lazy

import ast
from pathlib import Path

PARCA = lazy("v2ecoli", "processes", "parca")
RECON = PARCA / "reconstruction" / "ecoli"
KB_PY = RECON / "knowledge_base_raw.py"
SIM_DATA_ROOT = "SimulationDataEcoli"
STEP1_PY = lazy("v2ecoli", "processes", "parca", "steps", "step_01_initialize.py")
REPO = lazy()                 # the model's checkout (checkout.py)
# tables the loader puts somewhere other than <folder>.<file stem>: the genome sequence and the
# RNA-seq TPM tiers (``self.genome_sequence = self._load_sequence(...)``,
# ``self.rnaseq_tpm_tables[key] = ...`` in knowledge_base_raw.py; the tests check both lines exist)
SPECIAL_ATTR = {"sequence": "genome_sequence"}
TPM_ATTR = "rnaseq_tpm_tables"
# step 1's options passed as a variable rather than a literal (filled in by step1_options)
VARIABLE_OPTS: set = set()


def _rel(p: Path) -> str:
    try:
        return str(p.relative_to(REPO))
    except ValueError:
        return str(p)


# --- what each link means ------------------------------------------------------------------------
# A line per reading function whose docstring is missing or only says "build X from raw data",
# written from that function's code (what it reads and the fields it sets). Shown on the page as the
# Explorer's summary, beside the function's own docstring when it has one; the tests check every key
# is a function that reads a data file.
READER_DESC = {
    "Adjustments._add_adjustments": "Collects the literature corrections applied before fitting: per-gene multipliers for translation efficiency, RNA expression and RNA and protein degradation rates, and the groups of proteins whose translation efficiencies are averaged.",
    "CommonNames._build_common_names": "Gives genes, RNAs, proteins, complexes and metabolites their readable names (gene symbols, complex names), for display only.",
    "CommonNames._build_synonyms": "Collects the other names of genes, RNAs, proteins and metabolites, for lookups only.",
    "Constants._build_constants": "Loads the model-wide constants (parameters.tsv) and derives the C period: genome length ÷ replisome elongation rate ÷ 2 forks.",
    "GetterFunctions._build_compartments": "Records which compartments (cytosol, membranes, periplasm and so on) each RNA, protein and metabolite can be in.",
    "GrowthRateParameters.__init__": "Fits values that change with growth against doubling time: ribosome and RNA polymerase elongation rates, the active fractions of ribosomes and RNA polymerase, and the ppGpp concentration.",
    "Mass._build_constants": "Loads the cell's mass parameters (water fraction, cell-cycle averages) and what makes up each small-molecule mass fraction: glycogen, murein, LPS, lipid, ions and the soluble pool.",
    "Mass._build_submasses": "Fits how dry mass, and its split into protein, RNA, DNA, lipid and the rest, change with doubling time, from the measured dry-mass composition.",
    "Mass._build_trna_data": "Loads each tRNA's abundance relative to 16S rRNA at several growth rates, so its share can be set at the cell's growth rate.",
    "MoleculeGroups._build_molecule_groups": "Builds the named groups of molecules the processes look up: amino acids, nucleotides, the rRNAs of each ribosomal subunit, RNA polymerase and ribosome subunits, and the like.",
    "Complexation.__init__": "Builds the complexation network: each reaction that assembles subunits into a protein complex, as a stoichiometric matrix.",
    "Equilibrium.__init__": "Builds the fast binding reactions held at equilibrium (mostly small molecules binding proteins, including TF ligands), with their forward and reverse rates.",
    "Replication._build_gene_data": "Lists every gene with its symbol and the RNA (cistron) it encodes.",
    "Replication._build_replication": "Encodes the genome on both strands as the sequences DNA polymerase copies, with each replichore's length and the nucleotide weights.",
    "Replication._build_sequence": "Stores the genome sequence, its reverse complement, its length and its base counts.",
    "RnaDecay._buildRnaDecayData": "Loads the endoRNases and their catalytic rates (kcat); step 3 fits their kinetics so each RNA decays at its half-life.",
    "Transcription._build_cistron_data": "Builds each cistron (the stretch of RNA that encodes one gene product): its gene, length, mass, type (mRNA, tRNA, rRNA…), position on the chromosome and degradation rate from the measured half-life, else the average.",
    "Transcription._build_rna_data": "Builds the transcription units: which genes each RNA covers (operons), its length and degradation rate (from the measured half-lives) and its starting expression and synthesis probability.",
    "Transcription._build_mature_rna_data": "Records which enzymes process each tRNA and rRNA precursor into its mature form.",
    "Transcription._build_transcription": "Sets RNA polymerase's footprint on DNA and prepares the sequences it transcribes.",
    "Translation._build_monomer_data": "Builds each protein: its length, mass, the mRNA that encodes it and its degradation rate, taking the half-life from the hand-set, measured, pulsed-SILAC or N-end-rule values, in that order.",
    "Translation._build_translation": "Sets the ribosome's footprint on mRNA and prepares the amino-acid sequences ribosomes translate.",
    "Translation._build_translation_efficiency": "Gives each protein its gene's translation efficiency: how often ribosomes start on its mRNA, relative to the others.",
    "TwoComponentSystem.__init__": "Builds the two-component signalling systems: sensor autophosphorylation and phosphotransfer to the response regulators, with their rates.",
    "TranscriptionRegulation.__init__": "Sets up the transcription factors: their targets, their type (one-component, two-component or no ligand) and the basal and bound synthesis probabilities that steps 6 and 7 fit.",
    "ExternalState._initialize_environment": "Defines the environment: the media timelines, and which compartment each external molecule exchanges with.",
    "InternalState._build_compartments": "Lists the cell's compartments and their one-letter tags.",
    "SimulationDataEcoli._add_base_codes": "Fixes the order of the amino-acid, NTP, NMP and dNTP alphabets used by every sequence.",
    "SimulationDataEcoli._add_compartment_keys": "Indexes the compartments by name and tag.",
    "SimulationDataEcoli._add_condition_data": "Defines the growth conditions (medium, doubling time, which TFs are active) and each TF's measured fold change on its target genes.",
    "SimulationDataEcoli._add_molecular_weight_keys": "Names the mass categories (protein, RNA, DNA, metabolite and so on) every molecule's mass is split into.",
    "Media._get_recipes": "Loads the media recipes: which stock media and supplements, in what volumes, make each medium.",
    "Media._get_stock_media": "Loads each stock medium's molecule concentrations.",
    "Metabolism._build_metabolism": "Builds FBA's network: reaction stoichiometry, which enzyme catalyses each reaction and which kinetic constraints are switched off; loads the amino-acid export rates.",
}
# What a value ParCa hands between its steps (or keeps on sim_data) holds. Parts of the model are
# described in model_flow.PART_DESC.
VALUE_DESC = {
    "tf_to_fold_change": "each transcription factor's measured fold change on each target gene",
    "tf_to_direction": "whether each transcription factor activates or represses each target",
    "tf_to_active_inactive_conditions": "for each transcription factor, the conditions in which it is active and inactive",
    "conditions": "each growth condition: its medium and settings",
    "condition_to_doubling_time": "each condition's doubling time",
    "condition_active_tfs": "the transcription factors active in each condition",
    "condition_inactive_tfs": "the transcription factors inactive in each condition",
    "ordered_conditions": "the conditions, in order",
    "nutrient_to_doubling_time": "each medium's doubling time",
    "adjustments": "the literature corrections step 2 applies",
    "molecule_groups": "named groups of molecules",
    "molecule_ids": "the ids of key molecules",
    "getter": "lookups of each molecule's mass, sequence and compartment",
    "relation": "the links between RNAs, proteins and complexes",
    "bulk_molecules": "every molecule the cell counts in bulk, with its mass",
    "external_state": "the environment: media, timelines and exchange molecules",
    "common_names": "readable names, for display",
    "amino_acid_code_to_id_ordered": "the amino-acid alphabet",
    "ntp_code_to_id_ordered": "the NTP alphabet",
    "nmp_code_to_id_ordered": "the NMP alphabet",
    "dntp_code_to_id_ordered": "the dNTP alphabet",
    "compartment_abbrev_to_index": "compartment tags, indexed",
    "compartment_abbrev_to_id": "compartment tags to names",
    "compartment_id_to_index": "compartment names, indexed",
    "submass_name_to_index": "the mass categories, indexed",
}


def _first_sentence(doc: str, n: int = 1) -> str:
    """A docstring's first prose sentence: no section headings or underlines, no Args/Returns."""
    import re
    lines = doc.splitlines()
    keep = []
    for i, ln in enumerate(lines):
        t = ln.strip()
        if t and set(t) <= set("=-~"):
            if keep and keep[-1] == lines[i - 1].strip():
                keep.pop()                       # the heading this underlines
            keep.append("")
            continue
        keep.append(t)
    paras = [" ".join(p.split()) for p in "\n".join(keep).split("\n\n")]
    for p in paras:
        if not p or re.match(r"^(Args|Arguments|Returns|Parameters|Attributes set|Note)\b", p):
            continue
        sents = re.findall(r".+?[.!?](?=\s|$)", p) or [p]
        out = sents[0]
        for x in sents[1:n]:                     # a second sentence when the first is short
            if len(out) > 110:
                break
            out += " " + x.strip()
        return out if len(out) <= 320 else out[:318].rsplit(" ", 1)[0] + "…"
    return ""


def process_docs() -> dict:
    """``{configuration name: the first sentence of the process's docstring}`` -- the name
    ``get_<name>_config`` is registered under in ``get_config_by_name``, matched to the class whose
    ``name`` (or module ``NAME``) it is."""
    import re
    from ecoli_explorer.model_flow import SIM_DATA_PY
    reg = dict(re.findall(r'"([\w\-]+)": self\.get_(\w+)_config', SIM_DATA_PY.read_text()))
    found: dict = {}
    root = lazy("v2ecoli").path()
    for p in root.rglob("*.py"):
        if "parca" in p.parts or "browser" in p.parts:
            continue
        try:
            tree = ast.parse(p.read_text())
        except (SyntaxError, UnicodeDecodeError):
            continue
        consts = {t.id: n.value.value for n in tree.body if isinstance(n, ast.Assign)
                  for t in n.targets if isinstance(t, ast.Name) and isinstance(n.value, ast.Constant) and isinstance(n.value.value, str)}
        for c in (n for n in tree.body if isinstance(n, ast.ClassDef)):
            for b in c.body:
                if isinstance(b, ast.Assign) and any(getattr(t, "id", None) == "name" for t in b.targets):
                    v = b.value.value if isinstance(b.value, ast.Constant) else consts.get(getattr(b.value, "id", ""))
                    if isinstance(v, str) and v in reg and reg[v] not in found:
                        # the class's own ``description`` first (written to describe the process),
                        # else its module's or class's docstring
                        desc = next((b2.value.value for b2 in c.body if isinstance(b2, ast.Assign)
                                     and any(getattr(t, "id", None) == "description" for t in b2.targets)
                                     and isinstance(b2.value, ast.Constant) and isinstance(b2.value.value, str)), "")
                        doc = _first_sentence(desc.split("\u2014", 1)[-1].strip() if "\u2014" in desc[:60] else desc, 2) \
                            or _first_sentence(ast.get_docstring(tree) or "") or _first_sentence(ast.get_docstring(c) or "")
                        if doc:
                            found[reg[v]] = doc[0].upper() + doc[1:]
    return found


def file_info(path) -> dict:
    """What a data file says about itself: its header comments, its columns and how many rows."""
    out: dict = {"comments": [], "columns": [], "rows": 0}
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                if ln.startswith("#"):
                    if not out["columns"]:
                        out["comments"].append(ln.lstrip("# ").rstrip())
                    continue
                if not out["columns"]:
                    out["columns"] = [c.strip().strip('"') for c in ln.rstrip("\n").split("\t")]
                elif ln.strip():
                    out["rows"] += 1
    except OSError:
        pass
    out["comments"] = [c for c in out["comments"] if c][:4]
    return out


def schema_descriptions() -> dict:
    """``{table name: description}`` from the ecoli-sources package's own schemas, where it has one."""
    out: dict = {}
    try:
        import importlib
        import pkgutil
        import schemas
        for m in pkgutil.iter_modules(schemas.__path__):
            try:
                mod = importlib.import_module(f"schemas.{m.name}")
            except Exception:                    # noqa: BLE001 -- a schema module that won't import has none
                continue
            for v in vars(mod).values():
                if type(v).__name__ == "DataFrameSchema" and getattr(v, "name", None) and v.description:
                    out.setdefault(v.name, " ".join(v.description.split()))
    except ImportError:
        pass
    return out


def config_columns() -> dict:
    """``{part: {process: {field: [column, ...] or ["*"]}}}`` -- the columns of each table a process
    configuration reads (``...transcription.rna_data["deg_rate"]``), or ``"*"`` where it takes the
    whole table (``rna_data`` passed as is, or ``rna_data.fullArray()``). Read the way
    ``model_flow.part_users`` reads the configuration code, one level deeper."""
    from ecoli_explorer.model_flow import SIM_DATA_PY
    use: dict = {}
    for cls in (n for n in ast.parse(SIM_DATA_PY.read_text()).body if isinstance(n, ast.ClassDef)):
        for m in cls.body:
            if not (isinstance(m, ast.FunctionDef) and m.name.startswith("get_") and m.name.endswith("_config")):
                continue
            proc, alias = m.name[4:-7], {}
            for n in ast.walk(m):
                if isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name):
                    c = _chain(n.value)
                    if c[:2] == ["self", "sim_data"]:
                        alias[n.targets[0].id] = c[2:]
            parent = {c: p for p in ast.walk(m) for c in ast.iter_child_nodes(p)}
            for n in ast.walk(m):
                if not isinstance(n, ast.Attribute) or isinstance(parent.get(n), ast.Attribute):
                    continue
                c = _chain(n)
                rest = c[2:] if c[:2] == ["self", "sim_data"] else (alias[c[0]] + c[1:] if c and c[0] in alias else None)
                if not rest:
                    continue
                if rest[0] == "process":
                    rest = rest[1:]
                if len(rest) < 2 or rest[1].startswith("_"):
                    continue
                part, field = rest[0], rest[1]
                if len(rest) > 2:                # .rna_data.fullArray() and the like: the whole table
                    col = "*"
                else:
                    par = parent.get(n)
                    col = par.slice.value if isinstance(par, ast.Subscript) and isinstance(par.slice, ast.Constant) \
                        and isinstance(par.slice.value, str) else "*"
                use.setdefault(part, {}).setdefault(proc, {}).setdefault(field, set()).add(col)
    return {pt: {p: {f: sorted(c) for f, c in fs.items()} for p, fs in procs.items()} for pt, procs in use.items()}


# --- the loader --------------------------------------------------------------------------------

def step1_options() -> dict:
    """The keyword arguments step 1 passes ``KnowledgeBaseEcoli`` (literals only; a variable
    argument, like ``new_genes_option=new_genes``, comes back as its name)."""
    tree = ast.parse(STEP1_PY.read_text())
    for n in ast.walk(tree):
        if isinstance(n, ast.Call) and getattr(n.func, "id", None) == "KnowledgeBaseEcoli":
            out = {}
            for k in n.keywords:
                try:
                    out[k.arg] = ast.literal_eval(k.value)
                except ValueError:
                    out[k.arg] = {"variable": ast.unparse(k.value)}
                    VARIABLE_OPTS.add(k.arg)
            return out
    return {}


def _option_guards() -> dict:
    """``{"rrna_options.remove_rrff.genes_removed": ("remove_rrff", "remove_rrff"), ...}``: tables
    (or, ending in ".", prefixes of tables) the loader only loads or merges inside an ``if`` on one
    of its options -- the option's name and the test as written."""
    tree = ast.parse(KB_PY.read_text())
    out: dict = {}

    def visit(node, guard):
        if isinstance(node, ast.If):
            t = node.test
            name = t.id if isinstance(t, ast.Name) else _chain(t.left)[-1] if isinstance(t, ast.Compare) and _chain(t.left) else None
            if name:
                for c in node.body:
                    visit(c, (name, ast.unparse(t)))
                for c in node.orelse:
                    visit(c, guard)
                return
        if guard and isinstance(node, ast.Constant) and isinstance(node.value, str) and "." in node.value:
            out.setdefault(node.value, guard)
        if guard and isinstance(node, ast.Call) and ast.unparse(node.func) == "os.path.join" \
                and all(isinstance(a, ast.Constant) for a in node.args) and node.args:
            out.setdefault(".".join(a.value for a in node.args).rsplit(".", 1)[0], guard)
        for c in ast.iter_child_nodes(node):
            visit(c, guard)
    visit(tree, None)
    return out


def loaded() -> dict:
    """Run the loader with step 1's options on a recording bundle. Returns which bundle keys it
    opened, the attribute each landed on, and its merge tables."""
    from v2ecoli.processes.parca.reconstruction.ecoli import knowledge_base_raw as kbr
    from v2ecoli.processes.parca.reconstruction.ecoli.sources import SourceBundle, relpath_to_key

    opened: dict = {}

    class Recording(SourceBundle):
        def resolve_relpath(self, rel, *a, **k):
            key = relpath_to_key(rel)
            stem = rel.replace("\\", "/").rsplit(".", 1)[0]
            opened.setdefault(key, SPECIAL_ATTR.get(stem, stem.replace("/", ".")))
            return super().resolve_relpath(rel, *a, **k)

        def path(self, key, *a, **k):
            opened.setdefault(key, f"{TPM_ATTR}[{key!r}]")
            return super().path(key, *a, **k)

    opts = step1_options()
    kw = {k: v for k, v in opts.items() if not isinstance(v, dict) and k != "bundle"}
    for k, v in opts.items():
        if isinstance(v, dict) and k == "new_genes_option":
            kw[k] = "off"                        # step 1's default ('' / 'off' = none)
    kb = kbr.KnowledgeBaseEcoli(bundle=Recording(), **kw)
    return {"opened": opened, "options": {k: (v if not isinstance(v, dict) else v["variable"]) for k, v in opts.items() if k != "bundle"},
            "removed": dict(kb.removed_data), "added": dict(kb.added_data), "modified": dict(kb.modified_data),
            "list_of_dict": [p.replace("\\", "/") for p in kb.list_of_dict_filenames]}


# --- who reads each table ----------------------------------------------------------------------

def _chain(n) -> list:
    out = []
    if isinstance(n, ast.Call) and getattr(n.func, "id", None) == "cast" and len(n.args) == 2:
        n = n.args[1]                            # cast(Any, raw_data).x is raw_data.x
    while isinstance(n, ast.Attribute):
        if isinstance(n.value, ast.Call) and getattr(n.value.func, "id", None) == "cast" and len(n.value.args) == 2:
            out.append(n.attr)
            n = n.value.args[1]
            continue
        out.append(n.attr)
        n = n.value
    if isinstance(n, ast.Name):
        out.append(n.id)
    return out[::-1]


def _method_flow(fn: ast.FunctionDef, loop: dict) -> dict:
    """Inside one method: which ``self.<attr>`` each raw_data table reaches. Local names are
    followed statement by statement, in order (``x = raw_data.genes``; ``for row in x: ...
    self.a[k] = row[...]``): assigning a name replaces what it carries, so a loop variable reused
    for another table doesn't drag the first one along."""
    attrs: dict = {}
    attrcols: dict = {}                          # {self attr: {column: {table chain}}}
    colt: dict = {}                              # {local array: {column: {table chain}}}

    def cols_in(e) -> dict:
        got: dict = {}
        for x in ast.walk(e):
            if isinstance(x, ast.Name) and x.id in colt:
                for c, v in colt[x.id].items():
                    got.setdefault(c, set()).update(v)
        return got

    def reads(e, taint) -> set:
        out = set()
        if e is None:
            return out
        comp_targets = {y.id for c in ast.walk(e) if isinstance(c, ast.comprehension)
                        for y in ast.walk(c.target) if isinstance(y, ast.Name)}
        inner = {id(c) for p in ast.walk(e) if isinstance(p, ast.Attribute) for c in [p.value]}
        for x in ast.walk(e):
            if isinstance(x, ast.Attribute) and id(x) not in inner:      # the whole chain only
                c = _chain(x)
                if c[:1] == ["raw_data"] and len(c) > 1:
                    out.add(".".join(c[1:]))
            elif isinstance(x, ast.Call) and getattr(x.func, "id", None) == "getattr" and len(x.args) >= 2:
                c = _chain(x.args[0])
                if c[:1] == ["raw_data"]:
                    a = x.args[1]
                    tails = [a.value] if isinstance(a, ast.Constant) else loop.get(getattr(a, "id", None), [])
                    out.update(".".join(c[1:] + [t]) for t in tails)
            elif isinstance(x, ast.Name) and x.id not in comp_targets:
                out |= taint.get(x.id, set())
        return out

    def self_attr(t):
        while isinstance(t, ast.Subscript):
            t = t.value
        c = _chain(t)
        return c[1] if len(c) == 2 and c[0] == "self" else None

    def base_name(t):
        while isinstance(t, (ast.Subscript, ast.Attribute)):
            t = t.value
        return t.id if isinstance(t, ast.Name) else None

    def assign(t, r, taint, ctx, value=None):
        col = t.slice.value if isinstance(t, ast.Subscript) and isinstance(t.slice, ast.Constant) and isinstance(t.slice.value, str) else None
        if col is not None:                      # x["column"] = v / self.x["column"] = v
            a2 = self_attr(t.value) if not isinstance(t.value, ast.Subscript) else None
            if a2 and _chain(t.value) == ["self", a2]:
                attrcols.setdefault(a2, {}).setdefault(col, set()).update(r)
            elif isinstance(t.value, ast.Name):
                colt.setdefault(t.value.id, {}).setdefault(col, set()).update(r)
        a = self_attr(t)
        if a:
            attrs.setdefault(a, set()).update(r | ctx)
            if value is not None and _chain(t) == ["self", a]:   # self.x = <an array whose columns we know>
                for c, v in cols_in(value).items():
                    attrcols.setdefault(a, {}).setdefault(c, set()).update(v)
        elif isinstance(t, ast.Name):
            taint[t.id] = set(r)                 # a new value replaces the old
            if value is not None:
                carried = cols_in(value)
                if carried or t.id in colt:
                    colt[t.id] = carried
        elif isinstance(t, (ast.Tuple, ast.List)):
            for e in t.elts:
                assign(e, r, taint, ctx)
        else:                                    # d[k] = v, obj.f = v: d now also carries v
            nm = base_name(t)
            if nm:
                taint.setdefault(nm, set()).update(r | (reads(t.slice, taint) if isinstance(t, ast.Subscript) else set()))

    def run(stmts, taint, ctx):
        for st in stmts:
            if isinstance(st, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                continue
            if isinstance(st, ast.Assign):
                r = reads(st.value, taint)
                for t in st.targets:
                    sub = reads(t.slice, taint) if isinstance(t, ast.Subscript) else set()
                    assign(t, r | sub, taint, ctx, st.value)
            elif isinstance(st, (ast.AugAssign, ast.AnnAssign)):
                r = reads(st.value, taint) | (reads(st.target, taint) if isinstance(st, ast.AugAssign) else set())
                assign(st.target, r, taint, ctx)
            elif isinstance(st, (ast.For, ast.AsyncFor)):
                r = reads(st.iter, taint)
                for _ in range(2):               # twice, so what one pass writes reaches the next
                    assign(st.target, r, taint, ctx)
                    run(st.body, taint, ctx)
                run(st.orelse, taint, ctx)
            elif isinstance(st, (ast.If, ast.While)):
                c2 = ctx                          # a test doesn't move data, so it is not carried
                run(st.body, taint, c2)
                run(st.orelse, taint, c2)
            elif isinstance(st, (ast.With, ast.AsyncWith)):
                run(st.body, taint, ctx)
            elif isinstance(st, ast.Try):
                for blk in (st.body, *[h.body for h in st.handlers], st.orelse, st.finalbody):
                    run(blk, taint, ctx)
            elif isinstance(st, ast.Expr) and isinstance(st.value, ast.Call) and isinstance(st.value.func, ast.Attribute):
                call = st.value
                r = set().union(set(), *(reads(y, taint) for y in call.args), *(reads(k.value, taint) for k in call.keywords))
                tgt = call.func.value
                a = self_attr(tgt)
                if a:                             # self.a.append(v), self.a[k].update(v)
                    attrs.setdefault(a, set()).update(r)
                else:
                    nm = base_name(tgt)
                    if nm:
                        taint.setdefault(nm, set()).update(r)
    run(fn.body, {}, set())
    out: dict = {}
    for a, chains in attrs.items():
        for c in chains:
            out.setdefault(c, set()).add(a)
    cols: dict = {}                              # {table chain: {attr: {column}}}
    for a, byc in attrcols.items():
        for col, chains in byc.items():
            for c in chains:
                cols.setdefault(c, {}).setdefault(a, set()).add(col)
    return {"attrs": out, "cols": cols}


class _Scan(ast.NodeVisitor):
    """Every read of ``raw_data``: the table chain, and the class and function it is in."""

    def __init__(self, path: Path):
        self.path, self.cls, self.fn = path, None, None
        self.reads: list = []                    # (chain, class, function, line)
        self.builds: list = []                   # (class, attr, built class): self.attr = Cls(raw_data, ...)
        self.calls: list = []                    # (called name, class, function): f(raw_data, ...)
        self.assigns: dict = {}                  # (class, function) -> {self.<attr> assigned}
        self.flow: dict = {}                     # (class, function) -> {table chain: {self.<attr>}}
        self.docs: dict = {}                     # (class, function) -> its docstring
        self.flowcols: dict = {}                 # (class, function) -> {table chain: {attr: {column}}}

    def visit_ClassDef(self, n):
        prev, self.cls = self.cls, n.name
        self.generic_visit(n)
        self.cls = prev

    def visit_FunctionDef(self, n):
        prev, self.fn = self.fn, n.name
        alias: dict = {}
        for x in ast.walk(n):                    # local names for a table: x = raw_data.a.b
            if isinstance(x, ast.Assign) and len(x.targets) == 1 and isinstance(x.targets[0], ast.Name):
                c = _chain(x.value)
                if c[:1] == ["raw_data"] and len(c) > 1:
                    alias[x.targets[0].id] = c[1:]
        parent = {c: p for p in ast.walk(n) for c in ast.iter_child_nodes(p)}
        # names looped over a literal list: for fc_file in ["fold_changes", "fold_changes_nca"]
        loop: dict = {}
        for x in ast.walk(n):
            if isinstance(x, ast.For) and isinstance(x.target, ast.Name) and isinstance(x.iter, (ast.List, ast.Tuple)):
                vals = [e.value for e in x.iter.elts if isinstance(e, ast.Constant) and isinstance(e.value, str)]
                if vals and len(vals) == len(x.iter.elts):
                    loop[x.target.id] = vals
        for x in ast.walk(n):
            if isinstance(x, ast.Attribute) and not isinstance(parent.get(x), ast.Attribute):
                c = _chain(x)
                if c[:1] == ["raw_data"] and len(c) > 1:
                    self.reads.append((c[1:], self.cls, n.name, x.lineno))
                elif c and c[0] in alias:
                    self.reads.append((alias[c[0]] + c[1:], self.cls, n.name, x.lineno))
            elif isinstance(x, ast.Call):
                fname = getattr(x.func, "id", None) or getattr(x.func, "attr", None)
                args = x.args
                if fname == "getattr" and len(args) >= 2:
                    c = _chain(args[0])
                    if c[:1] == ["raw_data"]:
                        if isinstance(args[1], ast.Constant):
                            tails = [[args[1].value]]
                        elif isinstance(args[1], ast.Name) and args[1].id in loop:
                            tails = [[v] for v in loop[args[1].id]]
                        else:
                            tails = [[]]
                        for tail in tails:
                            self.reads.append((c[1:] + tail, self.cls, n.name, x.lineno))
                elif args and _chain(args[0]) == ["raw_data"] and fname:
                    self.calls.append((fname, self.cls, n.name))
            elif isinstance(x, ast.Assign):
                for t in x.targets:
                    tt = t.value if isinstance(t, ast.Subscript) else t
                    c = _chain(tt)
                    if len(c) == 2 and c[0] == "self":
                        self.assigns.setdefault((self.cls, n.name), set()).add(c[1])
                        v = x.value
                        if isinstance(v, ast.Call) and v.args and _chain(v.args[0]) == ["raw_data"]:
                            built = getattr(v.func, "id", None) or getattr(v.func, "attr", None)
                            if built:
                                self.builds.append((self.cls, c[1], built))
        if self.cls:                             # every method: which of its object's fields each table reaches
            fl = _method_flow(n, loop)
            self.flow[(self.cls, n.name)] = fl["attrs"]
            self.flowcols[(self.cls, n.name)] = fl["cols"]
        self.docs[(self.cls, n.name)] = ast.get_docstring(n) or ""
        self.fn = prev
        # nested functions are covered by the walk above; don't visit them again

    visit_AsyncFunctionDef = visit_FunctionDef


def _scan_all() -> list:
    out = []
    for p in sorted(PARCA.rglob("*.py")):
        if p == KB_PY:
            continue
        s = _Scan(p)
        s.visit(ast.parse(p.read_text()))
        out.append(s)
    return out


def _sim_data_paths(scans) -> dict:
    """``{class name: "process.transcription"}`` -- where on sim_data each class's object lives."""
    parent: dict = {}
    for s in scans:
        for owner, attr, built in s.builds:
            parent.setdefault(built, (owner, attr))
    out = {}
    for cls in parent:
        path, c, seen = [], cls, set()
        while c in parent and c not in seen:
            seen.add(c)
            owner, attr = parent[c]
            path.append(attr)
            c = owner
        if c == SIM_DATA_ROOT:
            out[cls] = ".".join(reversed(path))
    return out


def _destinations(scans) -> dict:
    """``{(class, function): [sim_data attribute, ...]}`` for every place that reads raw_data."""
    paths = _sim_data_paths(scans)
    # module-level functions handed raw_data: they work for whoever calls them
    callers: dict = {}
    for s in scans:
        for fname, cls, fn in s.calls:
            callers.setdefault(fname, []).append((cls, fn))
    assigns = {k: v for s in scans for k, v in s.assigns.items()}

    def dest(cls, fn, depth=0):
        if cls == SIM_DATA_ROOT:
            return sorted(a for a in assigns.get((cls, fn), ()) if a not in ("operons_on", "stable_rrna"))
        if cls in paths:
            return [paths[cls]]
        if depth < 4:
            got = set()
            for c2, f2 in callers.get(cls or fn, []) + (callers.get(fn, []) if cls else []):
                got.update(dest(c2, f2, depth + 1))
            return sorted(got)
        return []
    return dest


def readers() -> dict:
    """``{table chain: [{"code", "where", "into"}]}`` -- each read of a loaded table."""
    scans = _scan_all()
    dest = _destinations(scans)
    out: dict = {}
    for s in scans:
        for chain, cls, fn, line in s.reads:
            key = ".".join(chain)
            into = dest(cls, fn)
            # the fields of its object this table reaches inside the method (public ones only)
            f = s.flow.get((cls, fn), {})
            reached = sorted({a for c, v in f.items() if c == key or c.startswith(key + ".") or key.startswith(c + ".") for a in v
                              if not a.startswith("_")})
            fc = s.flowcols.get((cls, fn), {})
            columns: dict = {}
            for c, byattr in fc.items():
                if c == key or c.startswith(key + ".") or key.startswith(c + "."):
                    for a, cs in byattr.items():
                        if a in reached:
                            columns.setdefault(a, set()).update(cs)
            if cls == SIM_DATA_ROOT:             # a sim_data method: what it reaches is sim_data's own attributes
                into, reached, columns = reached, [], {}
            rel = _rel(s.path)
            where = f"{cls}.{fn}" if cls else fn
            rec = {"code": f"{rel}:{line}", "where": where, "into": into, "fields": reached,
                   "columns": {a: sorted(v) for a, v in columns.items()},
                   "doc": _first_sentence(s.docs.get((cls, fn), "")), "desc": READER_DESC.get(where, "")}
            lst = out.setdefault(key, [])
            same = next((r for r in lst if r["where"] == rec["where"] and r["into"] == rec["into"]), None)
            if same:
                same["fields"] = sorted(set(same["fields"]) | set(reached))
                for a, v in rec["columns"].items():
                    same["columns"][a] = sorted(set(same["columns"].get(a, [])) | set(v))
            else:
                lst.append(rec)
    return out


# --- step 1's scatter: which port carries each sim_data attribute ------------------------------

def step1_ports() -> dict:
    """``{"process.transcription": "transcription", "internal_state.bulk_molecules": "bulk_molecules", ...}``
    from step 1's ``out = {port: sim_data.<attr>, ...}``."""
    tree = ast.parse(STEP1_PY.read_text())
    for n in ast.walk(tree):
        if isinstance(n, ast.Assign) and any(getattr(t, "id", None) == "out" for t in n.targets) and isinstance(n.value, ast.Dict):
            res = {}
            for k, v in zip(n.value.keys, n.value.values):
                if isinstance(v, ast.Call) and v.args:          # dict(sim_data.x)
                    v = v.args[0]
                c = _chain(v)
                if c[:1] == ["sim_data"] and len(c) > 1 and isinstance(k, ast.Constant):
                    res[".".join(c[1:])] = k.value
            return res
    return {}


# --- putting it together -----------------------------------------------------------------------

def _table_readers(attr: str, reads: dict) -> list:
    """Reads of a table: of itself or of something in it (``raw_data.condition.media`` reads every
    medium file; ``raw_data.genes`` does not read ``genes_removed``)."""
    out = []
    for chain, rs in reads.items():
        if chain == attr or chain.startswith(attr + ".") or chain.startswith(attr + "[") or attr.startswith(chain + "."):
            out.extend(rs)
    return out


def file_routes(sources: dict, steps: list, users: dict) -> dict:
    """Every data file's route, keyed by its bundle key."""
    L = loaded()
    reads = readers()
    ports = step1_ports()
    guards = _option_guards()
    opened, opts = L["opened"], L["options"]
    merged_into: dict = {}
    for how, table in (("rows removed from", L["removed"]), ("rows added to", L["added"]), ("rows changed in", L["modified"])):
        for base, part in table.items():
            merged_into.setdefault(part, []).append({"how": how, "into": base, "into_key": base.replace(".", "__")})
    tpm_read = TPM_ATTR in reads or any(k.startswith(TPM_ATTR) for k in reads)

    shared_users: dict = {}                      # {sim_data attribute's root: {process: [field]}}
    shared_ports: dict = {}                      # {port: {"read": [step], "write": [step]}}

    def into_route(attrs):
        seen, out = set(), []
        for a in attrs:
            if a in seen:
                continue
            seen.add(a)
            root = a.split(".")[1] if a.startswith("process.") else a.split(".")[0]
            port = next((ports[q] for q in (".".join(a.split(".")[:i]) for i in range(a.count(".") + 1, 0, -1)) if q in ports), None)
            # the whole of sim_data travels on as ``sim_data_root``; its other attributes go with it
            p = port or "sim_data_root"
            if p not in shared_ports:
                shared_ports[p] = {"read": [st["n"] for st in steps if p in st["reads"]["sim_data"] or p in st["reads"]["working"]],
                                   "write": [st["n"] for st in steps if (p in st["writes"]["sim_data"] or p in st["writes"]["working"]) and st["n"] != 1],
                                   "part": any(p in st["writes"]["sim_data"] for st in steps)}
            if users.get(root):
                shared_users[root] = users[root]
            out.append({"attr": a, "port": port, "root": root})
        return out

    def guard_of(attr):
        if attr in guards:
            return guards[attr]
        for k, g in guards.items():
            if k.endswith(".") and attr.startswith(k):
                return g
        return None

    def why_off(g):
        name, test = g
        v = opts.get(name)
        when = f"the {name} option is on" if test == name else f"{test}"
        given = f"step 1 passes {name}={v!r}" if name not in VARIABLE_OPTS \
            else f"step 1 passes {name} from its own {v} setting, which is empty (none) by default"
        return f"Only used when {when}; {given}."

    from ecoli_explorer.provenance import Sources
    src = Sources()
    schemas = schema_descriptions()
    colmap = config_columns()

    def _procs_for(x):
        """Processes whose configuration reads what this reader fills: ``{process: [what]}``, each
        ``field["column"]`` when both sides name the column, ``field`` when the process takes the
        whole table or the columns aren't known. None when the
        fields it fills aren't known (then only the part is)."""
        if not x["fields"] or not x["into"]:
            return None
        a = x["into"][0]
        root = a.split(".")[1] if a.startswith("process.") else a.split(".")[0]
        out = {}
        for p, fl in users.get(root, {}).items():
            hits = []
            for f in sorted(set(fl) & set(x["fields"])):
                filled = set(x["columns"].get(f, []))
                read = set(colmap.get(root, {}).get(p, {}).get(f, ["*"]))
                if filled and "*" not in read:
                    hits.extend(f'{f}["{c}"]' for c in sorted(filled & read))   # nothing shared: not this file's values
                else:
                    hits.append(f)
            if hits:
                out[p] = hits
        return out

    routes = {}
    keys = [k for g in sources.get("groups", []) for k in g["files"]]
    for key in keys:
        r: dict = {"key": key}
        try:
            r["source"] = src.ref(key)
            r["info"] = file_info(src.path(key))
        except Exception:                        # noqa: BLE001 -- a file the bundle can't place has no link
            r["source"] = None
        desc = schemas.get(key) or schemas.get(key.split("__")[-1])
        if desc:
            r.setdefault("info", {})["schema"] = desc
        if key not in opened:
            g = guard_of(key.replace("__", "."))
            r["status"] = "option off" if g else "not loaded"
            r["why"] = why_off(g) if g else "ParCa's loader doesn't open this file: it is not in the loader's list of files (knowledge_base_raw.py)."
            r["into"] = []
            routes[key] = r
            continue
        attr = opened[key]
        r["attr"] = attr
        merges = merged_into.get(attr, [])
        guard = guard_of(attr)
        if attr.startswith(TPM_ATTR):
            rs = _table_readers(TPM_ATTR, reads) if tpm_read else []
        else:
            rs = _table_readers(attr, reads)
        if merges:
            r["status"] = "merged"
            r["merged"] = merges
        elif rs:
            r["status"] = "read"
        elif guard:
            r["status"] = "option off"
            r["why"] = why_off(guard)
        else:
            r["status"] = "unread"
            r["why"] = "Loaded, but no code reads it."
        r["readers"] = [dict(x, procs=_procs_for(x)) for x in rs]
        attrs = [a for x in rs for a in x["into"]]
        # a merged file goes where its base table goes
        for m in merges:
            for x in _table_readers(m["into"], reads):
                attrs.extend(x["into"])
        r["into"] = into_route(attrs)
        routes[key] = r
    from ecoli_explorer.provenance import V2ECOLI_BLOB
    return {"files": routes, "options": opts, "users": shared_users, "ports": shared_ports, "blob": V2ECOLI_BLOB,
            "process_docs": process_docs(), "value_desc": VALUE_DESC}
