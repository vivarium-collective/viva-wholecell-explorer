"""The Genome page's data (/api/genome): each gene and unit where the model puts it, in the genome's own numbering."""
from types import SimpleNamespace

from viva_wholecell_explorer import genome_routes

G = {"origin": 70, "length": 100, "before": -1, "sites": {"origin": {"id": "o", "at": 70}}}


def _get(genome, cistrons, tus, tfs=(), monomers=None, entries=None):
    sent = []
    reg = {"cistrons": cistrons, "tus": tus, "tfs": list(tfs), "monomers": monomers or {}}
    h = SimpleNamespace(model=SimpleNamespace(facts=lambda: {"genome": genome} if genome else {}), regulation=lambda: reg,
                        index=SimpleNamespace(entries=entries or {}), _genes=lambda: {}, _rna_roles=lambda: {}, _family=lambda: None,
                        _model_name=lambda: "a model", _json=lambda o, status=200: sent.append((o, status)))
    genome_routes.get(h, {})
    return sent[0]


def _gene(i, start, length, forward, tus=(0,)):
    place = None if start is None else {"start": start, "length": length, "forward": forward, "kind": "mRNA"}
    return {"id": f"c{i}", "gene_id": f"g{i}", "tus": list(tus), "geometry": place}


def _unit(i, cistrons, start, length, forward, tfs=()):
    return {"id": f"u{i}[c]", "cistrons": cistrons, "coordinate": start, "length": length, "forward": forward, "tfs": list(tfs)}


def test_a_stretch_is_given_by_its_two_ends_on_the_genome():
    """Forward and reverse, on either side of the origin, and across the genome's first base."""
    ends = lambda *a: genome_routes._ends(G, *a)                                             # noqa: E731
    assert ends(0, 1, True) == (70, 70) and ends(5, 10, True) == (75, 84) and ends(5, 10, False) == (66, 75)
    assert ends(-1, 1, True) == (68, 68)                    # the model holds a place before the origin one closer to it
    assert ends(25, 10, True) == (95, 104) and ends(35, 10, False) == (96, 105)              # over the last base: past the length
    covered = {(p - 1) % 100 + 1 for p in range(96, 106)}
    assert covered == {96, 97, 98, 99, 100, 1, 2, 3, 4, 5}


def test_what_has_no_place_is_counted_and_what_a_factor_does_is_the_models():
    tfs = [{"id": "F", "gene": "facA"}, {"id": "H", "gene": None}]
    d, status = _get({**G, "other_genes": [{"id": "x", "symbol": "xyz", "from": 3, "to": 9, "forward": False, "kind": "left out"}],
                      "gene_pages": {"url": "https://db/{}", "missing": ["x"], "note": "Not there."}},
                     [_gene(0, None, 0, True), _gene(1, 5, 10, False)],
                     [_unit(0, [0, 1], 5, 10, False, [{"tf": 1, "fold_bound": 0.25}, {"tf": 0, "fold_bound": None}]), _unit(1, [0], None, 0, True)],
                     tfs, {"P": {"cistron": 1}}, {"P": {"name": "a protein"}, "H": {"short": "Haitch", "name": "the H factor"}, "u0": {"name": "facAB"}})
    assert status == 200 and d["no_place"] == {"genes": 1, "units": 1} and d["others_known"] is True
    one, other = d["genes"]
    assert (one["id"], one["from"], one["to"], one["page"], one["name"], one["simulated"]) == ("g1", 66, 75, "P", "a protein", True)
    assert (other["id"], other["simulated"], other["page"]) == ("x", False, None)
    assert (one["link"], other["link"], d["no_link"]) == ("https://db/g1", None, "Not there.")
    assert [(u["id"], u["genes"], u["tfs"]) for u in d["units"]] == [("u0", [0], [[1, 0.25], [0, None]])]
    assert [(u["name"], u["page"], u["start"]) for u in d["units"]] == [("facAB", "u0", 5)]
    assert [(t["name"], t["title"]) for t in d["tfs"]] == [("FacA", None), ("Haitch", "the H factor")]


def test_a_model_that_does_not_say_where_its_genes_are_has_no_genome_page():
    d, status = _get(None, [_gene(0, 5, 10, True)], [_unit(0, [0], 5, 10, True)])
    assert status == 404 and "a model" in d["error"]
    d, _ = _get(G, [_gene(0, 5, 10, True)], [_unit(0, [0], 5, 10, True)])
    assert d["others_known"] is False and d["genes"][0]["link"] is None and d["no_link"] is None



def test_a_runs_mrna_is_given_by_gene_and_only_where_it_was_counted():
    """By gene, not by place in the run's lists: two runs of different builds are set side by side. A gene without a count is
    left out, never 0; and a run without counts says so."""
    sent = []
    reg = {"cistrons": [{"gene_id": "a", "mrna_pos": 1}, {"gene_id": "b", "mrna_pos": 0}, {"gene_id": "t", "mrna_pos": -1}, {"gene_id": "x", "mrna_pos": 2}]}
    h = SimpleNamespace(_run=lambda qs: SimpleNamespace(name="r"), regulation=lambda: reg, _json=lambda o, status=200: sent.append(o),
                        _any_series=lambda run: (SimpleNamespace(mrna_means=lambda: {0: 0.0, 1: 2.5}), None))
    genome_routes.values(h, {})
    assert sent[-1] == {"run": "r", "mrna": {"a": 2.5, "b": 0.0}}
    h._any_series = lambda run: (None, None)
    genome_routes.values(h, {})
    assert "no mRNA counts" in sent[-1]["error"] and "mrna" not in sent[-1]


def test_the_mean_of_all_genes_is_the_mean_of_each():
    """Over the ticks that were recorded and verified, as one gene's page has it."""
    import numpy as np
    from viva_wholecell_explorer.regulation import ExpressionSeries
    s = ExpressionSeries.__new__(ExpressionSeries)
    s.rows, s.valid = np.array([0, 1, -1, 3]), {"mrna": np.array([True, False, True, True])}
    s.a, s.times = {"mrna": np.array([[1, 9, 9, 3], [0, 9, 9, 0]])}, np.arange(4.)
    assert s.mrna_means() == {0: 2.0, 1: 0.0} and [s.mrna(i, 2)["mean"] for i in (0, 1)] == [2.0, 0.0]
    s.counted_mrna = {1}
    assert s.mrna_means() == {1: 0.0}
    s.a = {}
    assert s.mrna_means() is None

def test_a_gene_with_no_page_of_its_own_opens_a_unit_it_is_on_that_has_one():
    units = [_unit(0, [0, 1], 5, 10, True), _unit(1, [0, 1], 5, 10, True), _unit(2, [1], 5, 10, True)]
    d, _ = _get(G, [_gene(0, 5, 10, True, (0, 1)), _gene(1, 5, 10, True, (0, 1, 2)), _gene(2, 5, 10, True, (0,))], units,
                entries={"u1": {"name": "both"}, "u2": {"name": "one alone"}})
    assert [g["page"] for g in d["genes"]] == ["u1", "u2", None]       # its own unit before a shared one; u0 has no page
