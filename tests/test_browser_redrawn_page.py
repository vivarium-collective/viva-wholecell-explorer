"""A molecule's expression panels wait for /api/expression before they are drawn. If the page is
redrawn meanwhile (Multiseed picked while the molecule opens, say), the box they were for is no
longer on the page: they must stop there, not fill a box nobody sees and then look up its panels by
id (null), which threw "Cannot read properties of null (reading 'isConnected')" in drawExpression."""
import re
from pathlib import Path

PAGE = Path(__file__).resolve().parents[1] / "src" / "viva_wholecell_explorer" / "static" / "index.html"


def _body(name):
    m = re.search(rf"async function {name}\([^)]*\) \{{(.*?)\n\}}", PAGE.read_text(), re.S)
    assert m, f"{name} not found in index.html"
    return m.group(1)


def test_expression_panels_stop_if_the_page_was_redrawn_while_they_waited():
    body = _body("loadExpression")
    waited = body.index("await expressionOf(")
    guard = body.find("if (!box.isConnected) return;", waited)
    filled = body.index("box.innerHTML", waited)
    assert waited < guard < filled, "loadExpression must check the box is still on the page after it waits"
