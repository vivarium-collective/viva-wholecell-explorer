"""Build the read-only website of this repository's investigation, and check it before it is published.

    python workspace/publish/build_site.py <output folder> [--base /viva-wholecell-explorer]

Needs `vivarium-workbench-publish` (the vivarium-workbench package) beside this Python. The output holds a start page
and, under workbench/, the read-only workbench. It fails if a study or a pass limit is missing from what was built.
"""
import argparse
import html
import json
import shutil
import subprocess
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
INV = ROOT / "workspace/investigations/explorer-validation"
REPO = "https://github.com/vivarium-collective/viva-wholecell-explorer"
PAGE = """<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Whole-Cell Explorer: validation studies</title>
<style>
:root {{ color-scheme: light dark; }}
body {{ font: 16px/1.55 system-ui, sans-serif; max-width: 46rem; margin: 0 auto; padding: 2.5rem 1.25rem; }}
h1 {{ font-size: 1.6rem; line-height: 1.25; margin: 0 0 .5rem; }} h2 {{ font-size: 1.1rem; margin: 2rem 0 .5rem; }}
ul {{ list-style: none; padding: 0; }} li {{ margin: 1rem 0; }} li li {{ margin: .4rem 0; }} details ul {{ padding-left: 1rem; }} .state {{ opacity: .75; }}
</style></head><body>
<h1>Whole-Cell Explorer: validation studies</h1>
<p>{question}</p>
<p><strong>{verdict}</strong> {detail}</p>
<p><a href="workbench/reports/investigation-{inv}.html">Read the report</a> for the reasoning behind the studies. Each study's own page has its full design.</p>
<h2>The studies, in the order they run</h2>
<ul>
{studies}
</ul>
<p>These pages are read-only. <a href="workbench/">Open the workbench</a> to browse the same content there,
or see the <a href="{repo}">Whole-Cell Explorer</a> itself.</p>
</body></html>
"""


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", type=Path)
    ap.add_argument("--base", default="/viva-wholecell-explorer", help="the website's path on its host")
    a = ap.parse_args()
    if a.out.exists() and any(a.out.iterdir()):
        sys.exit(f"{a.out} is not empty")
    wb = a.out / "workbench"
    exe = shutil.which("vivarium-workbench-publish", path=str(Path(sys.executable).parent)) or "vivarium-workbench-publish"
    subprocess.run([exe, "--workspace", str(ROOT), "--out", str(wb), "--base-path", f"{a.base}/workbench",
                    "--interactive-url", REPO], check=True, stdout=subprocess.DEVNULL)
    for f in wb.rglob("*.map"):
        f.unlink()
    inv = yaml.safe_load((INV / "investigation.yaml").read_text())
    specs = [yaml.safe_load((INV / "studies" / s / "study.yaml").read_text()) for s in inv["studies"]]
    e = html.escape
    (a.out / "index.html").write_text(PAGE.format(
        question=e(inv["question"]), verdict=e(inv["executive"]["verdict"]), detail=e(inv["executive"]["verdict_detail"]),
        inv=inv["name"], repo=REPO, studies="\n".join(
            f'<li>Study {int(s["name"].split("-")[1])}. <a href="workbench/studies/{s["name"]}/">{e(s["title"])}</a> '
            f'<span class="state">({"on hold" if s.get("parked") else e(s["status"])})</span><br>{e(s["question"])}'
            f'<details><summary>{len(s["behavior_tests"])} pass limits</summary><ul>'
            + "".join(f'<li>{e(t["description"])}: <strong>{e(t["pass_if"]["statement"])}</strong></li>' for t in s["behavior_tests"])
            + "</ul></details></li>" for s in specs)))
    (a.out / ".nojekyll").touch()
    # a study's page reads its limits from its own data file
    missing = [str(f) for f in [wb / f"reports/investigation-{inv['name']}.html"] if not f.is_file()]
    for s in specs:
        page, data = wb / "studies" / s["name"] / "index.html", wb / "api" / "study" / f"{s['name']}.json"
        if not (page.is_file() and data.is_file()):
            missing.append(s["name"])
            continue
        shown = json.dumps(json.loads(data.read_text()), ensure_ascii=False)
        missing += [f"{s['name']}: {t['name']}" for t in s["behavior_tests"]
                    if json.dumps(t["pass_if"]["statement"], ensure_ascii=False) not in shown]
    if missing:
        sys.exit("missing from what was built: " + ", ".join(missing))
    print(f"built {len(specs)} studies and {sum(len(s['behavior_tests']) for s in specs)} pass limits in {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
