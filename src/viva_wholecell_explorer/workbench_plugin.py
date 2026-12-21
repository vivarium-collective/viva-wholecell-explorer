"""The Explorer's workbench plugin: its read-only tools for the workbench's chat.

The workbench chat calls any route of the workbench's own API (its list/describe/call operation tools),
and a plugin's routes are part of that API (``/api/plugins/<name>/*``). This plugin adds GET routes that
forward to the ``/api/ask/*`` routes of the Explorer serving this workspace (``ask.py``), whichever
model it reads (v2ecoli or vEcoli). They answer with a few cited numbers, never a whole series, and
refuse rather than guess.

It is optional and off by default. A model's own plugin can hand the tools on (``register``): v2ecoli's
does, so a v2ecoli workspace keeps ``plugins: [v2ecoli]``. For a model with no plugin of its own
(vEcoli), turn on this one: ``plugins: [viva-wholecell-explorer]`` in ``workspace.yaml`` (or
``VIVARIUM_WORKBENCH_PLUGINS=viva-wholecell-explorer``); not both. The Explorer works without it. It is loaded only by the workbench (it needs FastAPI and the workbench's plugin API).

The routes only read. They never start or restart the Explorer (a GET from a chat must not): when no
Explorer is serving this workspace, they say how to open one.
"""
from __future__ import annotations

import json
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Optional

from fastapi import APIRouter, Depends, Query
from vivarium_workbench.api.deps import get_workspace
from vivarium_workbench.plugins import WorkbenchPlugin

TAG = "Explorer"
NAME = "viva-wholecell-explorer"         # the plugin's name: workspace.yaml plugins:, and /api/plugins/<NAME>/*
TIMEOUT_S = 180            # a run's first question builds its field list (seconds, once)

from viva_wholecell_explorer.ask import PARAMS, RULES, TOOLS      # noqa: E402 -- said once, shared with the MCP endpoint


def _doc(name: str) -> dict:
    """An operation's summary and description: the chat model reads the description (its first 1,500
    characters) through describe_operation, so the rules are said there."""
    summary, description, _, _ = TOOLS[name]
    return {"summary": f"Explorer: {summary}", "description": f"{description} {RULES}"}


router = APIRouter(tags=[TAG])


def explorer_port(ws_root: Path) -> "Optional[int]":
    """The port of the Explorer serving this workspace, or None. Only reads each port's /api/meta."""
    from viva_wholecell_explorer.workbench_viewers import _explorer_port, _explorer_settings
    port, running = _explorer_port(Path(ws_root), _explorer_settings(Path(ws_root))["port"])
    return port if running else None


def _forward(ws_root: Path, name: str, params: dict) -> dict:
    port = explorer_port(ws_root)
    if port is None:
        return {"refused": "the Explorer is not running for this workspace",
                "what_to_do": "tell the user to open it from the workbench (the Explorer under Extensions "
                              "in the sidebar, or the Explorer button on a run in Simulations), then ask again"}
    q = urllib.parse.urlencode({k: v for k, v in params.items() if v is not None})
    url = f"http://127.0.0.1:{port}/api/ask/{name}" + (f"?{q}" if q else "")
    try:
        with urllib.request.urlopen(url, timeout=TIMEOUT_S) as r:
            return json.loads(r.read() or b"{}")
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return {"refused": "this Explorer is running code without the chat routes",
                    "what_to_do": "tell the user to reopen the Explorer from the workbench "
                                  "(it restarts on newer code), then ask again"}
        try:
            body = json.loads(e.read() or b"{}")
        except ValueError:
            body = {}
        return {"refused": body.get("error") or f"the Explorer answered {e.code}"}
    except (urllib.error.URLError, TimeoutError) as e:
        return {"refused": f"could not reach the Explorer: {e}"}


RUN = Query(..., description=PARAMS["run"])
FIELD = Query(..., description=PARAMS["field"])
T0 = Query(None, description=PARAMS["t0"])
T1 = Query(None, description=PARAMS["t1"])


@router.get("/explorer/runs", **_doc("runs"))
def runs(query: Optional[str] = Query(None, description="Words to filter by (study, lineage, seed)."),
         limit: int = Query(25, ge=1, le=50), ws: Path = Depends(get_workspace)) -> dict:
    return _forward(ws, "runs", {"query": query, "limit": limit})


@router.get("/explorer/focus", **_doc("focus"))
def focus(ws: Path = Depends(get_workspace)) -> dict:
    return _forward(ws, "focus", {})


@router.get("/explorer/signals", **_doc("signals"))
def signals(run: str = RUN, query: Optional[str] = Query(None, description="Words in the field or molecule name."),
            limit: int = Query(25, ge=1, le=50), ws: Path = Depends(get_workspace)) -> dict:
    return _forward(ws, "signals", {"run": run, "query": query, "limit": limit})


@router.get("/explorer/summarize", **_doc("summarize"))
def summarize(run: str = RUN, field: str = FIELD, t0: Optional[float] = T0, t1: Optional[float] = T1,
              ws: Path = Depends(get_workspace)) -> dict:
    return _forward(ws, "summarize", {"run": run, "field": field, "t0": t0, "t1": t1})


@router.get("/explorer/compare", **_doc("compare"))
def compare(run_a: str = Query(..., description=PARAMS["run"]),      # its own object each: FastAPI names the one it is given
            run_b: str = Query(..., description=PARAMS["run"]), field: str = FIELD,
            t0: Optional[float] = T0, t1: Optional[float] = T1, ws: Path = Depends(get_workspace)) -> dict:
    return _forward(ws, "compare", {"run_a": run_a, "run_b": run_b, "field": field, "t0": t0, "t1": t1})


@router.get("/explorer/source", **_doc("source"))
def source(run: str = RUN, field: str = FIELD, ws: Path = Depends(get_workspace)) -> dict:
    return _forward(ws, "source", {"run": run, "field": field})


MOLECULE = Query(..., description=PARAMS["molecule"])


@router.get("/explorer/changed_by", **_doc("changed_by"))
def changed_by(run: str = RUN, molecule: str = MOLECULE, t0: Optional[float] = T0, t1: Optional[float] = T1,
               ws: Path = Depends(get_workspace)) -> dict:
    return _forward(ws, "changed_by", {"run": run, "molecule": molecule, "t0": t0, "t1": t1})


@router.get("/explorer/regulated_by", **_doc("regulated_by"))
def regulated_by(run: Optional[str] = Query(None, description=PARAMS["run"] + " Omit for the Explorer's own model: "
                                             "no run is needed for the model's regulation."),
                 molecule: str = MOLECULE, ws: Path = Depends(get_workspace)) -> dict:
    return _forward(ws, "regulated_by", {"run": run, "molecule": molecule})


@router.get("/explorer/causes", **_doc("causes"))
def causes(run: str = RUN, molecule: str = MOLECULE, ws: Path = Depends(get_workspace)) -> dict:
    return _forward(ws, "causes", {"run": run, "molecule": molecule})


@router.get("/explorer/groups", **_doc("groups"))
def groups(comparison: Optional[str] = Query(None, description=PARAMS["comparison"] + " Omit to list them."),
           molecule: Optional[str] = Query(None, description=PARAMS["molecule"] + " Omit for the comparison's summary."),
           limit: Optional[int] = Query(None, description=PARAMS["limit"]), ws: Path = Depends(get_workspace)) -> dict:
    return _forward(ws, "groups", {"comparison": comparison, "molecule": molecule, "limit": limit})


@router.get("/explorer/contributions", **_doc("contributions"))
def contributions(comparison: Optional[str] = Query(None, description=PARAMS["comparison"] + " Or give run and compare_with."),
                  run: Optional[str] = Query(None, description=PARAMS["run"]),
                  compare_with: Optional[str] = Query(None, description=PARAMS["compare_with"]), molecule: str = MOLECULE,
                  contrast: Optional[str] = Query(None, description=PARAMS["contrast"]),
                  process: Optional[str] = Query(None, description=PARAMS["process"]), ws: Path = Depends(get_workspace)) -> dict:
    return _forward(ws, "contributions", {"comparison": comparison, "run": run, "compare_with": compare_with, "molecule": molecule,
                                          "contrast": contrast, "process": process})


@router.get("/explorer/parameter", **_doc("parameter"))
def parameter(parameter: str = Query(..., description=PARAMS["parameter"]), ws: Path = Depends(get_workspace)) -> dict:
    return _forward(ws, "parameter", {"parameter": parameter})


@router.get("/explorer/plot", **_doc("plot"))
def plot(run: str = RUN, panels: str = Query(..., description=PARAMS["panels"]), ws: Path = Depends(get_workspace)) -> dict:
    return _forward(ws, "plot", {"run": run, "panels": panels})


@router.get("/explorer/check_answer", **_doc("check_answer"))
def check_answer(text: str = Query(..., description=PARAMS["text"]), ws: Path = Depends(get_workspace)) -> dict:
    return _forward(ws, "check_answer", {"text": text})


@router.get("/explorer/checks", **_doc("checks"))
def checks(run: str = RUN, ws: Path = Depends(get_workspace)) -> dict:
    return _forward(ws, "checks", {"run": run})


def register(reg) -> None:
    """Register the Explorer's chat tools with a workbench plugin's registry. A model's own plugin can
    call it to hand them on under its name (v2ecoli's does: workspaces keep ``plugins: [v2ecoli]``);
    a workspace should then not also turn on this one, or the chat sees every tool twice."""
    reg.api_router(router)


class ExplorerPlugin(WorkbenchPlugin):
    """The Explorer's own plugin, for a model with no plugin of its own (vEcoli)."""
    name = NAME

    def register(self, reg) -> None:
        register(reg)
