"""Only for run_faults.py --record: in every Python the tests start, note the lines run and the requests a server is sent."""
import json
import os
import sys

if os.environ.get("COVERAGE_PROCESS_START"):
    import coverage
    coverage.process_startup()

if os.environ.get("EXPLORER_USE_LOG"):
    import http.server
    _parse = http.server.BaseHTTPRequestHandler.parse_request

    def _note(what: dict) -> None:
        with open(os.environ["EXPLORER_USE_LOG"], "a") as f:
            f.write(json.dumps({**what, "command": [a for a in getattr(sys, "orig_argv", sys.argv)[1:] if len(a) < 300]}) + "\n")

    def parse_request(self):
        ok = _parse(self)
        if ok and self.path.startswith("/__seen?"):          # from page.html: not one of the Explorer's requests
            _note({"page": self.path.split("?", 1)[1]})
            self.send_response(204)
            self.end_headers()
            return False
        if ok:
            _note({"request": self.path.split("?")[0], "browser": "Mozilla" in (self.headers.get("User-Agent") or "")})
        return ok

    http.server.BaseHTTPRequestHandler.parse_request = parse_request
    _note({"started": True})

    _src, _here, _seen = os.environ["EXPLORER_USE_SRC"], os.path.dirname(os.path.abspath(__file__)), set()

    def _watch(event, args):
        """The Explorer's own files read as text (its page, or a file a test inspects or copies), and any Python started without
        this recorder, whose lines would go unseen."""
        if event == "open" and isinstance(args[0], str) and args[0].startswith(_src) and args[0] not in _seen:
            f = sys._getframe(1)
            if not f.f_code.co_filename.startswith("<frozen importlib") and "/coverage/" not in f.f_code.co_filename:
                _seen.add(args[0])
                _note({"read": os.path.relpath(args[0], _src)})
        elif event == "subprocess.Popen":
            env = args[3] if args[3] is not None else os.environ
            path = (env.get("PYTHONPATH") or "") if hasattr(env, "get") else ""
            if "python" in str(args[0]) + str(args[1]) and _here not in path:
                _note({"unseen": [str(x)[:200] for x in (args[1] if isinstance(args[1], (list, tuple)) else [args[1]])][:6]})

    sys.addaudithook(_watch)
