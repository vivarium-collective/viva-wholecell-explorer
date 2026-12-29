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
