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
            by, g = set(), f
            while g:
                by.add((os.path.basename(g.f_code.co_filename), g.f_code.co_name))
                g = g.f_back
            # the Explorer copying itself for a program it starts: that program is recorded too, so the copying is not a use
            copying = by & {("builders.py", x) for x in ("_hash_files", "staged", "staged_explorer")}
            if not copying and not f.f_code.co_filename.startswith("<frozen importlib") and "/coverage/" not in f.f_code.co_filename:
                _seen.add(args[0])
                _note({"read": os.path.relpath(args[0], _src)})
        elif event == "subprocess.Popen":
            env = args[3] if args[3] is not None else os.environ
            path = (env.get("PYTHONPATH") or "") if hasattr(env, "get") else ""
            flags = [str(x) for x in args[1][1:4]] if isinstance(args[1], (list, tuple)) else []
            if "python" in str(args[0]) + str(args[1]) and (_here not in path or {"-I", "-E", "-S"} & set(flags)):
                _note({"unseen": [str(x)[:200] for x in (args[1] if isinstance(args[1], (list, tuple)) else [args[1]])][:6]})

    sys.addaudithook(_watch)

    # The Explorer starts its builders with an environment of its own, without the recorder: add it at the end of theirs.
    import subprocess
    _init, _mine = subprocess.Popen.__init__, [p for p in os.environ.get("PYTHONPATH", "").split(os.pathsep) if p][:2]

    def _start(self, *args, **kw):
        env = kw.get("env")
        if env is not None and _here not in (env.get("PYTHONPATH") or ""):
            kept = {k: os.environ[k] for k in ("EXPLORER_USE_LOG", "EXPLORER_USE_SRC", "COVERAGE_PROCESS_START") if k in os.environ}
            kw["env"] = {**env, **kept, "PYTHONPATH": os.pathsep.join([p for p in [env.get("PYTHONPATH"), *_mine] if p])}
        _init(self, *args, **kw)

    subprocess.Popen.__init__ = _start
