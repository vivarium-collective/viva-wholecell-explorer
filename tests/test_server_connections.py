"""A page opens many connections at once: the server keeps them all waiting and answers each, none reset."""
import socket
import threading
import types

from viva_wholecell_explorer import server

AT_ONCE = 40          # more than one page's burst, and far more than Python's own default queue


def test_a_burst_of_connections_is_all_answered(tmp_path):
    model = server.Model(tmp_path, index_dir=str(tmp_path / "idx"), index=types.SimpleNamespace(meta={}),
                         catalog=lambda: None, regulation=lambda: None)
    srv = server.make_server(models=server.Models(model), port=0)
    serving = threading.Thread(target=srv.serve_forever, daemon=True)
    port = srv.server_address[1]
    socks = []
    try:
        # nothing is accepted yet, so every one of these has to wait in the system's queue
        for _ in range(AT_ONCE):
            socks.append(socket.create_connection(("127.0.0.1", port), timeout=5))
        serving.start()
        for s in socks:
            s.sendall(b"GET / HTTP/1.0\r\nHost: 127.0.0.1\r\n\r\n")
        replies = []
        for s in socks:
            s.settimeout(20)
            replies.append(s.recv(12))
        assert [r[-3:] for r in replies] == [b"200"] * AT_ONCE
    finally:
        for s in socks:
            s.close()
        if serving.ident:
            srv.shutdown()
        srv.server_close()
