"""A small stand-in for the Gaia and TIC archives, serving the fixtures over real HTTP."""

import json
import re
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

import pandas as pd

from lesath.match import separation_arcsec

HERE = Path(__file__).parent / "fixtures"


class FakeArchive:
    """Set `replies[kind]` to a list of (status, body) to misbehave; the last one repeats.

    Kinds: tic, field, orbits, count, flags, velocities, brightness. Set `tables[kind]` to change
    what the archive holds: counts then agree with it.
    """

    def __init__(self):
        self.replies: dict[str, list[tuple[int, str]]] = {}
        self.tables: dict[str, str] = {}
        self.flags = all_files_exist  # from a list of star ids to the flag table
        self.requests: list[str] = []  # the kind of each request
        self.sent: list[str] = []  # everything the client sent, headers included
        self.gate = threading.Event()  # clear it to make file downloads hang
        self.gate.set()
        self._jobs: dict[str, str] = {}
        self._lock = threading.Lock()
        archive = self

        class Handler(BaseHTTPRequestHandler):
            def do_GET(self):
                archive._answer(self, "")

            def do_POST(self):
                n = int(self.headers["Content-Length"])
                archive._answer(self, self.rfile.read(n).decode())

            def log_message(self, *_):
                pass

        self._server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        self._server.daemon_threads = True
        self.url = f"http://127.0.0.1:{self._server.server_port}"
        threading.Thread(target=self._server.serve_forever, args=(0.01,), daemon=True).start()

    def close(self):
        self.gate.set()
        self._server.shutdown()
        self._server.server_close()

    def count(self, kind: str) -> int:
        return self.requests.count(kind)

    def _reply(self, kind: str, normal: str) -> tuple[int, str]:
        with self._lock:
            self.requests.append(kind)
            planned = self.replies.get(kind)
            if not planned:
                return 200, normal
            return planned.pop(0) if len(planned) > 1 else planned[0]

    def table_query(self, query: str) -> tuple[str, str]:
        """The kind of a table query and its honest result."""
        ids = re.findall(r"\d{19}", query)
        if "all_source_flags" in query:
            return "flags", self.flags(ids)
        kind = "orbits" if "nss_two_body_orbit" in query else "field"
        text = self.tables.get(kind, (HERE / f"{kind}.csv").read_text())
        if kind == "orbits":
            header, *rows = text.splitlines(keepends=True)
            text = header + "".join(r for r in rows if r.split(",")[0] in ids)
        if circle := re.search(r"CIRCLE\((.+?),(.+?),(.+?)\)", query):
            text = _inside(text, *map(float, circle.groups()))
        if "COUNT(*)" in query:
            return "count", f"n\n{text.count(chr(10)) - 1}\n"
        return kind, text

    def _answer(self, handler, body: str) -> None:
        self.sent.append(f"{handler.path}\n{handler.headers}\n{body}")
        path = urlsplit(handler.path)
        form = parse_qs(body or path.query)
        if path.path == "/tic":
            star = json.loads(form["request"][0])["params"]["filters"][0]["values"][0]
            reply = self._reply("tic", json.dumps({"status": "COMPLETE", "data": _tic(star)}))
        elif path.path == "/tap" and "QUERY" in form:
            status, text = self._reply(*self.table_query(form["QUERY"][0]))
            if status == 200:
                with self._lock:
                    job = f"/tap/{len(self._jobs)}"
                    self._jobs[job] = text
                handler.send_response(303)
                handler.send_header("Location", self.url + job)
                handler.end_headers()
                return
            reply = status, text
        elif path.path.endswith("/phase"):
            reply = 200, "COMPLETED"
        elif path.path.endswith("/results/result"):
            reply = 200, self._jobs[path.path.removesuffix("/results/result")]
        elif path.path.startswith("/tap/"):
            reply = 200, "<job/>"
        else:
            self.gate.wait(10)
            photometry = form["RETRIEVAL_TYPE"][0] == "EPOCH_PHOTOMETRY"
            kind = "brightness" if photometry else "velocities"
            file = HERE / kind / f"{form['ID'][0]}.csv"
            reply = self._reply(kind, file.read_text() if file.exists() else "")
        data = reply[1].encode()
        try:
            handler.send_response(reply[0])
            handler.send_header("Content-Length", str(len(data)))
            handler.end_headers()
            handler.wfile.write(data)
        except OSError:
            pass  # the client gave up


def _inside(field: str, ra: float, dec: float, degrees: float) -> str:
    header, *rows = field.splitlines(keepends=True)
    i, j = header.split(",").index("ra"), header.split(",").index("dec")
    cells = [r.split(",") for r in rows]
    near = [separation_arcsec(ra, dec, float(c[i]), float(c[j])) <= degrees * 3600 for c in cells]
    return header + "".join(r for r, keep in zip(rows, near) if keep)


FLAGS = "source_id,flagged_id,has_epoch_rv,has_epoch_photometry,fraction_double_lined\n"


def all_files_exist(ids: list[str]) -> str:
    return FLAGS + "".join(f"{i},{i},true,true,0.0\n" for i in ids)


def _tic(star: str) -> list[dict]:
    d = pd.read_csv(HERE / "candidates.csv")
    d = d[d.star == f"TIC{star}"]
    return [
        # The J2000 position is off on purpose: using it would miss the star.
        {
            "ID": int(star),
            "ra": x.ra + 0.01,
            "dec": x.dec,
            "RA_orig": x.ra,
            "Dec_orig": x.dec,
            "Tmag": x.st_tmag,
        }
        for x in d.itertuples()
    ]
