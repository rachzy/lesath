"""Fetches what the checks need: the target's place and brightness from the TIC, the rest from Gaia.

Requests carry only star ids, positions and a generic client name. Both catalogues are fixed
releases, so saved replies never expire.
"""

import json
import os
import tempfile
import threading
import time
from collections.abc import Callable, Sequence
from concurrent.futures import FIRST_COMPLETED, Future, ThreadPoolExecutor, wait
from http.client import HTTPException
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from lesath import rules
from lesath.match import find_target, neighbours_of
from lesath.neighbour import needed_dimming
from lesath.tables import read_brightness, read_field, read_orbits, read_velocities
from lesath.types import Candidate, Neighbour, ProgressCallback, ProgressEvent, StarData

# The archive's synchronous endpoint gets overloaded, so table queries run as jobs.
TAP_URL = "https://gea.esac.esa.int/tap-server/tap/async"
FILES_URL = "https://gea.esac.esa.int/data-server/data"
TIC_URL = "https://mast.stsci.edu/api/v0/invoke"
CLIENT_NAME = "python-client"

PARALLEL = 4
TRIES = 4
RETRY_PAUSE = 3  # seconds, longer after each failure
POLL_PAUSE = 2
REQUEST_TIMEOUT = 90  # a file normally takes about 30 seconds
STAR_TIME_LIMIT = 600
HEARTBEAT = 10  # seconds between progress events while waiting

FIELD_ARCSEC = rules.MAX_NEIGHBOUR_ARCSEC + 1  # the exact limit is applied when matching


class ArchiveError(RuntimeError):
    """An archive did not give a usable reply. Try again later; this says nothing about the star."""


def fetch(
    tic_id: int,
    candidates: Sequence[Candidate],
    cache_dir: Path | str | None = None,
    progress: ProgressCallback | None = None,
) -> StarData:
    """Everything the checks need for one star, or ArchiveError.

    Without `cache_dir` nothing is saved. `progress` is called from this thread and may raise to
    cancel.
    """
    star = f"TIC{tic_id}"
    with _Session(cache_dir, progress) as s:
        place = s.wait({"tic": s.start(s.tic, tic_id)}, "Looking up the star")["tic"]
        if place is None:
            return StarData(star, None, "the TIC catalogue has no position and brightness for it")
        ra, dec, tess_mag = place

        text = s.wait({"f": s.start(s.field, tic_id, ra, dec)}, "Finding the star in Gaia")["f"]
        field = read_field(text)
        target, problem = find_target(ra, dec, tess_mag, field)
        if target is None:
            return StarData(star, None, problem)

        near = neighbours_of(target, ra, dec, field)
        jobs = {"orbits": s.start(s.orbits, target.source_id)}
        if target.grvs_mag <= rules.MAX_VELOCITY_GRVS:
            jobs["velocities"] = s.start(s.velocities, target.source_id)
        for n in near:
            if _could_fake_any(n, candidates):
                jobs[n.source_id] = s.start(s.brightness, n.source_id)
        got = s.wait(jobs, "Downloading Gaia files")

    return StarData(
        star,
        target,
        orbits=read_orbits(got.pop("orbits"), target.source_id),
        velocities=read_velocities(got.pop("velocities", "")),
        neighbours=near,
        light_curves={i: read_brightness(text) for i, text in got.items()},
    )


def _could_fake_any(n: Neighbour, candidates: Sequence[Candidate]) -> bool:
    return any(c.depth and needed_dimming(c.depth, n.delta_mag) < 1 for c in candidates)


class _Session:
    """The downloads of one star: parallel requests, retries, saved replies and progress."""

    def __init__(self, cache_dir: Path | str | None, progress: ProgressCallback | None):
        self._cache = Path(cache_dir) if cache_dir is not None else None
        self._progress = progress
        self._pool = ThreadPoolExecutor(PARALLEL, thread_name_prefix="gaia")
        self._stop = threading.Event()
        self._deadline = time.monotonic() + STAR_TIME_LIMIT

    def __enter__(self) -> "_Session":
        return self

    def __exit__(self, *_) -> None:
        # Do not wait: after an error or a cancel, a request may still hang for a while.
        self._stop.set()
        self._pool.shutdown(wait=False, cancel_futures=True)

    def start(self, job: Callable, *args) -> Future:
        return self._pool.submit(job, *args)

    def wait(self, jobs: dict, message: str) -> dict:
        """Results of the jobs, with a progress event at least every HEARTBEAT seconds."""
        left = set(jobs.values())
        while True:
            done = len(jobs) - len(left)
            if self._progress is not None:
                count = f" ({done} of {len(jobs)})" if len(jobs) > 1 else ""
                self._progress(ProgressEvent("downloading", message + count, done / len(jobs)))
            if not left:
                return {k: f.result() for k, f in jobs.items()}
            if time.monotonic() > self._deadline:
                raise ArchiveError("the archives took too long to answer")
            finished, left = wait(left, HEARTBEAT, FIRST_COMPLETED)
            for f in finished:
                f.result()  # raises here if the job failed

    # What is fetched

    def tic(self, tic_id: int) -> tuple[float, float, float] | None:
        """Right ascension, declination and TESS brightness.

        The position is the catalogue's original one (2015.5 for nearly all stars). Its main
        position is for the year 2000, which puts fast-moving stars up to 25 arcsec off.
        """

        def rows(text: str) -> list[dict]:
            reply = json.loads(text)
            if reply["status"] != "COMPLETE":
                raise ValueError(f"status {reply['status']}")
            return reply["data"]

        def get() -> str:
            query = {
                "service": "Mast.Catalogs.Filtered.Tic",
                "format": "json",
                "params": {
                    "columns": "*",
                    "filters": [{"paramName": "ID", "values": [str(tic_id)]}],
                },
            }
            found = rows(self._request(TIC_URL, {"request": json.dumps(query)}, rows)[1])
            if not found:
                return ""
            x = found[0]
            position = [x.get("RA_orig"), x.get("Dec_orig")]
            if None in position:
                position = [x.get("ra"), x.get("dec")]
            place = [*position, x.get("Tmag")]
            return "" if None in place else json.dumps(place)

        text = self._saved(f"tic/{tic_id}.json", get)
        return tuple(map(float, json.loads(text))) if text else None

    def field(self, tic_id: int, ra: float, dec: float) -> str:
        columns = "source_id,ra,dec,phot_g_mean_mag,external_apparent_grvs"
        circle = f"CIRCLE({ra:.6f},{dec:.6f},{FIELD_ARCSEC / 3600:.6f})"
        query = (
            f"SELECT {columns} FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),{circle})"
        )
        return self._saved(
            f"gaia-dr4/field-{FIELD_ARCSEC}/{tic_id}.csv", lambda: self._table(query, columns)
        )

    def orbits(self, source_id: int) -> str:
        columns = "source_id,period,semi_amplitude_primary"
        query = f"SELECT {columns} FROM gaiadr4.nss_two_body_orbit WHERE source_id={source_id}"
        return self._saved(f"gaia-dr4/orbits/{source_id}.csv", lambda: self._table(query, columns))

    def velocities(self, source_id: int) -> str:
        return self._file("velocities", "EPOCH_PARAMETERS_RVS_SINGLE", "obs_time_rv", source_id)

    def brightness(self, source_id: int) -> str:
        return self._file("brightness", "EPOCH_PHOTOMETRY", "g_obs_time", source_id)

    # How it is fetched

    def _file(self, kind: str, archive_name: str, column: str, source_id: int) -> str:
        """The archive's file of single visits for one star; empty when it has none."""
        form = {
            "RETRIEVAL_TYPE": archive_name,
            "ID": source_id,
            "DATA_STRUCTURE": "DATAMODEL_STANDARD",
            "RELEASE": "Gaia DR4",
            "FORMAT": "csv",
        }

        def check(text: str) -> None:
            if text.strip():
                _need_columns(text, column)

        def get() -> str:
            url = f"{FILES_URL}?{urlencode(form)}"
            # An empty reply normally means "no data", but ask twice in case it was a hiccup.
            return self._request(url, None, check)[1] or self._request(url, None, check)[1]

        return self._saved(f"gaia-dr4/{kind}/{source_id}.csv", get)

    def _table(self, query: str, columns: str) -> str:
        form = {
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": "csv",
            "PHASE": "RUN",
            "QUERY": query,
        }
        job, _ = self._request(TAP_URL, form)
        while True:
            phase = self._request(f"{job}/phase")[1].strip()
            if phase == "COMPLETED":
                break
            if phase in ("ERROR", "ABORTED"):
                raise ArchiveError(f"the Gaia archive ended the query with {phase}")
            if self._stop.wait(POLL_PAUSE):
                raise ArchiveError("cancelled")
        return self._request(
            f"{job}/results/result", None, lambda text: _need_columns(text, *columns.split(","))
        )[1]

    def _request(
        self,
        url: str,
        form: dict | None = None,
        check: Callable[[str], object] = lambda text: None,
    ) -> tuple[str, str]:
        """Final URL and text of a reply that passes `check` (ValueError or KeyError if not)."""
        data = urlencode(form).encode() if form else None
        problem = ""
        for i in range(TRIES):
            if i and self._stop.wait(RETRY_PAUSE * i):
                raise ArchiveError("cancelled")
            try:
                request = Request(url, data=data, headers={"User-Agent": CLIENT_NAME})
                with urlopen(request, timeout=REQUEST_TIMEOUT) as r:
                    text = r.read().decode()
                    final_url = r.geturl()
                check(text)
                return final_url, text
            except HTTPError as e:
                problem = f"HTTP {e.code}"
                if e.code < 500 and e.code not in (408, 429):
                    detail = e.read()[:300].decode(errors="replace")
                    raise ArchiveError(f"request refused, {problem}: {detail}") from e
            except (OSError, HTTPException, ValueError, KeyError, TypeError) as e:
                problem = f"{type(e).__name__}: {e}"
        raise ArchiveError(f"no usable reply after {TRIES} tries ({problem})")

    def _saved(self, name: str, get: Callable[[], str]) -> str:
        """The saved reply, or a new one that is then saved. Empty replies are never saved."""
        if self._cache is None:
            return get()
        path = self._cache / name
        try:
            return path.read_text()
        except FileNotFoundError:
            pass
        text = get()
        if text.strip():
            path.parent.mkdir(parents=True, exist_ok=True)
            # Write aside and swap in, so nobody ever reads half a file.
            with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False) as f:
                f.write(text)
            os.replace(f.name, path)
        return text


def _need_columns(text: str, *columns: str) -> None:
    header = text.partition("\n")[0].strip().split(",")
    if not set(columns) <= set(header):
        raise ValueError(f"not the expected table, it starts with {text[:80]!r}")
