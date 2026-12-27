"""Fetches what the checks need: the target's place and brightness from the TIC, the rest from Gaia.

Requests carry only star ids, positions and a generic client name. Both catalogues are fixed
releases, so saved replies never expire.
"""

import json
import math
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
from lesath.tables import (
    check_brightness,
    check_field,
    check_orbits,
    check_velocities,
    count_rows,
    read_brightness,
    read_count,
    read_field,
    read_flags,
    read_orbits,
    read_velocities,
)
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
            return StarData(
                star, None, "the TIC catalogue has no usable position or brightness for it"
            )
        ra, dec, tess_mag = place

        text = s.wait({"f": s.start(s.field, tic_id, ra, dec)}, "Finding the star in Gaia")["f"]
        field = read_field(text)
        target, problem = find_target(ra, dec, tess_mag, field)
        if target is None:
            return StarData(star, None, problem)

        near = neighbours_of(target, ra, dec, field)
        bright = target.grvs_mag <= rules.MAX_VELOCITY_GRVS
        suspects = [n.source_id for n in near if _could_fake_any(n, candidates)]
        jobs = {"orbits": s.start(s.orbits, target.source_id)}
        available = {}
        if bright or suspects:
            ids = [target.source_id, *(n.source_id for n in near)]
            flags = s.wait({"f": s.start(s.flags, ids)}, "Asking which files Gaia has")["f"]
            available = read_flags(flags, ids)
        if bright and available[target.source_id].velocities:
            jobs["velocities"] = s.start(s.velocities, target.source_id)
        for i in suspects:
            if available[i].brightness:
                jobs[i] = s.start(s.brightness, i)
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


def _position_2015(x: dict) -> tuple[float | None, float | None]:
    """Right ascension and declination from a row of the TIC, for 2015.5 like Gaia's.

    The original position is for 2015.5 for nearly all stars. The main one is for the year 2000,
    which puts fast-moving stars up to 25 arcsec off, so it needs the star's drift since then.
    """
    ra, dec = x["RA_orig"], x["Dec_orig"]
    if None not in (ra, dec):
        return ra, dec
    ra, dec, drift_ra, drift_dec = (x[c] for c in ("ra", "dec", "pmRA", "pmDEC"))
    if None in (ra, dec, drift_ra, drift_dec):
        return None, None
    degrees = 15.5 / 3.6e6  # 15.5 years of drift, from milliarcseconds
    ra = (ra + drift_ra * degrees / math.cos(math.radians(dec))) % 360
    dec += drift_dec * degrees
    if abs(dec) > 90:  # over the pole, too rare to work out
        return None, None
    return ra, dec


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

        None when the catalogue does not have all three for the year Gaia saw the star.
        """

        def usable(ra, dec, tess_mag) -> tuple[float, float, float]:
            ra, dec, tess_mag = float(ra), float(dec), float(tess_mag)
            if not (0 <= ra <= 360 and -90 <= dec <= 90 and math.isfinite(tess_mag)):
                raise ValueError(f"not a usable place: {ra}, {dec}, {tess_mag}")
            return ra, dec, tess_mag

        def place(reply: str) -> tuple[float, float, float] | None:
            reply = json.loads(reply)
            if reply["status"] != "COMPLETE":
                raise ValueError(f"status {reply['status']}")
            if any(str(x["ID"]) != str(tic_id) for x in reply["data"]):
                raise ValueError("the reply is about another star")
            if not reply["data"]:
                return None
            x = reply["data"][0]
            found = (*_position_2015(x), x["Tmag"])
            return None if None in found else usable(*found)

        def get() -> str:
            query = {
                "service": "Mast.Catalogs.Filtered.Tic",
                "format": "json",
                "params": {
                    "columns": "*",
                    "filters": [{"paramName": "ID", "values": [str(tic_id)]}],
                },
            }
            found = place(self._request(TIC_URL, {"request": json.dumps(query)}, place)[1])
            return json.dumps({"ID": tic_id, "place": found}) if found else ""

        def read(saved: str) -> tuple[float, float, float]:
            saved = json.loads(saved)
            if saved["ID"] != tic_id:
                raise ValueError("saved for another star")
            return usable(*saved["place"])

        text = self._saved(f"tic/{tic_id}.json", get, read)
        return read(text) if text else None

    def field(self, tic_id: int, ra: float, dec: float) -> str:
        place = f"{ra:.6f},{dec:.6f}"
        circle = f"CIRCLE({place},{FIELD_ARCSEC / 3600:.6f})"
        return self._counted_table(
            f"gaia-dr4/field-{FIELD_ARCSEC}/{tic_id}_{place}",  # a field of another place is no use
            "source_id,ra,dec,phot_g_mean_mag,external_apparent_grvs",
            f"gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),{circle})",
            lambda text: check_field(text, ra, dec, FIELD_ARCSEC + 1),  # the archive rounds a bit
        )

    def orbits(self, source_id: int) -> str:
        return self._counted_table(
            f"gaia-dr4/orbits/{source_id}",
            "source_id,period,semi_amplitude_primary",
            f"gaiadr4.nss_two_body_orbit WHERE source_id={source_id}",
            lambda text: check_orbits(text, source_id),
        )

    def flags(self, ids: list[int]) -> str:
        """Which files of single visits the archive has for these stars, the target first.

        The two flags are not in gaia_source, and a star may have no row in all_source_flags. The
        join gives every star a row here, so a missing one means a damaged reply.
        """
        query = (
            "SELECT g.source_id,f.source_id AS flagged_id,f.has_epoch_rv,f.has_epoch_photometry,"
            "g.fraction_double_lined"
            " FROM gaiadr4.gaia_source AS g"
            " LEFT JOIN gaiadr4.all_source_flags AS f ON f.source_id=g.source_id"
            f" WHERE g.source_id IN ({','.join(map(str, ids))})"
        )

        def check(text: str) -> None:
            read_flags(text, ids)

        return self._saved(
            f"gaia-dr4/flags/{ids[0]}.csv", lambda: self._result(self._job(query), check), check
        )

    def velocities(self, source_id: int) -> str:
        return self._file("velocities", "EPOCH_PARAMETERS_RVS_SINGLE", check_velocities, source_id)

    def brightness(self, source_id: int) -> str:
        return self._file("brightness", "EPOCH_PHOTOMETRY", check_brightness, source_id)

    # How it is fetched

    def _file(
        self, kind: str, archive_name: str, check: Callable[[str, int], None], source_id: int
    ) -> str:
        """The archive's file of single visits for a star that has one, so empty is a failure."""
        form = {
            "RETRIEVAL_TYPE": archive_name,
            "ID": source_id,
            "DATA_STRUCTURE": "DATAMODEL_STANDARD",
            "RELEASE": "Gaia DR4",
            "FORMAT": "csv",
        }
        url = f"{FILES_URL}?{urlencode(form)}"

        def complete(text: str) -> None:
            check(text, source_id)

        return self._saved(
            f"gaia-dr4/{kind}/{source_id}.csv",
            lambda: self._request(url, None, complete)[1],
            complete,
        )

    def _counted_table(
        self, name: str, columns: str, source: str, check: Callable[[str], None]
    ) -> str:
        """A table with as many rows as the archive counts.

        A table that lost its last rows looks complete, and one without rows can be a true answer.
        """
        count_query = f"SELECT COUNT(*) AS n FROM {source}"
        text = self._load(f"{name}.csv", check)
        if text is not None:
            # Files saved before counts were asked for have none yet.
            count = self._saved(
                f"{name}.count",
                lambda: self._result(self._job(count_query), read_count),
                read_count,
            )
            if count_rows(text) == read_count(count):
                return text

        def complete(text: str) -> None:
            check(text)
            if count_rows(text) != read_count(count):
                raise ValueError(f"{count_rows(text)} rows instead of {read_count(count)}")

        jobs = self._job(count_query), self._job(f"SELECT {columns} FROM {source}")
        count = self._result(jobs[0], read_count)
        text = self._result(jobs[1], complete)
        self._save(f"{name}.count", count)
        self._save(f"{name}.csv", text)
        return text

    def _job(self, query: str) -> str:
        """Start a table query and return the job's address."""
        form = {
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": "csv",
            "PHASE": "RUN",
            "QUERY": query,
        }
        return self._request(TAP_URL, form)[0]

    def _result(self, job: str, check: Callable[[str], object]) -> str:
        while True:
            phase = self._request(f"{job}/phase")[1].strip()
            if phase == "COMPLETED":
                break
            if phase in ("ERROR", "ABORTED"):
                raise ArchiveError(f"the Gaia archive ended the query with {phase}")
            if self._stop.wait(POLL_PAUSE):
                raise ArchiveError("cancelled")
        return self._request(f"{job}/results/result", None, check)[1]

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

    def _saved(self, name: str, get: Callable[[], str], check: Callable[[str], object]) -> str:
        """The saved reply if it passes `check`, or a new one, saved unless it is empty."""
        text = self._load(name, check)
        if text is None:
            text = get()
            if text.strip():
                self._save(name, text)
        return text

    def _load(self, name: str, check: Callable[[str], object]) -> str | None:
        if self._cache is None:
            return None
        try:
            text = (self._cache / name).read_text()
            check(text)
        except (FileNotFoundError, ValueError, KeyError, TypeError):
            return None
        return text

    def _save(self, name: str, text: str) -> None:
        if self._cache is None:
            return
        path = self._cache / name
        path.parent.mkdir(parents=True, exist_ok=True)
        # Write aside and swap in, so nobody ever reads half a file.
        with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False) as f:
            f.write(text)
        os.replace(f.name, path)
