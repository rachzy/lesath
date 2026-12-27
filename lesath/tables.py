"""Turns the archive's CSV text into the types the checks use. No network."""

import csv
import math
from io import StringIO
from typing import NamedTuple

import numpy as np
import pandas as pd

from lesath import rules
from lesath.match import separation_arcsec
from lesath.types import GaiaSource, LightCurve, Orbit, Velocities

GAIA_EPOCH_BJD = 2455197.5  # Gaia counts days from here
BLANK = ("", "NaN")


def _read(text: str, columns: list[str]) -> pd.DataFrame:
    """An empty file is the archive's way of saying it has nothing for this star."""
    if not text.strip():
        return pd.DataFrame({c: pd.Series(dtype=float) for c in columns})
    ids = {"source_id": "int64"} if "source_id" in columns else None
    return pd.read_csv(StringIO(text), usecols=columns, dtype=ids)


def read_field(text: str) -> list[GaiaSource]:
    names = ["source_id", "ra", "dec", "phot_g_mean_mag", "external_apparent_grvs"]
    d = _read(text, names)
    return [
        GaiaSource(int(i), *map(float, rest)) for i, *rest in zip(*(d[c].tolist() for c in names))
    ]


def read_orbits(text: str, source_id: int) -> tuple[Orbit, ...]:
    d = _read(text, ["source_id", "period", "semi_amplitude_primary"])
    d = d[d.source_id == source_id].dropna()
    return tuple(Orbit(p, k) for p, k in zip(d.period.tolist(), d.semi_amplitude_primary.tolist()))


def read_velocities(text: str) -> Velocities:
    d = _read(
        text,
        [
            "obs_time_rv",
            "radial_velocity",
            "radial_velocity_error",
            "rv_validity_flag",
            "rv_outlier_condition",
        ],
    )
    d = d[
        d.rv_validity_flag.astype(str).str.lower().eq("true")
        & d.radial_velocity.notna()
        & (d.radial_velocity_error > 0)
        & (d.rv_outlier_condition.fillna(0) < rules.MAX_OUTLIER_CONDITION)
    ]
    return Velocities(
        d.obs_time_rv.to_numpy(float) + GAIA_EPOCH_BJD,
        d.radial_velocity.to_numpy(float),
        d.radial_velocity_error.to_numpy(float),
    )


def read_brightness(text: str) -> LightCurve:
    d = _read(text, ["g_obs_time", "g_flux", "g_flux_error"])
    d = d[d.g_flux.notna() & (d.g_flux_error > 0)]
    flux = d.g_flux.to_numpy(float)
    median = np.median(flux) if len(flux) else 1.0
    return LightCurve(
        d.g_obs_time.to_numpy(float) + GAIA_EPOCH_BJD,
        flux / median,
        d.g_flux_error.to_numpy(float) / median,
    )


# Checks of a file's content. They raise ValueError when it is damaged; the readers above do not.


def check_field(text: str, ra: float, dec: float, arcsec: float) -> None:
    """Every star must be this close to the place asked for."""
    for r in _rows(text, "source_id", "ra", "dec", "phot_g_mean_mag", "external_apparent_grvs"):
        int(r["source_id"])
        _numbers(r, "ra", "dec")
        _numbers_or_blank(r, "phot_g_mean_mag", "external_apparent_grvs")
        if separation_arcsec(ra, dec, float(r["ra"]), float(r["dec"])) > arcsec:
            raise ValueError("the table is about another place on the sky")


def check_orbits(text: str, source_id: int) -> None:
    """Every orbit in the archive has a period (counted 2026-12-26), but many have no amplitude."""
    for r in _rows(text, "source_id", "period", "semi_amplitude_primary", source_id=source_id):
        _numbers(r, "period")
        _numbers_or_blank(r, "semi_amplitude_primary")


def check_velocities(text: str, source_id: int) -> None:
    """Gaia leaves the speed blank only on visits it marks as invalid, and never the time."""
    names = ("radial_velocity", "radial_velocity_error")
    more = ("obs_time_rv", "rv_validity_flag", "rv_outlier_condition")
    rows = _rows(text, "source_id", *names, *more, source_id=source_id)
    _need_rows(rows)
    for r in rows:
        _numbers(r, "obs_time_rv")
        _numbers_or_blank(r, *names, "rv_outlier_condition")
        valid = r["rv_validity_flag"].lower()
        if valid not in ("true", "false"):
            raise ValueError(f"rv_validity_flag is {valid!r}")
        if valid == "true":
            _numbers(r, *names)


def check_brightness(text: str, source_id: int) -> None:
    """Gaia leaves the time, flux and error blank together or not at all."""
    names = ("g_obs_time", "g_flux", "g_flux_error")
    rows = _rows(text, "source_id", *names, source_id=source_id)
    _need_rows(rows)
    for r in rows:
        if not all(r[c] in BLANK for c in names):
            _numbers(r, *names)


class Files(NamedTuple):
    """Which files of single visits the archive has for a star."""

    velocities: bool
    brightness: bool


def read_flags(text: str, ids: list[int]) -> dict[int, Files]:
    """The files of each star in `ids`; ValueError if any star or flag is missing.

    `flagged_id` is blank for a star that has no row in the flag table. Checked on the archive,
    2026-12-26: such a star has no files, and the rows of the others never have a blank flag. The
    velocity flag is only right for stars bright enough to have speeds. It is also set for stars
    seen double on every visit, whose speeds are in another file.
    """
    names = ("has_epoch_rv", "has_epoch_photometry")
    rows = _rows(text, "source_id", "flagged_id", *names, "fraction_double_lined")
    if sorted(r["source_id"] for r in rows) != sorted(map(str, ids)):
        raise ValueError("the flags are not those of the stars asked for")
    out = {}
    for r in rows:
        velocities, brightness = (r[c].lower() for c in names)
        known = {"true", "false"} if r["flagged_id"] else {""}
        if r["flagged_id"] not in ("", r["source_id"]) or not {velocities, brightness} <= known:
            raise ValueError(f"unusable flags {velocities!r} and {brightness!r}")
        _numbers_or_blank(r, "fraction_double_lined")
        double = r["fraction_double_lined"]
        always_double = double not in BLANK and float(double) == 1
        out[int(r["source_id"])] = Files(
            velocities == "true" and not always_double, brightness == "true"
        )
    return out


def count_rows(text: str) -> int:
    return len(_rows(text))


def read_count(text: str) -> int:
    """The answer of a COUNT(*) AS n query."""
    (row,) = _rows(text, "n")
    return int(row["n"])


def _rows(text: str, *columns: str, source_id: int | None = None) -> list[dict[str, str]]:
    """The rows of a complete file that is about one star, if `source_id` is given."""
    try:
        header, *rows = csv.reader(StringIO(text), strict=True)
    except (csv.Error, ValueError):
        header, rows = [], []
    if not set(columns) <= set(header) or not header or len(set(header)) != len(header):
        raise ValueError(f"not the expected table, it starts with {text[:80]!r}")
    if not text.endswith("\n") or any(len(r) != len(header) for r in rows):
        raise ValueError("the table is cut off or has broken rows")
    found = [dict(zip(header, r)) for r in rows]
    if source_id is not None and any(r["source_id"] != str(source_id) for r in found):
        raise ValueError("the table is about another star")
    return found


def _need_rows(rows: list) -> None:
    if not rows:
        raise ValueError("the table is empty")


def _numbers(row: dict[str, str], *columns: str) -> None:
    for c in columns:
        if not math.isfinite(float(row[c] or "nan")):
            raise ValueError(f"{c} is {row[c]!r}")


def _numbers_or_blank(row: dict[str, str], *columns: str) -> None:
    _numbers(row, *(c for c in columns if row[c] not in BLANK))
