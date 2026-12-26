"""Turns the archive's CSV text into the types the checks use. No network."""

from io import StringIO

import numpy as np
import pandas as pd

from lesath import rules
from lesath.types import GaiaSource, LightCurve, Orbit, Velocities

GAIA_EPOCH_BJD = 2455197.5  # Gaia counts days from here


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
