"""Finds which Gaia star is the target, and which neighbours could fake its dips."""

from collections.abc import Iterable

import numpy as np

from lesath import rules
from lesath.types import GaiaSource, Neighbour


def separation_arcsec(ra, dec, other_ra, other_dec):
    """Distance on the sky, good for the small distances used here."""
    d_ra = (other_ra - ra + 180) % 360 - 180
    return np.hypot(d_ra * np.cos(np.radians(dec)), other_dec - dec) * 3600


def find_target(
    ra: float, dec: float, tess_mag: float, field: Iterable[GaiaSource]
) -> tuple[GaiaSource | None, str]:
    """The Gaia star at this position with this TESS brightness, or None and the reason."""
    fits = []
    for s in field:
        sep = separation_arcsec(ra, dec, s.ra, s.dec)
        colour = s.g_mag - tess_mag
        if (
            sep < rules.MAX_TARGET_ARCSEC
            and rules.MIN_TARGET_COLOUR <= colour <= rules.MAX_TARGET_COLOUR
        ):
            fits.append((sep + rules.ARCSEC_PER_MAG * abs(colour - rules.USUAL_COLOUR), s))
    fits.sort(key=lambda f: f[0])
    if not fits:
        return None, "no Gaia star matches the target's position and brightness"
    if len(fits) > 1 and fits[1][0] - fits[0][0] < rules.MIN_TARGET_LEAD:
        return None, "two Gaia stars match the target about equally well"
    return fits[0][1], ""


def neighbours_of(
    target: GaiaSource, ra: float, dec: float, field: Iterable[GaiaSource]
) -> tuple[Neighbour, ...]:
    """The brightest neighbours: they need the smallest dimming of their own to fake a dip."""
    near = [
        Neighbour(
            s.source_id,
            float(separation_arcsec(ra, dec, s.ra, s.dec)),
            s.g_mag - target.g_mag,
        )
        for s in field
        if s.source_id != target.source_id and np.isfinite(s.g_mag)
    ]
    near = [n for n in near if n.sep_arcsec <= rules.MAX_NEIGHBOUR_ARCSEC]
    return tuple(sorted(near, key=lambda n: n.delta_mag)[: rules.MAX_NEIGHBOURS])
