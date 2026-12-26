"""Check C: does a nearby star dim at the moments of the dips, by enough to fake them?"""

from collections.abc import Iterable, Mapping

import numpy as np

from lesath import rules
from lesath.types import Answer, Candidate, CheckResult, LightCurve, Neighbour


def needed_dimming(depth: float, delta_mag: float) -> float:
    """Fraction of its own light the neighbour must lose to cause a dip this deep in the blend."""
    return depth * (1 + 10 ** (0.4 * delta_mag))


def check(
    candidate: Candidate,
    neighbours: Iterable[Neighbour],
    light_curves: Mapping[int, LightCurve],
) -> CheckResult:
    if candidate.depth is None or candidate.duration_hours is None:
        return CheckResult(Answer.NOT_ENOUGH_DATA, "the depth or duration of the dip is unknown")
    suspects = [(n, needed_dimming(candidate.depth, n.delta_mag)) for n in neighbours]
    suspects = [(n, need) for n, need in suspects if need < 1]
    if not suspects:
        reason = "no neighbour is bright enough to fake the dip"
        return CheckResult(Answer.NOTHING_FOUND, reason, {"neighbours_checked": 0})

    seen = []
    for n, need in suspects:
        if n.source_id not in light_curves:
            continue
        m = _measure(candidate, light_curves[n.source_id])
        if m is not None:
            m |= {
                "gaia_source_id": str(n.source_id),
                "distance_arcsec": n.sep_arcsec,
                "needed_dimming": need,
            }
            seen.append(m)
    count = {"neighbours_able": len(suspects), "neighbours_checked": len(seen)}

    guilty = [
        m
        for m in seen
        if m["significance"] >= rules.DIM_MIN_SIGNIFICANCE
        and rules.DIM_MIN_RATIO <= m["dimming"] / m["needed_dimming"] <= rules.DIM_MAX_RATIO
    ]
    if guilty:
        reason = "a neighbour dims at the moments of the dips, by about enough to fake them"
        return CheckResult(Answer.WARNING, reason, count | _finite(guilty[-1]))
    if not seen:
        reason = "Gaia did not see a possible culprit during a dip"
        return CheckResult(Answer.NOT_ENOUGH_DATA, reason, count)

    limit = rules.MAX_CLOCK_ERROR * candidate.duration_hours
    clock = [m["clock_error_hours"] for m in seen]
    if np.isnan(clock).any():
        reason = "the uncertainty of the dip timing is unknown, so a guilty neighbour may be missed"
        return CheckResult(Answer.NOT_ENOUGH_DATA, reason, count)
    count |= {"clock_error_hours": max(clock), "clock_limit_hours": limit}
    if max(clock) > limit:
        reason = "the dip timing is not exact enough on Gaia's dates to clear the neighbours"
        return CheckResult(Answer.NOT_ENOUGH_DATA, reason, count)
    reason = f"{len(seen)} of {len(suspects)} possible culprits seen during a dip, none dims enough"
    return CheckResult(Answer.NOTHING_FOUND, reason, count)


def _finite(numbers: dict) -> dict:
    return {k: v for k, v in numbers.items() if not (isinstance(v, float) and np.isnan(v))}


def _measure(candidate: Candidate, c: LightCurve) -> dict | None:
    """How much the neighbour dims during the dips, or None if Gaia did not see it well enough."""
    if len(c.bjd) < rules.MIN_BRIGHTNESS_VISITS:
        return None
    period, t0, duration = candidate.period_days, candidate.t0, candidate.duration_hours
    since = c.bjd - t0
    hours = np.abs((since + period / 2) % period - period / 2) * 24
    drift = 24 * rules.CLOCK_DRIFT * np.abs(since)
    inside = hours < np.maximum(duration * rules.DIP_CORE - drift, duration * rules.DIP_CORE_FLOOR)
    outside = hours > duration * 0.5 + drift + rules.OUT_OF_DIP_MARGIN_HOURS
    if inside.sum() < rules.MIN_VISITS_IN_DIP or outside.sum() < rules.MIN_VISITS_OUT_OF_DIP:
        return None
    normal = np.median(c.flux[outside])
    scatter = 1.4826 * np.median(np.abs(c.flux[outside] - normal))
    noise = max(scatter, np.median(c.flux_error))
    dimming = normal - c.flux[inside].mean()
    return {
        "dimming": float(dimming),
        "significance": float(dimming / (noise / np.sqrt(inside.sum()))),
        "visits_in_dip": int(inside.sum()),
        "clock_error_hours": _clock_error_hours(candidate, since[inside]),
    }


def _clock_error_hours(candidate: Candidate, since: np.ndarray) -> float:
    """Expected timing error on the worst of these visits; NaN when an uncertainty is unknown."""
    if candidate.period_error is None or candidate.t0_error is None:
        return float("nan")
    drift = since / candidate.period_days * candidate.period_error
    return float(np.hypot(candidate.t0_error, drift).max() * 24)
