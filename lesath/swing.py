"""Check B: does the star's speed swing in step with the dips, too strongly for a planet?

A companion crossing in front of the star at time t0 forces the speed to follow
-K sin(2 pi (t - t0) / P) with K above zero, so the dips fix the phase and only K is free. A second
fit also allows elongated orbits. The period may move a little, because the clock is stretched over
years. Shuffled visits show how often chance alone looks as good.

The order of the random draws is part of the rules: changing it changes the numbers.
"""

import zlib

import numpy as np

from lesath import rules
from lesath.types import Answer, Candidate, CheckResult, Velocities

_ECCENTRICITIES = np.arange(0.1, 0.71, 0.1)
_ANGLES = np.arange(12) * 2 * np.pi / 12


def check(candidate: Candidate, velocities: Velocities, star: str) -> CheckResult:
    n = len(velocities.bjd)
    if n < rules.MIN_VELOCITY_VISITS:
        reason = f"only {n} usable Gaia speeds, {rules.MIN_VELOCITY_VISITS} are needed"
        return CheckResult(Answer.NOT_ENOUGH_DATA, reason, {"visits": n})
    limit = rules.min_companion_swing(candidate.period_days)
    rng = np.random.default_rng(zlib.crc32(star.encode()))
    r = {"visits": n, "planet_limit_km_s": limit}
    r |= _round_orbit(velocities, candidate, rng)
    r |= _elongated_orbit(velocities, candidate, rng)
    round_warns = (
        r["swing_km_s"] >= limit
        and r["significance"] >= rules.ROUND_MIN_SIGNIFICANCE
        and r["chance"] <= rules.ROUND_MAX_CHANCE
    )
    elongated_warns = (
        r["elongated_swing_km_s"] >= limit
        and r["elongated_significance"] >= rules.ELONGATED_MIN_SIGNIFICANCE
        and r["elongated_chance"] <= rules.ELONGATED_MAX_CHANCE
        and r["elongated_margin"] >= rules.ELONGATED_MIN_MARGIN
    )
    if round_warns or elongated_warns:
        reason = "the star swings in step with the dips, too strongly for a planet"
        return CheckResult(Answer.WARNING, reason, r)
    reason = "no swing in step with the dips that is too strong for a planet"
    return CheckResult(Answer.NOTHING_FOUND, reason, r)


def _periods(t, period, t0, step, most):
    """Periods to try: close enough together that no visit moves by more than `step` of an orbit."""
    window = rules.SWING_PERIOD_WINDOW
    span = max(np.abs(t - t0).max(), 1)
    n = int(min(most, max(3, 2 * np.ceil(period * window * span / period**2 / step) + 1)))
    return period * (1 + np.linspace(-window, window, n))


def _best_fit(shapes, v, e):
    """Fit v = constant + K * shape for each shape, and keep the best one with K above zero.

    Returns the drop in chi-square from a constant speed, K, its error, the index of the shape and
    the chi-square of a constant speed.
    """
    w = 1 / e**2
    y = v - (w * v).sum() / w.sum()
    centred = shapes - (shapes * w).sum(1, keepdims=True) / w.sum()
    a = (w * centred**2).sum(1)
    b = (centred * (w * y)).sum(1)
    k = b / np.maximum(a, 1e-12)
    drop = np.where(k > 0, k * b, 0)
    j = int(drop.argmax())
    return drop[j], k[j], 1 / np.sqrt(a[j]), j, (w * y**2).sum()


def _shuffled_drops(shapes, v, e, rng):
    drops = []
    for _ in range(rules.SWING_SHUFFLES):
        i = rng.permutation(len(v))
        drops.append(_best_fit(shapes, v[i], e[i])[0])
    return np.array(drops)


def _chance(drops, drop):
    return float((1 + (drops >= drop).sum()) / (rules.SWING_SHUFFLES + 1))


def _error_scale(total, drop, visits, parameters):
    """Stretch the errors when the fit leaves more scatter than they allow."""
    return max(1, np.sqrt(max(total - drop, 0) / max(visits - parameters, 1)))


def _round_orbit(velocities, candidate, rng):
    t, v, e = velocities.bjd, velocities.km_s, velocities.error
    periods = _periods(t, candidate.period_days, candidate.t0, 0.04, 801)
    shapes = -np.sin(2 * np.pi * (t[None] - candidate.t0) / periods[:, None])
    drop, k, k_error, _, total = _best_fit(shapes, v, e)
    k_error *= _error_scale(total, drop, len(t), 3)
    return {
        "swing_km_s": float(k),
        "swing_error_km_s": float(k_error),
        "significance": float(k / k_error),
        "chance": _chance(_shuffled_drops(shapes, v, e, rng), drop),
    }


def _elongated_orbit(velocities, candidate, rng):
    t, v, e = velocities.bjd, velocities.km_s, velocities.error
    periods = _periods(t, candidate.period_days, candidate.t0, 0.06, 61)
    orbits = [(p, 0.0, 0.0) for p in periods]
    orbits += [(p, ecc, w) for p in periods for ecc in _ECCENTRICITIES for w in _ANGLES]
    shapes = np.array([_orbit_shape(t, candidate.t0, *o) for o in orbits])
    drop, k, k_error, j, total = _best_fit(shapes, v, e)
    k_error *= _error_scale(total, drop, len(t), 5)
    drops = _shuffled_drops(shapes, v, e, rng)
    return {
        "elongated_swing_km_s": float(k),
        "elongated_significance": float(k / k_error),
        "elongated_eccentricity": float(orbits[j][1]),
        "elongated_chance": _chance(drops, drop),
        "elongated_margin": float((drop / total) / max(np.quantile(drops / total, 0.99), 1e-6)),
    }


def _orbit_shape(t, t0, period, ecc, w):
    """Speed curve, for K = 1, of an orbit with eccentricity `ecc` that crosses the star at t0."""
    f0 = np.pi / 2 - w  # angle along the orbit at the crossing
    e0 = 2 * np.arctan2(np.sqrt(1 - ecc) * np.sin(f0 / 2), np.sqrt(1 + ecc) * np.cos(f0 / 2))
    m0 = e0 - ecc * np.sin(e0)
    m = np.mod(m0 + 2 * np.pi * (t - t0) / period + np.pi, 2 * np.pi) - np.pi
    big_e = m + ecc * np.sin(m)
    for _ in range(12):  # Newton steps for Kepler's equation
        big_e = big_e - (big_e - ecc * np.sin(big_e) - m) / (1 - ecc * np.cos(big_e))
    f = 2 * np.arctan2(np.sqrt(1 + ecc) * np.sin(big_e / 2), np.sqrt(1 - ecc) * np.cos(big_e / 2))
    return np.cos(f + w) + ecc * np.cos(w)
