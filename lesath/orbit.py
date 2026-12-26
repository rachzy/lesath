"""Check A: does Gaia list an orbit with the candidate's period and a swing too strong for a planet?

The period may also be twice or half the candidate's, since a dip search can lock onto either.
"""

from collections.abc import Iterable

from lesath import rules
from lesath.types import Answer, Candidate, CheckResult, Orbit


def check(candidate: Candidate, orbits: Iterable[Orbit]) -> CheckResult:
    limit = rules.min_companion_swing(candidate.period_days)
    matches = [
        o
        for o in orbits
        if any(
            abs(o.period_days / (candidate.period_days * m) - 1) < rules.ORBIT_PERIOD_TOLERANCE
            for m in rules.ORBIT_PERIOD_MULTIPLES
        )
    ]
    if not matches:
        return CheckResult(Answer.NOTHING_FOUND, "Gaia lists no orbit with this period")
    best = max(matches, key=lambda o: o.swing_km_s)
    numbers = {
        "orbit_period_days": best.period_days,
        "swing_km_s": best.swing_km_s,
        "planet_limit_km_s": limit,
    }
    if best.swing_km_s >= limit:
        reason = "Gaia lists an orbit with this period, and the swing is too strong for a planet"
        return CheckResult(Answer.WARNING, reason, numbers)
    reason = "Gaia lists an orbit with this period, but the swing is weak enough for a planet"
    return CheckResult(Answer.NOTHING_FOUND, reason, numbers)
