"""The only module other projects should import.

`check_data` runs the three checks on Gaia data that is already at hand and uses no network.
"""

from collections.abc import Iterable

from lesath import neighbour, orbit, rules, swing
from lesath.rules import GAIA_RELEASE, RULES_VERSION
from lesath.types import (
    Answer,
    Candidate,
    CandidateResult,
    CheckResult,
    GaiaSource,
    LightCurve,
    Neighbour,
    Orbit,
    StarData,
    StarResult,
    Velocities,
)

__all__ = [
    "GAIA_RELEASE",
    "RULES_VERSION",
    "Answer",
    "Candidate",
    "CandidateResult",
    "CheckResult",
    "GaiaSource",
    "LightCurve",
    "Neighbour",
    "Orbit",
    "StarData",
    "StarResult",
    "Velocities",
    "check_data",
]


def check_data(data: StarData, candidates: Iterable[Candidate]) -> StarResult:
    """Run the three checks on each candidate of one star."""
    return StarResult(
        star=data.star,
        gaia_source_id=data.target.source_id if data.target else None,
        gaia_release=GAIA_RELEASE,
        rules_version=RULES_VERSION,
        candidates=tuple(_check_candidate(data, c) for c in candidates),
    )


def _check_candidate(data: StarData, candidate: Candidate) -> CandidateResult:
    if data.target is None:
        unknown = CheckResult(Answer.NOT_ENOUGH_DATA, data.target_problem)
        return CandidateResult(candidate, Answer.NOT_ENOUGH_DATA, unknown, unknown, unknown)
    a = orbit.check(candidate, data.orbits)
    b = _check_swing(data, candidate)
    c = neighbour.check(candidate, data.neighbours, data.light_curves)
    return CandidateResult(candidate, _overall(a, b, c), a, b, c)


def _check_swing(data: StarData, candidate: Candidate) -> CheckResult:
    if data.velocities is None or len(data.velocities.bjd) == 0:
        bright = data.target.grvs_mag <= rules.MAX_VELOCITY_GRVS
        reason = "Gaia has no speeds for this star"
        if not bright:
            reason = "the star is too faint for Gaia to measure its speed"
        return CheckResult(Answer.NOT_ENOUGH_DATA, reason, {"visits": 0})
    return swing.check(candidate, data.velocities, data.star)


def _overall(a: CheckResult, b: CheckResult, c: CheckResult) -> Answer:
    """Check A alone cannot say "nothing found": most stars have no listed orbit."""
    if Answer.WARNING in (a.answer, b.answer, c.answer):
        return Answer.WARNING
    if Answer.NOTHING_FOUND in (b.answer, c.answer):
        return Answer.NOTHING_FOUND
    return Answer.NOT_ENOUGH_DATA
