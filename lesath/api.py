"""The only module other projects should import.

`check_star` fetches a star from the archives and checks it. `check_data` runs the same checks on
Gaia data that is already at hand and uses no network.
"""

from collections.abc import Iterable
from pathlib import Path

from lesath import gaia, neighbour, orbit, rules, swing
from lesath.gaia import ArchiveError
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
    ProgressCallback,
    ProgressEvent,
    StarData,
    StarResult,
    Velocities,
)

__all__ = [
    "GAIA_RELEASE",
    "RULES_VERSION",
    "Answer",
    "ArchiveError",
    "Candidate",
    "CandidateResult",
    "CheckResult",
    "GaiaSource",
    "LightCurve",
    "Neighbour",
    "Orbit",
    "ProgressCallback",
    "ProgressEvent",
    "StarData",
    "StarResult",
    "Velocities",
    "check_data",
    "check_star",
]


def check_star(
    tic_id: int,
    candidates: Iterable[Candidate],
    *,
    cache_dir: Path | str | None = None,
    progress: ProgressCallback | None = None,
) -> StarResult:
    """Fetch one star from the TIC and Gaia archives and run the three checks on its candidates.

    Takes a minute or two unless the star is in `cache_dir`. `progress` is called from this thread,
    at least every few seconds while downloading, and may raise to cancel.

    Raises ArchiveError when an archive does not answer. That is an error to retry, never a result.
    """
    candidates = tuple(candidates)
    data = gaia.fetch(tic_id, candidates, cache_dir, progress)
    if progress is not None:
        progress(ProgressEvent("checking", "Checking the candidates"))
    result = check_data(data, candidates)
    if progress is not None:
        progress(ProgressEvent("done", f"Checked {len(candidates)} candidate(s)"))
    return result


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
