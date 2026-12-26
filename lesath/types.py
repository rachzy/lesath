"""What goes into the checks and what comes out."""

import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from enum import StrEnum

import numpy as np


class Answer(StrEnum):
    WARNING = "warning"
    NOTHING_FOUND = "nothing found"  # never evidence for a planet
    NOT_ENOUGH_DATA = "not enough data"


@dataclass(frozen=True)
class Candidate:
    """One planet candidate. Unusable optional values (missing, NaN, negative) become None."""

    period_days: float
    t0: float  # time of one dip as a full Julian date (BJD); never move it to another dip
    duration_hours: float | None
    depth: float | None  # fraction of the light lost, not percent
    period_error: float | None = None  # days
    t0_error: float | None = None  # days

    def __post_init__(self) -> None:
        if not (math.isfinite(self.period_days) and self.period_days > 0):
            raise ValueError(f"period_days must be positive, got {self.period_days}")
        if not (math.isfinite(self.t0) and self.t0 > 2_400_000):
            raise ValueError(f"t0 must be a full Julian date such as 2458492.78, got {self.t0}")
        for name in ("duration_hours", "depth"):
            v = getattr(self, name)
            if v is not None and not (math.isfinite(v) and v > 0):
                object.__setattr__(self, name, None)
        for name in ("period_error", "t0_error"):
            v = getattr(self, name)
            if v is not None and not (math.isfinite(v) and v >= 0):
                object.__setattr__(self, name, None)


@dataclass(frozen=True)
class GaiaSource:
    """One Gaia star. `source_id` has 19 digits: keep it an integer, or a string in JSON."""

    source_id: int
    ra: float
    dec: float
    g_mag: float
    grvs_mag: float  # brightness in the instrument that measures speeds


@dataclass(frozen=True)
class Neighbour:
    source_id: int
    sep_arcsec: float
    delta_mag: float  # neighbour minus target, so larger means fainter


@dataclass(frozen=True)
class Orbit:
    period_days: float
    swing_km_s: float


@dataclass(frozen=True)
class Velocities:
    """The star's speed along our line of sight on each valid Gaia visit."""

    bjd: np.ndarray
    km_s: np.ndarray
    error: np.ndarray


@dataclass(frozen=True)
class LightCurve:
    """A star's brightness on each Gaia visit, relative to its median."""

    bjd: np.ndarray
    flux: np.ndarray
    flux_error: np.ndarray


@dataclass(frozen=True)
class StarData:
    """All Gaia knows about one star and its neighbours. `star` seeds the shuffles of check B."""

    star: str
    target: GaiaSource | None
    target_problem: str = ""
    orbits: Sequence[Orbit] = ()
    velocities: Velocities | None = None
    neighbours: Sequence[Neighbour] = ()
    light_curves: Mapping[int, LightCurve] = field(default_factory=dict)


@dataclass(frozen=True)
class CheckResult:
    answer: Answer
    reason: str
    numbers: dict[str, float | int | str] = field(default_factory=dict)


@dataclass(frozen=True)
class CandidateResult:
    candidate: Candidate
    answer: Answer
    orbit: CheckResult
    swing: CheckResult
    neighbour: CheckResult


@dataclass(frozen=True)
class StarResult:
    star: str
    gaia_source_id: int | None
    gaia_release: str
    rules_version: str
    candidates: tuple[CandidateResult, ...]


@dataclass(frozen=True)
class ProgressEvent:
    """One step of progress through a check, shaped like Shaula's."""

    stage: str  # downloading, checking or done
    message: str
    fraction: float | None = None  # of the current message, not of the whole check


ProgressCallback = Callable[[ProgressEvent], None]
