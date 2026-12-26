import pytest

from lesath import orbit
from lesath.types import Answer, Candidate, Orbit

PLANET = Candidate(period_days=10.0, t0=2459000.0, duration_hours=3.0, depth=0.01)
STRONG = 20.0


@pytest.mark.parametrize("period", [10.0, 20.0, 5.0, 10.09, 9.91])
def test_warns_on_a_strong_orbit_at_the_period_or_twice_or_half_of_it(period):
    assert orbit.check(PLANET, [Orbit(period, STRONG)]).answer is Answer.WARNING


@pytest.mark.parametrize("period", [10.11, 9.89, 30.0])
def test_other_periods_do_not_count(period):
    assert orbit.check(PLANET, [Orbit(period, STRONG)]).answer is Answer.NOTHING_FOUND


def test_a_swing_a_planet_could_cause_does_not_warn():
    r = orbit.check(PLANET, [Orbit(10.0, 1.0)])
    assert r.answer is Answer.NOTHING_FOUND
    assert "weak enough for a planet" in r.reason


def test_no_orbit_listed_is_nothing_found():
    assert orbit.check(PLANET, []).answer is Answer.NOTHING_FOUND
