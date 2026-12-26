import numpy as np

from lesath import swing
from lesath.types import Answer, Candidate, Velocities

PERIOD, T0 = 5.0, 2459000.0
CANDIDATE = Candidate(period_days=PERIOD, t0=T0, duration_hours=3.0, depth=0.01)


def visits(k, n=30, phase=0.0, error=0.5):
    rng = np.random.default_rng(1)
    t = np.sort(rng.uniform(2456900, 2458900, n))
    v = 7.0 - k * np.sin(2 * np.pi * ((t - T0) / PERIOD + phase)) + rng.normal(0, error, n)
    return Velocities(t, v, np.full(n, error))


def test_warns_on_a_strong_swing_in_step_with_the_dips():
    r = swing.check(CANDIDATE, visits(20.0), "TIC1")
    assert r.answer is Answer.WARNING
    assert abs(r.numbers["swing_km_s"] - 20) < 1


def test_a_steady_star_is_nothing_found():
    assert swing.check(CANDIDATE, visits(0.0), "TIC1").answer is Answer.NOTHING_FOUND


def test_a_planet_sized_swing_does_not_warn():
    assert swing.check(CANDIDATE, visits(0.5, error=0.02), "TIC1").answer is Answer.NOTHING_FOUND


def test_eleven_visits_are_too_few_and_twelve_are_enough():
    few = swing.check(CANDIDATE, visits(20.0, n=11), "TIC1")
    assert few.answer is Answer.NOT_ENOUGH_DATA
    assert few.numbers["visits"] == 11
    enough = swing.check(CANDIDATE, visits(20.0, n=12), "TIC1")
    assert enough.answer is not Answer.NOT_ENOUGH_DATA


def test_same_star_name_gives_the_same_numbers():
    v = visits(2.0)
    first = swing.check(CANDIDATE, v, "TIC1").numbers
    assert swing.check(CANDIDATE, v, "TIC1").numbers == first
    assert swing.check(CANDIDATE, v, "TIC2").numbers != first
