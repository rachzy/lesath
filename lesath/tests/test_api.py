from dataclasses import replace

import numpy as np
import pytest

from lesath.api import (
    RULES_VERSION,
    Answer,
    Candidate,
    GaiaSource,
    LightCurve,
    Neighbour,
    Orbit,
    StarData,
    Velocities,
    check_data,
)

T0 = 2458000.0
CANDIDATE = Candidate(
    period_days=5.0, t0=T0, duration_hours=4.0, depth=0.01, period_error=1e-7, t0_error=1e-3
)
NO_VISITS = Velocities(np.array([]), np.array([]), np.array([]))
BARE = StarData("TIC1", GaiaSource(9, 1.0, 1.0, 11.0, 10.0), velocities=NO_VISITS)


def steady_velocities():
    rng = np.random.default_rng(1)
    t = rng.uniform(T0 - 900, T0 + 900, 20)
    return Velocities(t, rng.normal(0, 0.5, 20), np.full(20, 0.5))


def only(data, candidate=CANDIDATE):
    return check_data(data, [candidate]).candidates[0]


def test_one_warning_is_enough():
    r = only(replace(BARE, orbits=(Orbit(5.0, 30.0),)))
    assert r.answer is Answer.WARNING
    assert r.orbit.answer is Answer.WARNING
    assert r.swing.answer is Answer.NOT_ENOUGH_DATA


def test_nothing_found_needs_check_b_or_c_to_have_looked():
    near = (Neighbour(1, 20.0, 2.5),)
    blind_c = replace(BARE, neighbours=near)
    r = only(blind_c)
    assert r.orbit.answer is Answer.NOTHING_FOUND
    assert r.answer is Answer.NOT_ENOUGH_DATA
    assert only(replace(blind_c, velocities=steady_velocities())).answer is Answer.NOTHING_FOUND
    assert only(BARE).answer is Answer.NOTHING_FOUND  # C: nobody nearby could fake the dip


def test_unknown_target_answers_not_enough_data_everywhere():
    r = only(StarData("TIC1", None, target_problem="no Gaia star matches"))
    assert {r.answer, r.orbit.answer, r.swing.answer, r.neighbour.answer} == {
        Answer.NOT_ENOUGH_DATA
    }
    assert r.neighbour.reason == "no Gaia star matches"


def test_too_faint_for_speeds_is_said():
    faint = replace(BARE, target=GaiaSource(9, 1.0, 1.0, 15.0, 14.1))
    assert "too faint" in only(faint).swing.reason


def test_result_carries_the_star_and_the_rules_version():
    r = check_data(BARE, [CANDIDATE, CANDIDATE])
    assert (r.star, r.gaia_source_id, r.rules_version) == ("TIC1", 9, RULES_VERSION)
    assert len(r.candidates) == 2


@pytest.mark.parametrize(
    "bad",
    [{"period_days": 0.0}, {"period_days": float("nan")}, {"t0": 1325.3}, {"t0": float("nan")}],
)
def test_impossible_candidates_are_refused(bad):
    with pytest.raises(ValueError):
        replace(CANDIDATE, **bad)


@pytest.mark.parametrize("name", ["duration_hours", "depth", "period_error", "t0_error"])
@pytest.mark.parametrize("value", [float("nan"), -1.0])
def test_unusable_optional_values_become_unknown(name, value):
    assert getattr(replace(CANDIDATE, **{name: value}), name) is None


def test_light_curves_reach_check_c():
    t = np.concatenate([T0 + 5.0 * np.arange(-30, 0) + 2.0, [T0]])
    f = np.where(np.arange(31) == 30, 0.89, 1.0)
    data = replace(
        BARE,
        neighbours=(Neighbour(1, 20.0, 2.5),),
        light_curves={1: LightCurve(t, f, np.full(31, 0.002))},
    )
    assert only(data).neighbour.answer is Answer.WARNING
