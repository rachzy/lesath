from dataclasses import replace

import numpy as np
import pytest

from lesath import neighbour
from lesath.types import Answer, Candidate, LightCurve, Neighbour

T0 = 2458000.0
EXACT = Candidate(
    period_days=5.0, t0=T0, duration_hours=4.0, depth=0.01, period_error=1e-7, t0_error=1e-3
)
# 2.5 mag fainter: the neighbour must dim by 0.01 * (1 + 10) = 11%
NEAR = Neighbour(1, 20.0, 2.5)


def light_curve(dip, in_dip=2):
    """30 visits far from any dip, then `in_dip` visits in the middle of one."""
    t = np.concatenate([T0 + 5.0 * np.arange(-30, 0) + 2.0, T0 + 5.0 * np.arange(in_dip)])
    f = 1 + 0.002 * np.where(np.arange(len(t)) % 2, 1, -1)
    f[30:] = 1 - dip
    return LightCurve(t, f, np.full(len(t), 0.002))


def test_warns_when_a_neighbour_dims_by_the_right_amount():
    r = neighbour.check(EXACT, [NEAR], {1: light_curve(0.11)})
    assert r.answer is Answer.WARNING
    assert r.numbers["gaia_source_id"] == "1"
    assert r.numbers["needed_dimming"] == pytest.approx(0.11)


@pytest.mark.parametrize("dip", [0.0, 0.03, 0.25])
def test_the_wrong_amount_of_dimming_does_not_warn(dip):
    r = neighbour.check(EXACT, [NEAR], {1: light_curve(dip)})
    assert r.answer is Answer.NOTHING_FOUND


@pytest.mark.parametrize(
    "errors",
    [
        {"period_error": None},
        {"t0_error": None},
        {"t0_error": 0.0084},  # 0.0504 of the dip duration
    ],
)
def test_an_inexact_clock_turns_nothing_found_into_not_enough_data(errors):
    r = neighbour.check(replace(EXACT, **errors), [NEAR], {1: light_curve(0.0)})
    assert r.answer is Answer.NOT_ENOUGH_DATA
    assert "timing" in r.reason


def test_a_clock_just_inside_the_limit_can_clear_the_neighbours():
    exact = replace(EXACT, period_error=0.0, t0_error=0.0083)  # 0.0498 of the dip duration
    r = neighbour.check(exact, [NEAR], {1: light_curve(0.0)})
    assert r.answer is Answer.NOTHING_FOUND


def test_period_error_adds_up_over_the_years():
    late = replace(EXACT, t0=T0 + 2000 * 5.0, period_error=2e-5)  # 0.04 d after 2000 periods
    r = neighbour.check(late, [NEAR], {1: light_curve(0.0)})
    assert r.answer is Answer.NOT_ENOUGH_DATA
    assert r.numbers["clock_error_hours"] == pytest.approx(0.96, rel=0.01)


def test_a_guilty_neighbour_warns_whatever_the_clock():
    vague = replace(EXACT, period_error=None, t0_error=None)
    assert neighbour.check(vague, [NEAR], {1: light_curve(0.11)}).answer is Answer.WARNING


def test_no_neighbour_bright_enough_is_nothing_found():
    r = neighbour.check(EXACT, [Neighbour(1, 20.0, 6.0)], {})
    assert r.answer is Answer.NOTHING_FOUND
    assert "bright enough" in r.reason


def test_no_visit_during_a_dip_is_not_enough_data():
    r = neighbour.check(EXACT, [NEAR], {1: light_curve(0.0, in_dip=0)})
    assert r.answer is Answer.NOT_ENOUGH_DATA


def test_missing_light_curve_is_not_enough_data():
    assert neighbour.check(EXACT, [NEAR], {}).answer is Answer.NOT_ENOUGH_DATA


@pytest.mark.parametrize("missing", ["depth", "duration_hours"])
def test_unknown_dip_shape_is_not_enough_data(missing):
    r = neighbour.check(replace(EXACT, **{missing: None}), [NEAR], {1: light_curve(0.11)})
    assert r.answer is Answer.NOT_ENOUGH_DATA
