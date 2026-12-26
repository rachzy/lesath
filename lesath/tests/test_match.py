import pytest

from lesath.match import find_target, neighbours_of
from lesath.types import GaiaSource

RA, DEC, TMAG = 100.0, 0.0, 10.0


def source(i, arcsec, g_mag, grvs=10.0):
    return GaiaSource(i, RA + arcsec / 3600, DEC, g_mag, grvs)


def test_picks_the_star_at_the_position_with_the_right_brightness():
    field = [source(1, 0.5, 14.0), source(2, 1.0, 10.5)]
    assert find_target(RA, DEC, TMAG, field)[0].source_id == 2


@pytest.mark.parametrize(
    "field",
    [
        [],
        [source(1, 6.5, 10.5)],
        [source(1, 0.1, 8.9)],
        [source(1, 0.1, 12.6)],
        [source(1, 0.1, float("nan"))],
    ],
    ids=["empty field", "too far", "too bright", "too faint", "no brightness"],
)
def test_no_target(field):
    target, problem = find_target(RA, DEC, TMAG, field)
    assert target is None
    assert "no Gaia star" in problem


def test_two_stars_that_fit_about_equally_well_give_no_target():
    target, problem = find_target(RA, DEC, TMAG, [source(1, 0.5, 10.5), source(2, 1.4, 10.5)])
    assert target is None
    assert "two Gaia stars" in problem


def test_a_clearly_worse_second_star_does_not_matter():
    field = [source(1, 0.5, 10.5), source(2, 1.6, 10.5)]
    assert find_target(RA, DEC, TMAG, field)[0].source_id == 1


def test_position_works_across_ra_zero():
    field = [GaiaSource(1, 359.9999, 0.0, 10.5, 10.0)]
    assert find_target(0.0001, 0.0, TMAG, field)[0].source_id == 1


def test_neighbours_are_the_three_brightest_within_42_arcsec():
    target = source(1, 0, 10.5)
    field = [
        target,
        source(2, 10, 15.0),
        source(3, 20, 13.0),
        source(4, 41.9, 14.0),
        source(5, 42.1, 11.0),
        source(6, 30, 16.0),
        source(7, 5, float("nan")),
    ]
    found = neighbours_of(target, RA, DEC, field)
    assert [n.source_id for n in found] == [3, 4, 2]
    assert found[0].sep_arcsec == pytest.approx(20)
    assert found[0].delta_mag == pytest.approx(2.5)
