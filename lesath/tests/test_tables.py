import numpy as np
import pytest

from lesath.tables import (
    check_brightness,
    check_field,
    check_orbits,
    check_velocities,
    read_brightness,
    read_field,
    read_orbits,
    read_velocities,
)

BIG_ID = 5505717481529404416


def test_ids_keep_all_19_digits_when_other_columns_are_empty():
    text = (
        "source_id,ra,dec,phot_g_mean_mag,external_apparent_grvs\n"
        f"{BIG_ID},1.0,2.0,11.0,\n{BIG_ID + 1},1.0,2.0,,10.0\n"
    )
    assert [s.source_id for s in read_field(text)] == [BIG_ID, BIG_ID + 1]


def test_orbits_without_a_swing_are_dropped():
    text = (
        "source_id,solution_type,period,semi_amplitude_primary\n"
        f"{BIG_ID},Orbital,100.0,\n{BIG_ID},SB1,5.0,30.0\n{BIG_ID + 1},SB1,6.0,30.0\n"
    )
    assert [o.period_days for o in read_orbits(text, BIG_ID)] == [5.0]


def test_only_valid_velocities_are_kept_and_times_become_julian_dates():
    text = (
        "obs_time_rv,radial_velocity,radial_velocity_error,rv_validity_flag,rv_outlier_condition\n"
        "1.0,10.0,0.5,true,0.0\n"
        "2.0,11.0,0.5,false,0.0\n"
        "3.0,12.0,0.5,true,0.76\n"
        "4.0,,0.5,true,0.0\n"
        "5.0,13.0,0.0,true,0.0\n"
        "6.0,14.0,0.5,True,\n"
    )
    v = read_velocities(text)
    np.testing.assert_array_equal(v.bjd, [2455198.5, 2455203.5])
    np.testing.assert_array_equal(v.km_s, [10.0, 14.0])


def test_brightness_is_relative_to_the_median():
    text = "g_obs_time,g_flux,g_flux_error\n1,100,1\n2,200,2\n3,300,3\n4,,1\n5,900,0\n"
    c = read_brightness(text)
    np.testing.assert_allclose(c.flux, [0.5, 1.0, 1.5])
    np.testing.assert_allclose(c.flux_error, [0.005, 0.01, 0.015])


def test_empty_files_mean_no_visits():
    assert len(read_velocities("").bjd) == 0
    assert len(read_brightness("\n").bjd) == 0


def rows(header, *lines):
    return "".join(f"{x}\n" for x in (header, *lines))


VELOCITY = (
    "source_id,obs_time_rv,radial_velocity,radial_velocity_error,"
    "rv_validity_flag,rv_outlier_condition"
)
FLUX = "source_id,g_obs_time,g_flux,g_flux_error"


def test_blanks_the_archive_really_sends_are_accepted():
    check_velocities(rows(VELOCITY, f"{BIG_ID},1.0,,,false,", f"{BIG_ID},2,3,0.5,true,0"), BIG_ID)
    check_brightness(rows(FLUX, f"{BIG_ID},,,", f"{BIG_ID},1,2,3"), BIG_ID)
    check_orbits(rows("source_id,period,semi_amplitude_primary", f"{BIG_ID},4.9,"), BIG_ID)
    check_orbits(rows("source_id,period,semi_amplitude_primary"), BIG_ID)
    check_field(
        rows("source_id,ra,dec,phot_g_mean_mag,external_apparent_grvs", f"{BIG_ID},1,2,,"), 1, 2, 43
    )


@pytest.mark.parametrize(
    "line",
    [
        "{0},,10.0,0.5,true,0.0",
        "{0},1.0,,0.5,true,0.0",
        "{0},1.0,10.0,,true,0.0",
        "{0},1.0,10.0,0.5,,0.0",
        "{0},1.0,1x.0,0.5,true,0.0",
        "{0},1.0,10.0,0.5,true",
        "{1},1.0,10.0,0.5,true,0.0",
    ],
    ids=["time", "speed", "error", "validity", "not a number", "short row", "other star"],
)
def test_damaged_velocities_are_refused(line):
    good = f"{BIG_ID},2.0,10.0,0.5,true,0.0"
    with pytest.raises(ValueError):
        check_velocities(rows(VELOCITY, good, line.format(BIG_ID, BIG_ID + 1)), BIG_ID)


@pytest.mark.parametrize("line", ["{0},,2,3", "{0},1,,3", "{0},1,2,", "{0},1,2,inf"])
def test_brightness_with_part_of_a_visit_is_refused(line):
    with pytest.raises(ValueError):
        check_brightness(rows(FLUX, f"{BIG_ID},1,2,3", line.format(BIG_ID)), BIG_ID)


def test_files_without_visits_are_refused():
    for text in ("", "\n", rows(VELOCITY)):
        with pytest.raises(ValueError):
            check_velocities(text, BIG_ID)
    with pytest.raises(ValueError):
        check_brightness(rows(FLUX), BIG_ID)


def test_a_column_that_appears_twice_is_refused():
    text = rows(FLUX + ",g_flux", f"{BIG_ID},1,2,3,4")
    with pytest.raises(ValueError):
        check_brightness(text, BIG_ID)
