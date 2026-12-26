import numpy as np

from lesath.tables import read_brightness, read_field, read_orbits, read_velocities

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
