"""A few stars of the fair test of 2026-12-26 must give the numbers the experiment gave."""

import json
from pathlib import Path

import pandas as pd
import pytest

from lesath.api import Answer, Candidate, StarData, check_data
from lesath.match import find_target, neighbours_of
from lesath.tables import read_brightness, read_field, read_orbits, read_velocities

HERE = Path(__file__).parent / "fixtures"
EXPECTED = json.loads((HERE / "expected.json").read_text())


@pytest.fixture(scope="module")
def candidates():
    return pd.read_csv(HERE / "candidates.csv", dtype={"toi": str}).set_index("toi")


@pytest.mark.parametrize("want", EXPECTED, ids=lambda w: w["star"])
def test_same_answers_as_the_experiment(want, candidates):
    x = candidates.loc[want["toi"]]
    field = read_field((HERE / "field.csv").read_text())
    target, _ = find_target(x.ra, x.dec, x.st_tmag, field)
    assert target.source_id == int(want["source_id"])
    near = neighbours_of(target, x.ra, x.dec, field)
    curves = {n.source_id: HERE / f"brightness/{n.source_id}.csv" for n in near}
    data = StarData(
        want["star"],
        target,
        orbits=read_orbits((HERE / "orbits.csv").read_text(), target.source_id),
        velocities=read_velocities((HERE / f"velocities/{target.source_id}.csv").read_text()),
        neighbours=near,
        light_curves={i: read_brightness(p.read_text()) for i, p in curves.items() if p.exists()},
    )
    c = Candidate(
        period_days=x.pl_orbper,
        t0=x.pl_tranmid,
        duration_hours=x.pl_trandurh,
        depth=x.pl_trandep * 1e-6,
    )
    r = check_data(data, [c]).candidates[0]
    assert [a.answer is Answer.WARNING for a in (r, r.orbit, r.swing, r.neighbour)] == [
        want["any"],
        want["orbit"],
        want["swing"],
        want["neighbour"],
    ]
    names = {
        "visits": "n",
        "swing_km_s": "K",
        "significance": "sig",
        "chance": "pval",
        "elongated_swing_km_s": "eK",
        "elongated_significance": "esig",
        "elongated_chance": "epval",
        "elongated_margin": "emargin",
    }
    assert {k: r.swing.numbers[k] for k in names} == pytest.approx(
        {k: want[v] for k, v in names.items()},
        rel=1e-7,  # the experiment counted days from 2457000, which rounds differently
    )
    if want["neighbour"]:
        n = r.neighbour.numbers
        assert n["dimming"] == pytest.approx(want["ndepth"], rel=1e-9)
        assert n["needed_dimming"] == pytest.approx(want["nneed"], rel=1e-9)
        assert n["significance"] == pytest.approx(want["nsig"], rel=1e-9)
