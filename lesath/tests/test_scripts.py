"""The guard that keeps blind stars out of the fixtures. All ids here are made up."""

import sys
from pathlib import Path

import pandas as pd
import pytest

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"
CROSS_IDS = """star,tic_id,kic_id,epic_id,epic_alt,source
KIC22,11,22,,,made up
TIC11,11,,33,44,made up
TIC55,55,66,,,made up
TIC77,,,,,made up
"""


@pytest.fixture
def make_fixtures(monkeypatch):
    monkeypatch.syspath_prepend(SCRIPTS)
    import make_fixtures

    return make_fixtures


@pytest.fixture
def fair_test(tmp_path):
    """Just enough of a fair test directory to reach the guard."""
    tables = {
        "sample2": "star",
        "scored": "star,toi,kind,n,ntest",
        "targets": "star,source_id",
        "near": "star,source_id",
        "cross_ids": CROSS_IDS.strip(),
    }
    for name, text in tables.items():
        (tmp_path / f"{name}.csv").write_text(text + "\n")
    return tmp_path


@pytest.mark.parametrize("name", ["TIC11", "KIC22", "EPIC33", "EPIC44"])
@pytest.mark.parametrize("blind", ["TIC11", "KIC22", "EPIC33", "EPIC44"])
def test_a_blind_star_is_refused_under_any_id(
    make_fixtures, fair_test, monkeypatch, capsys, name, blind
):
    (fair_test / "blind.csv").write_text(f"star,holdout_set\n{blind},x\n")
    monkeypatch.setattr(make_fixtures, "STARS", (name,))
    monkeypatch.setattr(make_fixtures, "OUT", fair_test / "out")
    paths = [str(fair_test), str(fair_test / "blind.csv"), str(fair_test / "cross_ids.csv")]
    monkeypatch.setattr(sys, "argv", ["make_fixtures.py", *paths])
    with pytest.raises(SystemExit, match="blind") as e:
        make_fixtures.main()
    assert blind not in str(e.value)
    assert not (fair_test / "out").exists()


def test_other_stars_are_not_blind(make_fixtures, fair_test):
    from blind import refuse_blind_stars

    (fair_test / "blind.csv").write_text("star\nTIC11\n")
    paths = fair_test / "blind.csv", fair_test / "cross_ids.csv"
    refuse_blind_stars(pd.Series(["TIC55", "KIC66", "TIC77", "TIC99"]), *paths)


def test_a_missing_id_does_not_join_two_stars(make_fixtures, fair_test):
    from blind import refuse_blind_stars

    (fair_test / "blind.csv").write_text("star\nTIC77\n")
    paths = fair_test / "blind.csv", fair_test / "cross_ids.csv"
    refuse_blind_stars(["TIC11", "TIC55"], *paths)
