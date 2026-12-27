"""Cut a few stars of the fair test down to a small test fixture.

usage: make_fixtures.py FAIR_TEST_DIR BLIND_LIST CROSS_IDS

Everything written is public: Gaia DR4 values and the TESS TOI table. Values are copied as text, so
no number is rounded. Refuses any star on the blind list, under
any of its ids in CROSS_IDS (Shaula's cross_ids.csv).
"""

import csv
import json
import sys
from pathlib import Path

import pandas as pd
from blind import refuse_blind_stars
from lesath import match, rules

STARS = (
    "TIC291555748",  # orbit and swing
    "TIC237200747",  # orbit only
    "TIC239638934",  # swing only
    "TIC46772529",  # swing, found by the elongated-orbit fit only
    "TIC304021498",  # neighbour, one visit during a dip
    "TIC462072242",  # neighbour, close by
    "TIC4999813",  # neighbour, faint target
)
QUIET_PLANETS = 3
VELOCITY = (
    "source_id",
    "obs_time_rv",
    "radial_velocity",
    "radial_velocity_error",
    "rv_validity_flag",
    "rv_outlier_condition",
)
FLUX = ("source_id", "g_obs_time", "g_flux", "g_flux_error")
OUT = Path(__file__).resolve().parent.parent / "lesath/tests/fixtures"


def trim(source: Path, target: Path, columns: tuple[str, ...]) -> None:
    if not source.exists():
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    with source.open() as f, target.open("w", newline="") as g:
        rows = csv.DictReader(f)
        if rows.fieldnames is None:
            return
        out = csv.writer(g, lineterminator="\n")
        out.writerow(columns)
        out.writerows([row[c] for c in columns] for row in rows)


def main() -> None:
    src, blind_list, cross_ids = map(Path, sys.argv[1:])
    text = {"dtype": str, "keep_default_na": False}
    sample = pd.read_csv(src / "sample2.csv", **text)
    scored = pd.read_csv(src / "scored.csv", dtype={"toi": str})
    targets = pd.read_csv(src / "targets.csv", **text).set_index("star")
    near = pd.read_csv(src / "near.csv", **text)
    quiet = scored[(scored.kind == "planet") & (scored.n >= rules.MIN_VELOCITY_VISITS)]
    quiet = quiet[(quiet.ntest > 0) & ~quiet.duplicated("star", keep=False)]
    stars = [*STARS, *quiet.star.head(QUIET_PLANETS)]
    refuse_blind_stars(stars, blind_list, cross_ids)
    sample = sample[sample.star.isin(stars)]
    cone = pd.read_csv(src / "cone.csv", **text)
    keep = pd.Series(False, index=cone.index)
    for x in sample.itertuples():
        sep = match.separation_arcsec(
            float(x.ra), float(x.dec), cone.ra.astype(float), cone.dec.astype(float)
        )
        keep |= sep <= rules.MAX_NEIGHBOUR_ARCSEC
    OUT.mkdir(parents=True, exist_ok=True)
    columns = ["star", "toi", "ra", "dec", "st_tmag", "pl_orbper", "pl_tranmid", "pl_trandurh"]
    sample[[*columns, "pl_trandep"]].to_csv(OUT / "candidates.csv", index=False)
    cone[keep].to_csv(OUT / "field.csv", index=False)
    orbits = pd.read_csv(src / "orbits.csv", **text)
    orbits[orbits.source_id.isin(targets.loc[stars].source_id)].to_csv(
        OUT / "orbits.csv", index=False
    )
    for star in stars:
        i = targets.loc[star].source_id
        trim(src / f"rv/{i}.csv", OUT / f"velocities/{i}.csv", VELOCITY)
    for i in near[near.star.isin(stars)].source_id.unique():
        trim(src / f"phot/{i}.csv", OUT / f"brightness/{i}.csv", FLUX)
    expected = scored[scored.star.isin(stars)].drop(columns=["kind", "rade", "G"])
    expected.insert(2, "source_id", [targets.loc[s].source_id for s in expected.star])
    rows = json.loads(expected.to_json(orient="records", double_precision=15))
    (OUT / "expected.json").write_text(json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()
