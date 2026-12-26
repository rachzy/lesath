"""Replay the experiments of 2026-12-26 through Lesath, offline (tests 1 and 2 of the design).

usage: replay.py REPORTS_DIR [fair] [real] [clock]

The three parts do not depend on each other, so they can run at the same time.

REPORTS_DIR holds the saved experiments (gaia-fresh-*, gaia-explore-*, gaia-clock-*). They exist
only on the machine that ran them; the small set in lesath/tests/fixtures covers everyone else.
"""

import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from functools import cache
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
from lesath import neighbour, rules
from lesath.api import Answer, Candidate, GaiaSource, Neighbour, StarData, check_data
from lesath.match import find_target, neighbours_of
from lesath.tables import read_brightness, read_field, read_orbits, read_velocities

REPORTS = Path(sys.argv[1])
FRESH, EXPLORE, CLOCK, RC = (
    REPORTS / f"{n}-20261226" for n in ("gaia-fresh", "gaia-explore", "gaia-clock", "rc")
)
WARN, NOTHING = Answer.WARNING, Answer.NOTHING_FOUND
CHECKS = ("orbit", "swing", "neighbour")
# Planets in the training labels that are known to be heavy companions; counted apart.
HEAVY = {
    f"TOI-{n}.01"
    for n in (148, 2119, 2155, 2336, 2543, 3755, 5882, 1406, 1779, 1994, 2844, 4701, 5090)
} | {"TOI-6508.01", "TOI-6884.01"}


def refuse_blind_stars(stars) -> None:
    blind = set(pd.read_csv(RC / "shaula/data/targets/holdout_stars.csv").star)
    for x in pd.read_csv(RC / "shaula/data/stars/cross_ids.csv", dtype=str).itertuples():
        ids = {x.star, f"TIC{x.tic_id}", f"KIC{x.kic_id}"} - {"TICnan", "KICnan"}
        if ids & blind:
            blind |= ids
    if blind & set(stars):
        raise SystemExit("blind stars in the input")


def saved(kind: str, source_id: int) -> str | None:
    for folder in (EXPLORE, FRESH):
        path = folder / kind / f"{source_id}.csv"
        if path.exists():
            return path.read_text()
    return None


def light_curves(near) -> dict:
    texts = {n.source_id: saved("phot", n.source_id) for n in near}
    return {i: read_brightness(t) for i, t in texts.items() if t is not None}


@cache
def fresh_tables():
    return read_field((FRESH / "cone.csv").read_text()), (FRESH / "orbits.csv").read_text()


def fair_star(rows: pd.DataFrame) -> list[dict]:
    """One star of the fair test, found from its position like a live star would be."""
    field, orbits = fresh_tables()
    x = rows.iloc[0]
    target, problem = find_target(x.ra, x.dec, x.st_tmag, field)
    data = StarData(x.star, target, problem)
    if target:
        text = saved("rv", target.source_id)
        near = neighbours_of(target, x.ra, x.dec, field)
        data = replace(
            data,
            orbits=read_orbits(orbits, target.source_id),
            velocities=read_velocities(text) if text is not None else None,
            neighbours=near,
            light_curves=light_curves(near),
        )
    candidates = [
        Candidate(c.pl_orbper, c.pl_tranmid, c.pl_trandurh, c.pl_trandep * 1e-6)
        for c in rows.itertuples()
    ]
    out = []
    for c, r in zip(rows.itertuples(), check_data(data, candidates).candidates):
        o = {"star": c.star, "toi": c.toi, "kind": c.kind, "any": r.answer is WARN}
        o |= {k: getattr(r, k).answer is WARN for k in CHECKS}
        o |= {"source_id": target.source_id if target else 0, "near": near if target else ()}
        o |= {f"b_{k}": v for k, v in r.swing.numbers.items()}
        o |= {f"c_{k}": v for k, v in r.neighbour.numbers.items()}
        out.append(o)
    return out


def fair(pool) -> None:
    print("== Test 1: the fair test, 200 stars")
    sample = pd.read_csv(FRESH / "sample2.csv", dtype={"toi": str})
    refuse_blind_stars(sample.star)
    got = pool.map(fair_star, [g for _, g in sample.groupby("star")], chunksize=4)
    got = pd.DataFrame([r for rows in got for r in rows])
    want = pd.read_csv(FRESH / "scored.csv", dtype={"toi": str})
    m = got.merge(want, on=["star", "toi"], suffixes=("", "_want"), validate="1:1")
    assert len(m) == len(want) == len(got)
    ids = pd.read_csv(FRESH / "targets.csv", dtype={"source_id": "int64"})
    ids = dict(zip(ids.star, ids.source_id))
    print("targets that differ:", sum(ids.get(s, 0) != i for s, i in zip(m.star, m.source_id)))
    near = pd.read_csv(FRESH / "near.csv", dtype={"toi": str, "source_id": "int64"})
    for x in m.itertuples():
        old = set(near[(near.star == x.star) & (near.toi == x.toi)].source_id)
        if not old <= {n.source_id for n in x.near}:
            print("  neighbours differ from the experiment:", x.star, x.toi)
    for k in (*CHECKS, "any"):
        print(f"{k:10s} answers that differ: {(m[k] != m[k + '_want']).sum()}", end=" | ")
        g = m.groupby(["kind", "star"])[k].max()
        print(*(f"{kind} {int(g[kind].sum())}/{len(g[kind])}" for kind in ("impostor", "planet")))
    pairs = {
        "b_visits": "n",
        "b_swing_km_s": "K",
        "b_significance": "sig",
        "b_chance": "pval",
        "b_elongated_swing_km_s": "eK",
        "b_elongated_significance": "esig",
        "b_elongated_chance": "epval",
        "b_elongated_margin": "emargin",
        "c_neighbours_checked": "ntest",
        "c_dimming": "ndepth",
        "c_needed_dimming": "nneed",
        "c_significance": "nsig",
    }
    for a, b in pairs.items():
        both = m[m[a].notna() & m[b].notna()]
        gap = np.abs(both[a] - both[b]) / np.maximum(np.abs(both[b]), 1e-12)
        only_old = int((m[a].isna() & m[b].fillna(0).ne(0)).sum())
        print(f"{a:26s} largest relative difference {gap.max():.1e} on {len(both)}", end="")
        print(f", missing here {only_old}" if only_old else "")


def training_rows() -> pd.DataFrame:
    rows = pd.read_csv(CLOCK / "clock.csv")
    refuse_blind_stars(rows.star)
    names = ["star_id", "matched_target", "period_days", "dr4_source_id", "depth_mean_per_transit"]
    ids = pd.read_csv(EXPLORE / "final_rows.csv", usecols=names, dtype={"dr4_source_id": "Int64"})
    rows = rows.merge(
        ids,
        left_on=["star", "toi", "PB"],
        right_on=["star_id", "matched_target", "period_days"],
        validate="1:1",
    )
    return rows


@cache
def training_tables():
    orbits = pd.concat(
        pd.read_csv(p, dtype={"source_id": "int64"}) for p in EXPLORE.glob("tab/Tnss*.csv")
    )
    old = pd.read_csv(EXPLORE / "near.csv").rename(columns={"dstArcSec": "sep", "dT": "mag"})
    new = pd.read_csv(FRESH / "near.csv").rename(columns={"star": "star_id", "dG": "mag"})
    names = ["star_id", "source_id", "sep", "mag"]
    near = pd.concat([old[names], new[names]]).drop_duplicates(["star_id", "source_id"])
    return orbits.to_csv(index=False), near


def training_data(x) -> StarData:
    """A training star. Its neighbours were matched by the experiment, not by position here."""
    orbits, near = training_tables()
    near = near[near.star_id == x.star].sort_values("mag")
    near = [Neighbour(int(n.source_id), n.sep, n.mag) for n in near.itertuples()]
    curves = light_curves(near)
    near = [n for n in near if n.source_id in curves][: rules.MAX_NEIGHBOURS]
    target, velocities, listed = GaiaSource(0, 0, 0, 0, 0), None, ()
    if pd.notna(x.dr4_source_id):
        target = replace(target, source_id=int(x.dr4_source_id))
        listed = read_orbits(orbits, target.source_id)
        text = saved("rv", target.source_id)
        velocities = read_velocities(text) if text is not None else None
    return StarData(x.star, target, "", listed, velocities, near, curves)


def training_candidate(x, clock: str) -> Candidate:
    period, t0 = (x.PA, x.tA) if clock == "A" else (x.PB, x.tB)
    return Candidate(period, t0 + 2457000, x.dur, x.depth_mean_per_transit)


def real_row(x) -> dict:
    data = training_data(x)
    o = {"star": x.star, "toi": x.toi, "imp": x.imp, "nflag": x.nflag}
    for clock in "AB":
        r = check_data(data, [training_candidate(x, clock)]).candidates[0]
        o["any" + clock] = r.answer is WARN
        o |= {k + clock: getattr(r, k).answer is WARN for k in CHECKS}
        o["b_looked" + clock] = r.swing.answer in (WARN, NOTHING)
        o["c_looked" + clock] = r.neighbour.numbers.get("neighbours_checked", 0) > 0
    o |= {"want_sA": x.sA, "want_sB": x.sB, "want_nA": x.nA, "want_nB": x.nB, "want_orb": x.orb}
    return o


def real(pool) -> None:
    print("\n== Test 2: training candidates, published values (A) and Shaula's own (B)")
    rows = training_rows()
    rows = [SimpleNamespace(**x) for x in rows.to_dict("records")]
    r = pd.DataFrame(pool.map(real_row, rows, chunksize=8))
    truth = lambda c: r[c].astype(str).eq("True")  # noqa: E731
    for new, old in (("swing", "want_s"), ("neighbour", "want_n")):
        for clock in "AB":
            print(
                f"{new} {clock}: warnings that differ from the experiment",
                r[r[new + clock] != truth(old + clock)].toi.tolist(),
            )
    print("orbit B: warnings that differ", r[r.orbitB != truth("want_orb")].toi.tolist())
    heavy = r.toi.isin(HEAVY)
    for label, some in (("all", r.nflag >= 0), ("flagged by Fang", r.nflag > 0)):
        groups = {"impostor": r.imp, "heavy": ~r.imp & heavy, "planet": ~r.imp & ~heavy}
        for kind, group in groups.items():
            s = r[some & group].groupby("star")[[c for c in r if c[-1] in "AB" and c[:4] != "want"]]
            s = s.max().sum().astype(int)
            n = r[some & group].star.nunique()
            print(f"{label:16s}{kind:9s} stars {n:3d}", end="")
            for clock in "AB":
                print(
                    f" | {clock}: any {s['any' + clock]}"
                    f" (orbit {s['orbit' + clock]}, swing {s['swing' + clock]},"
                    f" neighbour {s['neighbour' + clock]};"
                    f" B looked {s['b_looked' + clock]}, C looked {s['c_looked' + clock]})",
                    end="",
                )
            print()


def neighbour_cases() -> tuple[list, list]:
    """Every candidate with a neighbour seen during a dip: the known culprits, and the planets."""
    guilty, planets = [], []
    field, _ = fresh_tables()
    sample = pd.read_csv(FRESH / "sample2.csv", dtype={"toi": str})
    cases = []
    for x in sample.itertuples():
        target, _ = find_target(x.ra, x.dec, x.st_tmag, field)
        if target:
            near = neighbours_of(target, x.ra, x.dec, field)
            c = Candidate(x.pl_orbper, x.pl_tranmid, x.pl_trandurh, x.pl_trandep * 1e-6)
            cases.append((c, near, light_curves(near), x.kind == "impostor"))
    for x in training_rows().itertuples():
        data = training_data(x)
        if x.toi not in HEAVY:
            c = training_candidate(x, "A")
            cases.append((c, data.neighbours, data.light_curves, x.imp))
    for c, near, curves, impostor in cases:
        c = replace(c, period_error=0.0, t0_error=0.0)
        r = neighbour.check(c, near, curves)
        if impostor and r.answer is WARN:
            guilty.append((c, near, curves))
        if not impostor and r.numbers.get("neighbours_checked", 0) > 0:
            planets.append((c, near, curves))
    return guilty, planets


def periods_to_visits(c: Candidate, near, curves) -> float:
    """Periods between the known dip and the farthest Gaia visit that caught the culprit dimming."""
    r = neighbour.check(replace(c, period_error=1.0, t0_error=0.0), near, curves)
    return r.numbers["clock_error_hours"] / 24


def clock(_pool) -> None:
    print("\n== Test 2, clock shifted on purpose (check C only)")
    guilty, planets = neighbour_cases()
    rng = np.random.default_rng(20261226)
    print(f"known culprits {len(guilty)}, planet candidates {len(planets)}")
    print("Actual error drawn at random around zero; size = its standard deviation, on the Gaia")
    print("visits that caught the culprit, in dip durations. Share of culprits still caught:")
    for size in (0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0):
        kept = {"dip time": [], "period": []}
        for c, near, curves in guilty:
            sigma = size * c.duration_hours / 24
            periods = periods_to_visits(c, near, curves)
            for z in rng.normal(size=100):
                by_t0 = replace(c, t0=c.t0 + z * sigma)
                shift = z * sigma / periods
                by_period = replace(c, period_days=c.period_days + shift)
                kept["dip time"].append(neighbour.check(by_t0, near, curves).answer is WARN)
                kept["period"].append(neighbour.check(by_period, near, curves).answer is WARN)
        print(f"  {size:4.2f}", *(f"{k} {np.mean(v):.0%}" for k, v in kept.items()))
    print("Planets, dip time moved: false warnings out of candidates checked")
    for low, high in ((0, 0.5), (0.5, 1.5), (1.5, None)):
        warned = looked = 0
        culprits = set()
        for c, near, curves in planets:
            day = c.duration_hours / 24
            top = c.period_days / day / 2 if high is None else high
            if top <= low:
                continue
            for u in rng.uniform(low, top, 100) * rng.choice([-1, 1], 100):
                r = neighbour.check(replace(c, t0=c.t0 + u * day), near, curves)
                looked += r.numbers.get("neighbours_checked", 0) > 0
                warned += r.answer is WARN
                if r.answer is WARN:
                    culprits.add(r.numbers["gaia_source_id"])
        name = f"{low} to {high if high else 'half a period'}"
        print(f"  moved by {name:22s} {warned}/{looked} = {warned / looked:.2%}", end="")
        print(f", from {len(culprits)} different neighbours")


if __name__ == "__main__":
    parts = sys.argv[2:] or ["fair", "real", "clock"]
    with ProcessPoolExecutor(3) as executor:
        for part in parts:
            {"fair": fair, "real": real, "clock": clock}[part](executor)
