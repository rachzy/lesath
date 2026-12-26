"""Fetch the ten test stars fresh from the archives and compare with the experiment (design test 3).

usage: live_check.py CACHE_DIR

Use an empty CACHE_DIR for a fresh run; run again with the same one to carry on after a failure.
"""

import json
import math
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
from lesath import gaia
from lesath.api import Answer, ArchiveError, Candidate, check_star

FIXTURES = Path(__file__).resolve().parent.parent / "lesath/tests/fixtures"
STARS_AT_ONCE = 2
gaia.PARALLEL = 2  # so at most 4 requests at once in total
NUMBERS = {
    "swing": {"visits": "n", "swing_km_s": "K", "significance": "sig", "chance": "pval"},
    "neighbour": {"dimming": "ndepth", "needed_dimming": "nneed", "significance": "nsig"},
}


def check(want: dict, x, cache_dir: str) -> tuple[bool, str]:
    c = Candidate(x.pl_orbper, x.pl_tranmid, x.pl_trandurh, x.pl_trandep * 1e-6)
    start = time.monotonic()
    try:
        r = check_star(int(want["star"].removeprefix("TIC")), [c], cache_dir=cache_dir)
    except ArchiveError as e:
        return False, f"{want['star']:13s} ARCHIVE ERROR {e}"
    seconds = time.monotonic() - start
    found = r.candidates[0]
    checks = ("orbit", "swing", "neighbour")
    same = r.gaia_source_id == int(want["source_id"])
    same &= all((getattr(found, k).answer is Answer.WARNING) == want[k] for k in checks)
    worst = 0.0
    for k, names in NUMBERS.items():
        got = getattr(found, k).numbers
        for new, old in names.items():
            if want[old] is not None and new in got:
                scale = max(abs(want[old]), 1e-12)
                worst = max(worst, abs(got[new] - want[old]) / scale)
            elif want[old] is not None:
                worst = math.inf
    answers = " | ".join(f"{k}: {getattr(found, k).answer}" for k in checks)
    verdict = "same" if same else "DIFFERENT"
    return (
        same,
        f"{want['star']:13s} {verdict}, numbers within {worst:.0e}, {seconds:.0f} s | {answers}",
    )


def main() -> None:
    wanted = json.loads((FIXTURES / "expected.json").read_text())
    rows = pd.read_csv(FIXTURES / "candidates.csv").set_index("star")
    good = 0
    with ThreadPoolExecutor(STARS_AT_ONCE) as pool:
        for same, line in pool.map(lambda w: check(w, rows.loc[w["star"]], sys.argv[1]), wanted):
            good += same
            print(line, flush=True)
    print(f"{good} of {len(wanted)} stars give the same answers")


if __name__ == "__main__":
    main()
