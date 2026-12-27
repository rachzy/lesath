"""Keeps the blind stars out, whatever name they go by. Never prints which star it was."""

from collections.abc import Iterable
from pathlib import Path

import pandas as pd

CATALOGUES = {"tic_id": "TIC", "kic_id": "KIC", "epic_id": "EPIC", "epic_alt": "EPIC"}


def refuse_blind_stars(stars: Iterable[str], blind_list: Path | str, cross_ids: Path | str) -> None:
    """Stop if a star is on the blind list under any of its ids in Shaula's cross_ids.csv."""
    blind = set(pd.read_csv(blind_list, dtype=str).star)
    table = pd.read_csv(cross_ids, dtype=str, keep_default_na=False)
    names = [
        {x["star"], *(prefix + x[c] for c, prefix in CATALOGUES.items() if x[c])}
        for x in table.to_dict("records")
    ]
    size = 0
    while size != len(blind):  # a star may have several rows that share only some ids
        size = len(blind)
        blind.update(*(ids for ids in names if ids & blind))
    if blind & set(stars):
        raise SystemExit("a star here is on the blind list")
