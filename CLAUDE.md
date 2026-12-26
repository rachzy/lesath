# lesath

Checks transit planet candidates against Gaia DR4 and warns about signs of an impostor. It never rejects a candidate,
and "nothing found" is never evidence for a planet.

## Layout

- `lesath/api.py` - the only module other projects import
- `lesath/types.py` - inputs and results; `lesath/rules.py` - every limit, plus `RULES_VERSION`
- `lesath/orbit.py`, `swing.py`, `neighbour.py` - the three checks, plain calculations with no network
- `lesath/match.py` - finds the target and its neighbours; `lesath/tables.py` - reads the archive's CSV files
- `lesath/tests/` - tests; `fixtures/` is written by `scripts/make_fixtures.py`
- `scripts/replay.py` - repeats the experiments of 2026-12-26 on the saved files; results in `docs/validation.md`

## Rules

- **Limits are frozen.** Changing one needs a new `RULES_VERSION` and a new fair test on unused stars.
- **The random draws in `swing.py` are part of the rules**: seeded with crc32 of the star name, round orbit first.
- **Gaia ids have 19 digits.** Integers in Python, strings in JSON, never through a decimal column.
- **Times are full Julian dates (BJD).** Never move `t0` to another dip: the time since it sets the allowed drift.
- **Blind stars stay out** of tests, fixtures and live trials, under any ID (Shaula's `holdout_stars.csv`).
- Requests to the archive carry only star ids, positions and a generic client name.

## Work

- `uv run pytest`, `uv run ruff check .`, `uv run ruff format .`; line length 100.
- Commits: `type: brief message`, one logical change each, no attribution lines, on a branch. Never push.
