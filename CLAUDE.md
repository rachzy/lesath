# lesath

Checks transit planet candidates against Gaia DR4 and warns about signs of an impostor. It never rejects a candidate,
and "nothing found" is never evidence for a planet.

## Layout

- `lesath/api.py` - the only module other projects import
- `lesath/types.py` - inputs and results; `lesath/rules.py` - every limit, plus `RULES_VERSION`
- `lesath/orbit.py`, `swing.py`, `neighbour.py` - the three checks, plain calculations with no network
- `lesath/gaia.py` - fetches a star from the TIC and Gaia archives: retries, time limits, disk cache, progress
- `lesath/match.py` - finds the target and its neighbours; `lesath/tables.py` - reads the archive's CSV files
- `lesath/tests/` - tests; `fixtures/` is written by `scripts/make_fixtures.py`
- `lesath/tests/fake_archive.py` - a local HTTP stand-in for the archives; the tests never use the network
- `scripts/blind.py` - refuses blind stars under any of their ids
- `scripts/live_check.py` - fetches the fixture stars live and compares (about 5 minutes)
- `scripts/replay.py` - repeats the experiments of 2026-12-26 on the saved files; results in `docs/validation.md`

## Rules

- **Limits are frozen.** Changing one needs a new `RULES_VERSION` and a new fair test on unused stars.
- **The random draws in `swing.py` are part of the rules**: seeded with crc32 of the star name, round orbit first.
- **Gaia ids have 19 digits.** Integers in Python, strings in JSON, never through a decimal column.
- **Times are full Julian dates (BJD).** Never move `t0` to another dip: the time since it sets the allowed drift.
- **Positions come from the TIC's `RA_orig`/`Dec_orig`** (epoch 2015.5). Its `ra`/`dec` are for the year 2000 and miss
  fast-moving stars by up to 25 arcsec. It is used only after moving it to 2015.5 by the star's drift.
- **An archive failure is `ArchiveError`**, never an answer. Every file is checked when downloaded and when read from the
  cache: whole rows, the right star, no missing values. A bad saved file is fetched again.
  Saved fields carry their position in the name.
- **Empty is only an answer when Gaia says so.** Tables must have as many rows as `COUNT(*)`. `gaiadr4.all_source_flags`
  says which stars have files; its `has_epoch_rv` is wrong for faint stars and for stars seen double on every visit.
- **Blind stars stay out** of tests, fixtures and live trials, under any ID (Shaula's `holdout_stars.csv`).
- Requests to the archive carry only star ids, positions and a generic client name.

## Work

- `uv run pytest`, `uv run ruff check .`, `uv run ruff format .`; line length 100.
- Commits: `type: brief message`, one logical change each, no attribution lines, on a branch. Never push.
