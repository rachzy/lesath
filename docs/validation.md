# How the checks were tested

Rules version 2. It differs from version 1 only in the timing limit for "nothing found" in the neighbour check (0.05 of a
dip instead of 0.15, chosen from the last section below), which never changes a warning. Reproduce with `scripts/replay.py`, which needs the saved experiment files (not in this repository).

## Same answers as the experiment (2026-12-26)

200 stars with 228 candidates, whose Gaia speeds and neighbour brightness played no part in setting the limits. Lesath finds each target from
its position and gives the same answer as the experiment on every star and check.

| | Impostor stars (80) | Planet stars (120) |
| --- | --- | --- |
| Matching orbit | 9 | 0 |
| Star swing | 10 | 0 |
| Guilty neighbour | 10 | 0 |
| Any | 22 | 0 |

118 of the planet stars were not new to the matching-orbit check. Only 40 planet stars had a neighbour Gaia saw during a dip.

One difference in the inputs, not in any answer: the experiment used a neighbour of TIC71854745 at 43.95 arcsec, beyond
its own limit of 42, because the searches of two stars overlapped. Lesath leaves it out.

## Periods and dip times measured by Shaula

631 candidates on training stars, so the limits had seen these stars. All answers match the experiment. On the stars Fang flags:

| | Published values | Shaula's values |
| --- | --- | --- |
| Impostor stars warned on | 17 of 28 | 14 of 28 |
| Planet stars warned on | 0 of 237 | 0 of 237 |
| Planet stars the swing check could test | 220 | 220 |
| Planet stars the neighbour check could test | 48 | 53 |

Seven more stars are labelled planets but are known heavy companions. They are counted apart, with 5 warnings.
These candidates came without timing uncertainties, so the neighbour check never says "nothing found" on them when a
neighbour could be the culprit.

## A wrong clock, on purpose (neighbour check only)

15 known guilty neighbours. The error is drawn at random; its typical size is given in dip durations, on the Gaia visits used.

| Typical error | Still caught, dip time wrong | Still caught, period wrong |
| --- | --- | --- |
| 0 | 100% | 100% |
| **0.05** (the limit for "nothing found") | 91% | 90% |
| 0.10 | 84% | 79% |
| 0.15 | 76% | 75% |
| 0.20 | 70% | 69% |
| 0.30 | 58% | 59% |
| 0.50 | 42% | 48% |
| 1.00 | 25% | 32% |

107 candidates on planet stars, dip time moved 100 times each:

| Moved by, in dip durations | False warnings |
| --- | --- |
| Up to 0.5 | 0 of 8030 |
| 0.5 to 1.5 | 39 of 7023 (0.6%), from 2 neighbours |
| More than 1.5 | 79 of 6230 (1.3%), from 14 neighbours |

So a clock that is wrong by more than about half a dip can cause a false warning, though rarely.

## Fetched live from the archives (2026-12-26)

The ten stars of `lesath/tests/fixtures`, fetched fresh with `scripts/live_check.py`: all ten give the same answers as the
experiment, and the 30 files of single visits are identical to the saved ones. Each star took 37 to 105 seconds, typically 80,
with two stars at a time and two requests at once for each. From saved files, all ten together take under a second.

An archive that is down, a web page instead of data, an empty or damaged file (new or saved), another star's file,
a faint star, two possible targets, no neighbours and an unknown timing uncertainty are covered by the automatic tests,
against a stand-in archive on the same computer.

## Which files Gaia has (2026-12-26)

An empty file counts as "no data" only when Gaia's own tables say so. How far they can be trusted, tried on the archive:

| Stars | Velocity or brightness file |
| --- | --- |
| Flagged as having velocities, brighter than Grvs 14 | Never empty: 666 saved files and 24 random stars |
| The same, but seen double on every visit (`fraction_double_lined` is 1) | Always empty (10 stars): their speeds are in another file |
| Seen double on most visits, but not all | Never empty (7 stars) |
| Flagged as having brightness | Never empty (551 saved files) |
| No row in `all_source_flags` | Always empty (9 stars, all of brightness) |

A file that lost whole visits at its end, but is otherwise intact, cannot be recognised: no Gaia column gives the number of
visits in a file. Tables do not have this gap, because their rows are counted.

In the whole archive, no row of `all_source_flags` has a blank flag and none of the 5.9 million orbits lacks a period, so
either is treated as damage. Many orbits have no amplitude, which the orbit check needs, so those are left out.

Distances on the sky are wrong within a few arcminutes of a pole (56.55 arcsec instead of 36 in one made-up case across it).
