# Lesath

A second opinion on transit planet candidates, from the Gaia DR4 archive. A dip in a star's light can come from a
planet, but also from a heavy companion star or from a neighbouring star that dims. Lesath looks for signs of those two.

| Check | Question |
| --- | --- |
| Matching orbit | Does Gaia list an orbit with the same period, too strong for a planet? |
| Star swing | Does the star's speed swing in step with the dips, too strongly for a planet? |
| Guilty neighbour | Does a nearby star dim at the moments of the dips, by enough to fake them? |

"Too strong for a planet" means a companion heavier than 13 Jupiter masses, for a star like the Sun.

## What the answers mean

| Answer | Meaning |
| --- | --- |
| `warning` | At least one check found a sign of an impostor |
| `nothing found` | The swing or neighbour check could look, and no check found a sign. **This is not evidence for a planet** |
| `not enough data` | Neither the swing nor the neighbour check could look |

Most impostors pass unnoticed: in a test on 200 stars it warned on 22 of 80 impostors and 0 of 120 planets.
See [docs/validation.md](docs/validation.md).

## Use

```python
from lesath.api import ArchiveError, Candidate, check_star

candidate = Candidate(
    period_days=4.95912,
    t0=2458492.78078,  # full Julian date (BJD)
    duration_hours=2.509,
    depth=0.00744,  # fraction, not percent
    period_error=0.00016,  # days, None if unknown
    t0_error=None,
)
result = check_star(291555748, [candidate], cache_dir="cache")  # TIC number
result.candidates[0].answer, result.candidates[0].swing.reason
```

The first check of a star downloads its files, which takes a minute or two; `progress=` reports how far it is. With
`cache_dir` the files are kept, and never expire because Gaia DR4 is a fixed release. When an archive does not answer, or
sends a damaged or empty file where Gaia lists data, `check_star` raises `ArchiveError`: try again later, it says nothing
about the star. A damaged saved file is fetched again.

The star's position and TESS brightness come from the TIC catalogue. Requests carry only star ids and positions.
`check_data` runs the same checks on data you already have, without a network.

## Develop

```bash
uv sync
uv run pytest
uv run ruff check .
```

## Credit

This work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia),
processed by the Gaia Data Processing and Analysis Consortium (DPAC,
https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has been provided by national institutions,
in particular the institutions participating in the Gaia Multilateral Agreement.

The test fixtures hold a few Gaia DR4 values and rows of the TESS Objects of Interest table.
