"""Every limit Lesath uses, in one place.

The limits of the three checks were frozen before the fair test of 2026-12-26 and are copied from it
unchanged. Changing any of them needs a new RULES_VERSION and a new fair test on unused stars.
"""

RULES_VERSION = "2"
GAIA_RELEASE = "Gaia DR4"

# A companion heavier than this many Jupiter masses is not a planet.
MAX_PLANET_JUPITER_MASSES = 13

# Finding the target: distance on the sky, and Gaia G minus TESS brightness.
MAX_TARGET_ARCSEC = 6
MIN_TARGET_COLOUR = -1
MAX_TARGET_COLOUR = 2.5
USUAL_COLOUR = 0.5
ARCSEC_PER_MAG = 3  # a brightness 1 mag off counts like a position 3 arcsec off
# Not part of the fair test: a second star this close in fit makes the target uncertain.
# No star of the fair test had one (the closest was 1.06).
MIN_TARGET_LEAD = 1.0

# Neighbours that could fake the dip.
MAX_NEIGHBOUR_ARCSEC = 42
MAX_NEIGHBOURS = 3

# Check A, matching orbit.
ORBIT_PERIOD_TOLERANCE = 0.01
ORBIT_PERIOD_MULTIPLES = (1, 2, 0.5)

# Check B, star swing.
MAX_VELOCITY_GRVS = 14  # Gaia publishes no speeds for fainter stars
MIN_VELOCITY_VISITS = 12
MAX_OUTLIER_CONDITION = 0.76  # a visit must be below this
SWING_PERIOD_WINDOW = 3e-4
SWING_SHUFFLES = 200
ROUND_MIN_SIGNIFICANCE = 5
ROUND_MAX_CHANCE = 0.01
ELONGATED_MIN_SIGNIFICANCE = 6
ELONGATED_MAX_CHANCE = 0.005
ELONGATED_MIN_MARGIN = 1.5

# Check C, guilty neighbour.
MIN_BRIGHTNESS_VISITS = 15
MIN_VISITS_IN_DIP = 1
MIN_VISITS_OUT_OF_DIP = 10
CLOCK_DRIFT = 3e-5  # allowed drift, as a fraction of the time since the known dip
DIP_CORE = 0.35  # half-width of the part of the dip that is used, in dip durations
DIP_CORE_FLOOR = 0.15  # the core never shrinks below this
OUT_OF_DIP_MARGIN_HOURS = 0.3
DIM_MIN_SIGNIFICANCE = 5
DIM_MIN_RATIO = 0.4  # measured dimming over needed dimming
DIM_MAX_RATIO = 2

# Not part of the fair test: only decides between "nothing found" and "not enough data" in check C.
# Version 1 had 0.15, where a quarter of the known culprits would have been missed.
MAX_CLOCK_ERROR = 0.05  # in dip durations


def min_companion_swing(period_days: float) -> float:
    """Swing in km/s that a 13 Jupiter mass companion gives a star like the Sun, seen edge-on."""
    return 28.4329e-3 * MAX_PLANET_JUPITER_MASSES * (period_days / 365.25) ** (-1 / 3)
