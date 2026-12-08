"""Central configuration. Change study settings here, not inside modules."""

# ---- Flood module: Cyclone Amphan (landfall 20 May 2020, Sundarbans) ----
# [lon_min, lat_min, lon_max, lat_max] - Purba Medinipur + South 24 Parganas coast (India side)
FLOOD_AOI_BBOX = [87.4, 21.5, 89.0, 22.9]
AMPHAN_PRE = ("2020-05-01", "2020-05-16")      # end date is exclusive in Earth Engine
AMPHAN_POST = ("2020-05-21", "2020-05-28")
S2_CHECK_WINDOW = ("2020-05-21", "2020-06-01")  # post-event Sentinel-2 window for the accuracy check
S2_PRE_WINDOW = ("2020-04-10", "2020-05-16")    # pre-event Sentinel-2 window (water already there is excluded)

# Sentinel-1 change-detection thresholds (VH, dB). Tune with Otsu later.
S1_DIFF_DB = -2.0
S1_ABS_DB = -18.0      # after must be below this (water is dark in VH)
S1_MIN_PIXELS = 8      # remove flood patches smaller than this many connected pixels
MAX_SLOPE_DEG = 5      # floods do not sit on steep slopes
PERM_WATER_MONTHS = 10 # JRC seasonality >= this many months = permanent water (excluded)

# ---- Heatwave module ----
# Must use integer edges so boxes line up with IMD's 1-degree grid (cell centres at x.5)
HEAT_BBOX = [81, 17, 90, 27]   # Odisha + West Bengal and surroundings
CLIM_YEARS = (1991, 2020)
EVAL_YEAR = 2024
EVAL_START_MMDD = "04-01"
EVAL_END_MMDD = "06-30"
# Days fetched each year: a few days either side of the evaluation window
# so the +/-2 day climatology window is complete.
FETCH_START_MMDD = "03-25"
FETCH_END_MMDD = "07-06"   # exclusive

# IMD heatwave criteria (station-based; applied to grids as an approximation)
HW_PLAINS_MIN_C = 40.0
HW_COASTAL_MIN_C = 37.0
HW_DEP_MIN = 4.5
HW_DEP_SEVERE = 6.4     # departure > 6.4 = severe heatwave
HW_ABS_C = 45.0         # absolute criterion
HW_ABS_SEVERE_C = 47.0
CLIM_WINDOW_DAYS = 5    # centred day-of-year smoothing window
COASTAL_LAND_FRAC = 0.98  # 1-degree cell with less land than this = coastal

ERA5_LAND_DAILY = "ECMWF/ERA5_LAND/DAILY_AGGR"
ERA5_SCALE_M = 11132
