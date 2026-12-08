"""IMD heatwave rule applied to gridded daily maximum temperature (pure xarray, no Earth Engine).

IMD criteria (station based; here applied to grid cells as an approximation):
  * Departure-based: Tmax >= 40 C (plains) or >= 37 C (coastal) AND
      departure from normal 4.5-6.4 C  -> heatwave
      departure > 6.4 C                -> severe heatwave
  * Absolute: Tmax >= 45 C -> heatwave; Tmax >= 47 C -> severe heatwave
  * Declared when met on at least 2 consecutive days. (IMD also needs >= 2 stations
    in a meteorological subdivision; that is not applied on a grid.)
Hill-station criteria (>= 30 C) are not used: the study region has no hill grid cells.
"""
import numpy as np
import pandas as pd
import xarray as xr

from . import config


def noleap_doy(times) -> np.ndarray:
    """Day of year on a 365-day calendar (29 Feb shares doy 59 with 28 Feb)."""
    t = pd.DatetimeIndex(times)
    doy = t.day_of_year.to_numpy().copy()
    after_feb28 = (t.month > 2) | ((t.month == 2) & (t.day == 29))
    doy[np.asarray(t.is_leap_year & after_feb28)] -= 1
    return doy


def doy_climatology(tmax: xr.DataArray, years=config.CLIM_YEARS, window=config.CLIM_WINDOW_DAYS) -> xr.DataArray:
    """Daily 'normal' per grid cell: mean by day-of-year over the base years, smoothed with a centred window."""
    base = tmax.sel(time=slice(f"{years[0]}-01-01", f"{years[1]}-12-31"))
    base = base.assign_coords(doy=("time", noleap_doy(base.time.values)))
    clim = base.groupby("doy").mean("time")
    full = clim.reindex(doy=np.arange(1, 366))  # gaps outside the fetched season stay NaN
    return full.rolling(doy=window, center=True, min_periods=1).mean().reindex(doy=clim.doy)


def departure(tmax: xr.DataArray, clim: xr.DataArray) -> xr.DataArray:
    doys = noleap_doy(tmax.time.values)
    normal = clim.reindex(doy=doys).rename(doy="time").assign_coords(time=tmax.time)
    return tmax - normal


def calibrate_to_reference(model: xr.DataArray, ref: xr.DataArray, eval_slice: slice,
                           years=config.CLIM_YEARS, months=(4, 5, 6)):
    """Calibrate model (e.g. ERA5-Land) Tmax to a reference (IMD) using ONLY the base years.

    Two steps, both fitted on 1991-2020 so the evaluation year stays out of sample:
      1. mean: replace the model's own normal with the reference normal (removes mean bias);
      2. spread: scale the model's departures by std(ref departures) / std(model departures),
         per grid cell over the given months (fixes too-large or too-small swings).
    Returns (calibrated_tmax, calibrated_departure, scale) for the evaluation period.
    """
    clim_m, clim_r = doy_climatology(model, years), doy_climatology(ref, years)

    def base_departures(da, clim):
        b = da.sel(time=slice(f"{years[0]}-01-01", f"{years[1]}-12-31"))
        b = b.sel(time=b.time.dt.month.isin(list(months)))
        return departure(b, clim)

    scale = base_departures(ref, clim_r).std("time") / base_departures(model, clim_m).std("time")
    ev = model.sel(time=eval_slice)
    dep_cal = departure(ev, clim_m) * scale
    ref_normal = clim_r.reindex(doy=noleap_doy(ev.time.values)).rename(doy="time").assign_coords(time=ev.time)
    return ref_normal + dep_cal, dep_cal, scale


def persist(mask: xr.DataArray, dim: str = "time") -> xr.DataArray:
    """Keep only days that belong to a run of at least 2 consecutive True days."""
    prev = mask.shift({dim: 1}, fill_value=False)
    nxt = mask.shift({dim: -1}, fill_value=False)
    return mask & (prev | nxt)


def imd_heatwave(tmax: xr.DataArray, dep: xr.DataArray, coastal: xr.DataArray, apply_persistence: bool = True):
    """Return (heatwave, severe_heatwave, any_heatwave) boolean DataArrays.

    `coastal` is a boolean (lat, lon) mask. NaN inputs give False.
    """
    base_threshold = xr.where(coastal, config.HW_COASTAL_MIN_C, config.HW_PLAINS_MIN_C)
    base = tmax >= base_threshold

    hw_dep = base & (dep >= config.HW_DEP_MIN) & (dep <= config.HW_DEP_SEVERE)
    shw_dep = base & (dep > config.HW_DEP_SEVERE)
    hw_abs = (tmax >= config.HW_ABS_C) & (tmax < config.HW_ABS_SEVERE_C)
    shw_abs = tmax >= config.HW_ABS_SEVERE_C

    severe = shw_dep | shw_abs
    any_hw = severe | hw_dep | hw_abs
    if apply_persistence:
        any_hw = persist(any_hw)
        severe = severe & any_hw
    heatwave = any_hw & ~severe
    return heatwave, severe, any_hw


def coastal_mask(land_frac: xr.DataArray, threshold=config.COASTAL_LAND_FRAC) -> xr.DataArray:
    """Coastal = cell has some land and some sea (land fraction between 0 and threshold)."""
    return (land_frac > 0) & (land_frac < threshold)
