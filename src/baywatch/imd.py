"""IMD gridded observations (ground truth) via imdlib."""
from pathlib import Path

import xarray as xr

from . import config

CACHE_DIR = Path(__file__).resolve().parents[2] / "data" / "imd"


def load_tmax(start_year: int, end_year: int, bbox=config.HEAT_BBOX) -> xr.DataArray:
    """IMD 1-degree daily Tmax (deg C) clipped to the study box. Downloads once, then uses the cache."""
    import imdlib

    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    data = imdlib.load("tmax", start_year, end_year, cache_dir=str(CACHE_DIR))
    ds = data.get_xarray()  # missing values (99.9) already NaN in imdlib >= 0.4
    da = ds["tmax"].sel(lat=slice(bbox[1], bbox[3]), lon=slice(bbox[0], bbox[2]))
    da = da.assign_coords(lat=da.lat.round(2), lon=da.lon.round(2))
    return da.rename("tmax")
