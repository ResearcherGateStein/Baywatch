"""Fetch ERA5-Land daily Tmax averaged over IMD-matching 1-degree cells.

Heavy work (reading ~11 km pixels and averaging them per cell) runs on Earth Engine
servers; only a small table (date x cell) comes back. Results are cached per year
in data/era5/ so re-running resumes where it stopped.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import ee
import numpy as np
import pandas as pd
import xarray as xr

from . import config

CACHE_DIR = Path(__file__).resolve().parents[2] / "data" / "era5"


def imd_cells(bbox=config.HEAT_BBOX, step=1.0) -> ee.FeatureCollection:
    """1-degree boxes whose centres coincide with IMD's 1-degree temperature grid (x.5 degrees)."""
    feats = []
    for lat in np.arange(bbox[1], bbox[3], step):
        for lon in np.arange(bbox[0], bbox[2], step):
            geom = ee.Geometry.Rectangle([float(lon), float(lat), float(lon + step), float(lat + step)], None, False)
            feats.append(ee.Feature(geom, {"lat": float(lat + step / 2), "lon": float(lon + step / 2)}))
    return ee.FeatureCollection(feats)


def land_fraction(cells: ee.FeatureCollection) -> pd.DataFrame:
    """Fraction of each cell that is land in ERA5-Land (ERA5-Land is masked over the sea)."""
    img = ee.ImageCollection(config.ERA5_LAND_DAILY).first().select("temperature_2m_max")
    land = img.unmask(-9999).neq(-9999).rename("land_frac")
    fc = land.reduceRegions(cells, ee.Reducer.mean().setOutputs(["land_frac"]), scale=config.ERA5_SCALE_M)
    rows = [f["properties"] for f in fc.getInfo()["features"]]
    return pd.DataFrame(rows)[["lat", "lon", "land_frac"]]


def _fetch_window(cells: ee.FeatureCollection, start: str, end: str) -> pd.DataFrame:
    ic = ee.ImageCollection(config.ERA5_LAND_DAILY).filterDate(start, end).select("temperature_2m_max")

    def per_image(img):
        date = img.date().format("YYYY-MM-dd")
        tmax_c = img.subtract(273.15)  # Kelvin -> Celsius
        reduced = tmax_c.reduceRegions(cells, ee.Reducer.mean().setOutputs(["tmax"]), scale=config.ERA5_SCALE_M)
        return reduced.map(lambda f: ee.Feature(None, f.toDictionary()).set("date", date))

    fc = ee.FeatureCollection(ic.map(per_image)).flatten()
    rows = [f["properties"] for f in fc.getInfo()["features"]]
    return pd.DataFrame(rows, columns=["date", "lat", "lon", "tmax"])


def _windows_for_year(year: int, chunk_days: int = 30):
    """Split the fetch season of one year into chunks small enough for getInfo (< 5000 features)."""
    start = pd.Timestamp(f"{year}-{config.FETCH_START_MMDD}")
    end = pd.Timestamp(f"{year}-{config.FETCH_END_MMDD}")
    edges = list(pd.date_range(start, end, freq=f"{chunk_days}D")) + [end]
    edges = sorted(set(edges))
    return [(a.strftime("%Y-%m-%d"), b.strftime("%Y-%m-%d")) for a, b in zip(edges[:-1], edges[1:]) if a < b]


def fetch_year(year: int, cells: ee.FeatureCollection) -> pd.DataFrame:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    path = CACHE_DIR / f"era5land_tmax_{year}.csv"
    if path.exists():
        return pd.read_csv(path)
    parts = [_fetch_window(cells, a, b) for a, b in _windows_for_year(year)]
    df = pd.concat(parts, ignore_index=True)
    df.to_csv(path, index=False)
    return df


def fetch_years(years, workers: int = 4) -> pd.DataFrame:
    cells = imd_cells()

    def job(year):
        df = fetch_year(year, cells)
        print(f"  ERA5-Land {year}: {len(df)} rows", flush=True)
        return df

    with ThreadPoolExecutor(max_workers=workers) as pool:
        frames = list(pool.map(job, years))
    return pd.concat(frames, ignore_index=True)


def to_dataarray(df: pd.DataFrame) -> xr.DataArray:
    df = df.copy()
    df["time"] = pd.to_datetime(df["date"])
    df["lat"] = df["lat"].round(2)
    df["lon"] = df["lon"].round(2)
    da = df.set_index(["time", "lat", "lon"])["tmax"].to_xarray().sortby(["time", "lat", "lon"])
    return da.rename("tmax")
