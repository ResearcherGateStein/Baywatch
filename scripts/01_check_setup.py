"""Step 1: confirm Earth Engine works with your project. Run: python scripts/01_check_setup.py"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import ee  # noqa: E402

from baywatch import config, ee_init  # noqa: E402

project = ee_init.init()
print(f"Earth Engine initialised with project: {project}")
print("Server says 1 + 1 =", ee.Number(1).add(1).getInfo())

era5 = ee.ImageCollection(config.ERA5_LAND_DAILY).filterDate("2024-05-01", "2024-05-02").first()
kolkata = ee.Geometry.Point([88.36, 22.57])
t = era5.select("temperature_2m_max").subtract(273.15).reduceRegion(ee.Reducer.first(), kolkata, 11132).getInfo()
print(f"ERA5-Land Tmax at Kolkata on 2024-05-01: {list(t.values())[0]:.1f} C")
print("Setup OK.")
