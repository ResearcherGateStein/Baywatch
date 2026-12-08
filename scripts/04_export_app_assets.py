"""Step 4: save the flood map and the heatwave-day layer as Earth Engine assets, so the GEE App loads fast.

Run: python scripts/04_export_app_assets.py
Then watch the tasks at https://code.earthengine.google.com/tasks (usually 5-20 minutes).
When both finish, share each asset as "Anyone can read" in the Code Editor Assets tab
(needed for a public GEE App).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import ee  # noqa: E402

from baywatch import config, ee_init, flood, heat_ee  # noqa: E402

project = ee_init.init()
root = f"projects/{project}/assets"

aoi = flood.aoi_geometry()
t1 = ee.batch.Export.image.toAsset(
    image=flood.s1_flood(aoi).unmask(0).toByte(), description="amphan_flood",
    assetId=f"{root}/amphan_flood", region=aoi, scale=30, maxPixels=1e10,
)
heat_region = ee.Geometry.Rectangle(config.HEAT_BBOX, None, False)
t2 = ee.batch.Export.image.toAsset(
    image=heat_ee.heatwave_days(config.EVAL_YEAR, heat_region), description=f"hw_days_{config.EVAL_YEAR}",
    assetId=f"{root}/hw_days_{config.EVAL_YEAR}", region=heat_region, scale=config.ERA5_SCALE_M, maxPixels=1e9,
)
for name, task in (("amphan_flood", t1), (f"hw_days_{config.EVAL_YEAR}", t2)):
    task.start()
    print(f"Started export: {name}")
print(f"Assets will appear under {root}/")
