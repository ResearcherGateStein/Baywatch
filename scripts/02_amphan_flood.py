"""Step 2: Cyclone Amphan flood map from Sentinel-1, district statistics and a Sentinel-2 accuracy check.

Run: python scripts/02_amphan_flood.py
Outputs (in outputs/):
  amphan_flood_stats.csv        flooded km2 and exposed population per district
  amphan_flood_accuracy.json    accuracy / kappa / F1 against Sentinel-2 water
  amphan_check_points.csv       the sampled points (for manual review)
  amphan_flood_map.html         interactive map (open in a browser; screenshot it for the README)
"""
import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import pandas as pd  # noqa: E402

from baywatch import ee_init, flood  # noqa: E402

OUT = ROOT / "outputs"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--no-map", action="store_true", help="skip the HTML map (if geemap is not installed)")
    args = parser.parse_args()

    ee_init.init()
    OUT.mkdir(exist_ok=True)
    aoi = flood.aoi_geometry()

    print("Sentinel-1 scenes per orbit/window:", flood.pass_counts(aoi))
    fmap = flood.s1_flood(aoi)

    print("Computing district statistics (about 1-3 minutes) ...")
    stats = pd.DataFrame(flood.flood_stats(fmap, aoi))
    stats.to_csv(OUT / "amphan_flood_stats.csv", index=False)
    print(stats.to_string(index=False))
    print(f"TOTAL flooded area: {stats.flood_km2.sum():.1f} km2; population in flooded cells: {stats.pop_exposed.sum():,}")

    print("Running Sentinel-2 accuracy check ...")
    acc = flood.s2_accuracy_check(fmap, aoi)
    pts = acc.pop("points")
    acc_out = {k: v for k, v in acc.items()}
    (OUT / "amphan_flood_accuracy.json").write_text(json.dumps(acc_out, indent=2))
    print(json.dumps(acc_out, indent=2))

    rows = []
    for f in pts.getInfo()["features"]:
        lon, lat = f["geometry"]["coordinates"]
        rows.append({"lon": lon, "lat": lat, **f["properties"]})
    pd.DataFrame(rows).to_csv(OUT / "amphan_check_points.csv", index=False)

    if not args.no_map:
        import geemap

        m = geemap.Map(center=[22.1, 88.2], zoom=9)
        m.add_basemap("SATELLITE")
        m.addLayer(flood.permanent_water().selfMask().clip(aoi), {"palette": ["0b3d91"]}, "Permanent water (JRC)")
        m.addLayer(fmap, {"palette": ["00e5ff"]}, "Amphan flood (Sentinel-1)")
        m.addLayer(flood.districts(aoi).style(color="ffff00", fillColor="00000000", width=1), {}, "Districts")
        m.to_html(str(OUT / "amphan_flood_map.html"))
        print("Map written to outputs/amphan_flood_map.html")


if __name__ == "__main__":
    main()
