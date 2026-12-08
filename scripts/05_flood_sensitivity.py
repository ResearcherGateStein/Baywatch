"""Step 5: how sensitive is the Amphan flood map to its radar thresholds and to the reference used to check it?

Run: python scripts/05_flood_sensitivity.py        (~15-30 min; one small server request per setting)
Output: outputs/flood_sensitivity.csv  -> a ready-made table for the report.

Method notes (put these in the report):
  * Reference = NEW water in cloud-free Sentinel-2 (post-event water that was not water pre-event).
  * Metrics are area-weighted (Olofsson et al. 2014), because points are stratified by the map.
  * Fair testing: settings are compared on check points drawn with seed 42 (tuning);
    the chosen setting is re-checked on fresh points (seed 7). Report the second result.
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import pandas as pd  # noqa: E402

from baywatch import ee_init, flood  # noqa: E402

OUT = ROOT / "outputs"

S1_SETTINGS = [  # (change threshold dB, absolute VH threshold dB)
    (-2.0, -18.0),
    (-3.0, -18.0),
    (-3.0, -20.0),
    (-3.0, -22.0),
    (-4.0, -22.0),
    (-5.0, -22.0),
]
REFERENCES = {
    "MNDWI new water, 21-31 May": dict(index="mndwi", window=("2020-05-21", "2020-06-01")),
    "NDWI new water, 21-31 May": dict(index="ndwi", window=("2020-05-21", "2020-06-01")),
}
MAIN_REFERENCE = "MNDWI new water, 21-31 May"


def row_from(result, diff_db, abs_db, km2, ref_name):
    r = result
    return {
        "diff_db": diff_db, "abs_db": abs_db, "mapped_flood_km2": round(km2, 1), "reference": ref_name,
        "n_points": r["n_points"],
        "accuracy": round(r["accuracy"], 3), "precision": round(r["precision_flood"], 3),
        "recall": round(r["recall_flood"], 3), "f1": round(r["f1_flood"], 3),
        "sample_precision": round(r["sample_precision"], 3), "sample_recall": round(r["sample_recall"], 3),
        "mapped_km2_in_check_area": round(r["mapped_flood_area_in_domain"], 1),
        "estimated_true_new_water_km2_in_check_area": round(r["estimated_reference_flood_area_in_domain"], 1),
        "check_area_km2": round(r["domain_area"], 1),
    }


def main():
    ee_init.init()
    OUT.mkdir(exist_ok=True)
    aoi = flood.aoi_geometry()
    rows = []
    for diff_db, abs_db in S1_SETTINGS:
        fmap = flood.s1_flood(aoi, diff_db=diff_db, abs_db=abs_db)
        km2 = flood.total_flood_km2(fmap, aoi)
        for ref_name, ref_kwargs in REFERENCES.items():
            try:
                r = flood.s2_accuracy_check(fmap, aoi, n_per_class=300, seed=42, **dict(ref_kwargs))
            except Exception as exc:
                print(f"  skipped {ref_name} for {diff_db}/{abs_db}: {exc}")
                continue
            row = row_from(r, diff_db, abs_db, km2, ref_name)
            rows.append(row)
            print(row, flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "flood_sensitivity.csv", index=False)

    main_ref = df[df.reference == MAIN_REFERENCE].sort_values("f1", ascending=False)
    best = main_ref.iloc[0]
    print("\nBest on tuning points (area-weighted F1, main reference):")
    print(best.to_string())

    fmap = flood.s1_flood(aoi, diff_db=float(best["diff_db"]), abs_db=float(best["abs_db"]))
    final = flood.s2_accuracy_check(fmap, aoi, n_per_class=500, seed=7, **dict(REFERENCES[MAIN_REFERENCE]))
    final.pop("points")
    pd.Series(final).to_json(OUT / "flood_final_check.json", indent=2)
    print("\n=== FINAL CHECK ON FRESH POINTS (report these) ===")
    print(f"Setting: change < {best['diff_db']} dB and VH < {best['abs_db']} dB; reference = {MAIN_REFERENCE}")
    print(f"Area-weighted: accuracy = {final['accuracy']:.3f}, precision = {final['precision_flood']:.3f}, "
          f"recall = {final['recall_flood']:.3f}, F1 = {final['f1_flood']:.3f}")
    print(f"Unweighted sample: precision = {final['sample_precision']:.3f}, recall = {final['sample_recall']:.3f}")
    print(f"In the check area: mapped {final['mapped_flood_area_in_domain']:.0f} km2 vs estimated true new water "
          f"{final['estimated_reference_flood_area_in_domain']:.0f} km2 (check area {final['domain_area']:.0f} km2)")
    print(f"Total mapped flood (West Bengal part of AOI): {best['mapped_flood_km2']} km2")
    print("Copy the two thresholds into S1_DIFF_DB / S1_ABS_DB in src/baywatch/config.py, then rerun 02 and 04.")


if __name__ == "__main__":
    main()
