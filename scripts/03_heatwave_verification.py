"""Step 3: detect 2024 heatwave days with the IMD rule in ERA5-Land and verify against IMD gridded Tmax.

Run: python scripts/03_heatwave_verification.py            (first run: ~10-30 min to fetch ERA5-Land + IMD)
     python scripts/03_heatwave_verification.py --year 2019 (if IMD 2024 data is not downloadable)
Outputs (in outputs/):
  heatwave_verification.json   POD/FAR/CSI/BIAS/HSS + Tmax bias/RMSE/r   <- your headline numbers
  heatwave_daily.csv           daily % of cells in heatwave, ERA5-Land vs IMD
  heatwave_days_map.png        heatwave-day counts: IMD | ERA5-Land | difference
  heatwave_timeseries.png      daily area under heatwave
"""
import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from baywatch import config, ee_init, era5, heat, imd, verify  # noqa: E402

OUT = ROOT / "outputs"


def season(da, years):
    """Keep only the fetched season days of the requested years (so IMD matches ERA5 exactly)."""
    t = da.time.to_index()
    md = t.strftime("%m-%d")
    keep = t.year.isin(years) & (md >= config.FETCH_START_MMDD) & (md < config.FETCH_END_MMDD)
    return da.isel(time=keep)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--year", type=int, default=config.EVAL_YEAR)
    args = parser.parse_args()
    year = args.year
    years = list(range(config.CLIM_YEARS[0], config.CLIM_YEARS[1] + 1)) + [year]
    eval_slice = slice(f"{year}-{config.EVAL_START_MMDD}", f"{year}-{config.EVAL_END_MMDD}")
    OUT.mkdir(exist_ok=True)

    print("1/4 Fetching ERA5-Land Tmax on IMD-matching 1-degree cells (cached in data/era5/) ...")
    ee_init.init(high_volume=True)
    era = era5.to_dataarray(era5.fetch_years(years))
    lf = era5.land_fraction(era5.imd_cells())
    lf["lat"], lf["lon"] = lf["lat"].round(2), lf["lon"].round(2)
    land_frac = lf.set_index(["lat", "lon"])["land_frac"].to_xarray()

    print("2/4 Loading IMD gridded Tmax (downloads once into data/imd/) ...")
    obs = season(imd.load_tmax(config.CLIM_YEARS[0], year), years)

    era = era.reindex_like(obs)  # identical grid and time axes
    land_frac = land_frac.reindex_like(obs.isel(time=0, drop=True))
    coastal = heat.coastal_mask(land_frac.fillna(0))

    print("3/4 Applying the IMD heatwave rule to both datasets ...")
    results = {}
    for name, da in (("era5land", era), ("imd", obs)):
        clim = heat.doy_climatology(da)
        ev = da.sel(time=eval_slice)
        dep = heat.departure(ev, clim)
        hw, severe, any_hw = heat.imd_heatwave(ev, dep, coastal)
        results[name] = {"tmax": ev, "any": any_hw, "severe": severe}

    # Calibrated ERA5-Land (fitted on 1991-2020 only; 2024 stays out of sample)
    tmax_cal, dep_cal, scale = heat.calibrate_to_reference(era, obs, eval_slice)
    _, severe_cal, any_cal = heat.imd_heatwave(tmax_cal, dep_cal, coastal)
    results["era5land_calibrated"] = {"tmax": tmax_cal, "any": any_cal, "severe": severe_cal}

    valid = results["era5land"]["tmax"].notnull() & results["imd"]["tmax"].notnull()
    scores = {
        "period": f"{year}-{config.EVAL_START_MMDD} to {year}-{config.EVAL_END_MMDD}",
        "region_bbox": config.HEAT_BBOX,
        "grid": "IMD 1.0 degree",
        "n_cells": int(valid.any("time").sum()),
        "n_coastal_cells": int((coastal & valid.any("time")).sum()),
        "heatwave_or_severe": verify.contingency(results["era5land"]["any"], results["imd"]["any"], valid),
        "severe_only": verify.contingency(results["era5land"]["severe"], results["imd"]["severe"], valid),
        "tmax_era5land_vs_imd": verify.continuous(
            results["era5land"]["tmax"].where(valid), results["imd"]["tmax"].where(valid)
        ),
        "calibrated": {
            "method": "IMD normal + ERA5-Land departure x per-cell spread ratio, fitted on 1991-2020 Apr-Jun",
            "mean_spread_ratio_imd_over_era5land": float(scale.where(valid.any("time")).mean()),
            "heatwave_or_severe": verify.contingency(results["era5land_calibrated"]["any"], results["imd"]["any"], valid),
            "severe_only": verify.contingency(results["era5land_calibrated"]["severe"], results["imd"]["severe"], valid),
            "tmax_vs_imd": verify.continuous(tmax_cal.where(valid), results["imd"]["tmax"].where(valid)),
        },
    }
    (OUT / "heatwave_verification.json").write_text(json.dumps(scores, indent=2))

    print("4/4 Writing tables and figures ...")
    n_valid = valid.sum(["lat", "lon"])
    daily = pd.DataFrame({
        "pct_cells_hw_era5land": (results["era5land"]["any"].where(valid).sum(["lat", "lon"]) / n_valid * 100).to_series(),
        "pct_cells_hw_imd": (results["imd"]["any"].where(valid).sum(["lat", "lon"]) / n_valid * 100).to_series(),
        "pct_cells_hw_era5land_calibrated":
            (results["era5land_calibrated"]["any"].where(valid).sum(["lat", "lon"]) / n_valid * 100).to_series(),
    })
    daily.to_csv(OUT / "heatwave_daily.csv")

    days_era = results["era5land"]["any"].where(valid).sum("time").where(valid.any("time"))
    days_imd = results["imd"]["any"].where(valid).sum("time").where(valid.any("time"))
    vmax = float(max(days_era.max(), days_imd.max(), 1))
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), constrained_layout=True)
    for ax, da, title in ((axes[0], days_imd, "IMD (truth)"), (axes[1], days_era, "ERA5-Land")):
        im = da.plot(ax=ax, cmap="YlOrRd", vmin=0, vmax=vmax, add_colorbar=False)
        ax.set_title(f"Heatwave days, {year} Apr-Jun: {title}")
    fig.colorbar(im, ax=axes[:2], label="days")
    lim = float(max(abs((days_era - days_imd).min()), abs((days_era - days_imd).max()), 1))
    (days_era - days_imd).plot(ax=axes[2], cmap="RdBu_r", vmin=-lim, vmax=lim, cbar_kwargs={"label": "days"})
    axes[2].set_title("ERA5-Land minus IMD")
    fig.savefig(OUT / "heatwave_days_map.png", dpi=150)

    fig, ax = plt.subplots(figsize=(11, 4), constrained_layout=True)
    daily[["pct_cells_hw_era5land", "pct_cells_hw_imd", "pct_cells_hw_era5land_calibrated"]].plot(
        ax=ax, color=["tab:orange", "black", "tab:blue"], style=["-", "-", "--"])
    ax.set_ylabel("% of grid cells in heatwave")
    ax.set_title(f"Area under IMD-rule heatwave, East India (17-27N, 81-90E), {year}")
    ax.legend(["ERA5-Land (raw)", "IMD gridded (truth)", "ERA5-Land (calibrated)"])
    fig.savefig(OUT / "heatwave_timeseries.png", dpi=150)

    s = scores["heatwave_or_severe"]
    t = scores["tmax_era5land_vs_imd"]
    print("\n=== HEADLINE RESULT ===")
    print(f"Heatwave detection, ERA5-Land vs IMD ({scores['n_cells']} cells, {scores['period']}):")
    print(f"  POD = {s['POD']:.2f}  FAR = {s['FAR']:.2f}  CSI = {s['CSI']:.2f}  BIAS = {s['BIAS']:.2f}  HSS = {s['HSS']:.2f}")
    print(f"  Tmax: bias = {t['mean_bias']:+.2f} C, RMSE = {t['RMSE']:.2f} C, r = {t['pearson_r']:.2f}")
    c = scores["calibrated"]["heatwave_or_severe"]
    cs = scores["calibrated"]["severe_only"]
    r0 = scores["severe_only"]
    print(f"Calibrated (fitted on {config.CLIM_YEARS[0]}-{config.CLIM_YEARS[1]} only, mean spread ratio "
          f"{scores['calibrated']['mean_spread_ratio_imd_over_era5land']:.2f}):")
    print(f"  POD = {c['POD']:.2f}  FAR = {c['FAR']:.2f}  CSI = {c['CSI']:.2f}  BIAS = {c['BIAS']:.2f}  HSS = {c['HSS']:.2f}")
    print(f"  Severe only: FAR {r0['FAR']:.2f} -> {cs['FAR']:.2f}, BIAS {r0['BIAS']:.2f} -> {cs['BIAS']:.2f}")
    print("All outputs are in outputs/.")


if __name__ == "__main__":
    main()
