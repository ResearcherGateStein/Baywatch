# BayWatch-EWS: Flood and Heatwave Monitoring for the Bay of Bengal Coast

**A Google Earth Engine and Python framework that maps cyclone flooding and detects heatwaves on India's east coast, and measures how often it is right against independent observations.**

**Project website: https://greatestansh.github.io/Baywatch/**

Built and verified on **Cyclone Amphan (May 2020)** and the **April–June 2024 heatwaves** over West Bengal, Odisha and neighbouring East India.

![Heatwave days, IMD vs ERA5-Land](outputs/heatwave_days_map.png)

## Key results

| | Result |
|---|---|
| Amphan flood extent (West Bengal part of study area) | **2,228 km²** mapped from Sentinel-1 radar |
| Residents in flooded 100 m cells | **~448,000** (WorldPop 2020, R2025A, settlement-constrained) |
| Most affected district | Purba Medinipur: 1,095 km², ~268,000 residents |
| Flood map vs Sentinel-2 new water (area-weighted, independent test points) | precision **0.69**, recall **0.42–0.50** |
| 2024 heatwave episodes detected by ERA5-Land | **3 of 3** |
| Heatwave detection vs IMD (6,097 cell-days) | POD 0.61, FAR 0.48, HSS 0.54 |
| After calibration (fitted on 1991–2020 only) | severe-heatwave FAR **0.83 → 0.52**, frequency bias 3.11 → 0.85, Tmax RMSE 1.86 → 1.21 °C |

## What it does

| Module | Method | Data |
|---|---|---|
| Flood extent | Sentinel-1 VH change detection, run separately per orbit direction (change < −2 dB and post-event VH < −18 dB); permanent water, slopes > 5° and patches < 8 pixels removed | Sentinel-1 GRD, JRC Global Surface Water, Copernicus DEM |
| Flood exposure | Flooded area and residents per district | WorldPop R2025A, FAO GAUL 2025 |
| Flood accuracy | Stratified points checked against *new* water in cloud-free Sentinel-2 (MNDWI, pre-event water excluded); area-weighted estimates (Olofsson et al. 2014); thresholds tuned on one draw of points and scored on a fresh one | Sentinel-2 SR + Cloud Score+ |
| Heatwave detection | IMD criteria: Tmax ≥ 40 °C plains / 37 °C coast with departure ≥ 4.5 °C (severe > 6.4 °C), or ≥ 45 °C absolute; 2 consecutive days; 1991–2020 day-of-year normals | ERA5-Land daily |
| Heatwave verification | Day-by-day, cell-by-cell comparison with IMD gridded Tmax on matching 1° cells (17–27°N, 81–90°E) | IMD via `imdlib` |
| Calibration | IMD normal + ERA5-Land departure scaled to IMD's spread, per cell, fitted on 1991–2020 and tested on 2024 | ERA5-Land, IMD |

## Findings worth knowing

- **ERA5-Land swings too much, not too hot.** It runs ~0.9 °C cooler than IMD but its daily departures are ~19% larger, so it over-warned severe heatwaves 3×. Calibration fixes this without losing overall skill; remaining errors are timing (±1–2 days) and placement.
- **The flood map's errors are spatial.** On the southern Purba Medinipur coast 90% of flagged flood is confirmed but much shallow flooding in rice fields is missed (it scatters radar brightly). In the 24 Parganas only ~42% is confirmed; a working hypothesis is fish ponds and wetlands missing from the permanent-water mask.
- **The reference is as uncertain as the map.** MNDWI and NDWI disagree ~5× on how much new water Sentinel-2 saw (≈1,900–2,200 vs ≈350–420 km² in the same 11,000 km² check area), so optical references cannot pin SAR flood accuracy down precisely.
- **Unweighted accuracy misleads.** Without area weighting, recall looked like ~0.85 for every threshold; the weighted estimates show the real trade-off.

## Repository layout

```
src/baywatch/   config.py (all settings) · flood.py · heat.py · heat_ee.py · era5.py · imd.py · verify.py · ee_init.py
scripts/        01_check_setup · 02_amphan_flood · 03_heatwave_verification · 04_export_app_assets · 05_flood_sensitivity
app/app.js      Earth Engine App (flood, heatwave-day and population layers, click inspector)
docs/           project website (GitHub Pages)
tests/          unit tests for the heatwave rule, calibration and scoring (no Earth Engine needed)
outputs/        result tables and figures
```

## Quickstart

```bash
pip install -r requirements.txt
cp .env.example .env            # set EE_PROJECT=<your noncommercial Earth Engine Cloud project>
python -c "import ee; ee.Authenticate()"
python scripts/01_check_setup.py
python scripts/03_heatwave_verification.py   # first run downloads ERA5-Land and IMD (10–30 min, cached)
python scripts/02_amphan_flood.py
python scripts/05_flood_sensitivity.py       # threshold sensitivity table
python scripts/04_export_app_assets.py       # then publish app/app.js as an Earth Engine App
pytest -q
```

## Limitations

- The IMD heatwave rule is station-based; it is applied to 1° grid cells as an approximation, without IMD's two-station requirement, and it ignores humidity.
- Radar change detection misses flooding under crops, mangroves and buildings.
- Sentinel-2 references are from days after the radar images, when some water had drained.
- "Residents in flooded cells" understates people affected; neighbouring villages are not counted.

## Roadmap

1. 1–15 day exceedance probabilities for heavy rain and heatwave from the ECMWF AIFS ensemble (open data) and Google WeatherNext where access is granted, verified with Brier skill score and reliability diagrams.
2. Humid-heat index from ERA5-Land dew point.
3. Flood susceptibility with Random Forest / XGBoost and spatially blocked cross-validation; aquaculture mask for the 24 Parganas.
4. Drought (SPI, VHI, SMAP soil moisture) and cyclone exposure from IBTrACS.

## Data and credits

Copernicus Sentinel-1/-2 (ESA), ERA5-Land (ECMWF / Copernicus C3S), JRC Global Surface Water, Copernicus DEM, WorldPop, FAO GAUL, Google Cloud Score+, and IMD gridded data via IMDLIB (Nandi, Patel & Swain 2024). Processing on Google Earth Engine.

Olofsson, P. et al. (2014). Good practices for estimating area and assessing accuracy of land change. *Remote Sensing of Environment*, 148, 42–57.

## Author

Anshul Gupta · IIT Kharagpur · anshul.guptafcs@google.com
