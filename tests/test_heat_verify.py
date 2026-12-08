"""Unit tests on synthetic data (no Earth Engine needed). Run: pytest -q"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from baywatch import heat, verify  # noqa: E402


def test_contingency_known_values():
    pred = np.array([1, 1, 0, 0, 1, 0, 0, 0], bool)
    obs = np.array([1, 0, 1, 0, 1, 0, 0, 0], bool)
    s = verify.contingency(pred, obs)
    assert (s["hits"], s["misses"], s["false_alarms"], s["correct_negatives"]) == (2, 1, 1, 4)
    assert np.isclose(s["POD"], 2 / 3)
    assert np.isclose(s["FAR"], 1 / 3)
    assert np.isclose(s["CSI"], 0.5)
    assert np.isclose(s["BIAS"], 1.0)


def test_contingency_respects_valid_mask():
    pred = np.array([1, 1, 0], bool)
    obs = np.array([1, 0, 0], bool)
    s = verify.contingency(pred, obs, valid=np.array([1, 0, 1], bool))
    assert s["n"] == 2 and s["false_alarms"] == 0


def test_noleap_doy():
    doy = heat.noleap_doy(pd.to_datetime(["2024-02-28", "2024-02-29", "2024-03-01", "2023-03-01"]))
    assert list(doy) == [59, 59, 60, 60]


def test_persistence_needs_two_days():
    m = xr.DataArray(np.array([0, 1, 0, 1, 1, 0, 1, 1, 1], bool), dims="time")
    assert list(heat.persist(m).values.astype(int)) == [0, 0, 0, 1, 1, 0, 1, 1, 1]


def _toy(tmax_values, normal=35.0, coastal=False):
    t = pd.date_range("2024-05-01", periods=len(tmax_values))
    tmax = xr.DataArray(np.array(tmax_values, float)[:, None, None], dims=("time", "lat", "lon"),
                        coords={"time": t, "lat": [20.5], "lon": [86.5]})
    dep = tmax - normal
    coast = xr.DataArray([[coastal]], dims=("lat", "lon"), coords={"lat": [20.5], "lon": [86.5]})
    return tmax, dep, coast


def test_imd_rule_plains_vs_coastal():
    # 39.8 C with +4.8 departure: not a heatwave in the plains (< 40 C) but yes on the coast (>= 37 C)
    tmax, dep, coast = _toy([39.8, 39.8, 30.0])
    _, _, any_plains = heat.imd_heatwave(tmax, dep, coast.copy(data=[[False]]))
    _, _, any_coast = heat.imd_heatwave(tmax, dep, coast.copy(data=[[True]]))
    assert any_plains.sum() == 0
    assert list(any_coast.values.ravel().astype(int)) == [1, 1, 0]


def test_imd_rule_severe_and_absolute():
    tmax, dep, coast = _toy([42.0, 42.0, 46.0, 47.5, 47.5], normal=35.0)  # departures 7, 7, 11, 12.5, 12.5
    hw, severe, any_hw = heat.imd_heatwave(tmax, dep, coast)
    assert any_hw.values.all()
    assert severe.values.all()  # all departures > 6.4
    tmax2, dep2, coast2 = _toy([45.5, 45.5], normal=44.0)  # departure 1.5 but >= 45 C absolute
    hw2, severe2, _ = heat.imd_heatwave(tmax2, dep2, coast2)
    assert hw2.values.all() and not severe2.values.any()


def test_climatology_and_departure_roundtrip():
    t = pd.date_range("1991-03-25", "2020-07-05", freq="D")
    t = t[(t.strftime("%m-%d") >= "03-25") & (t.strftime("%m-%d") < "07-06")]
    doy = heat.noleap_doy(t)
    values = 30 + 0.1 * doy  # smooth seasonal cycle, identical every year
    da = xr.DataArray(values[:, None, None], dims=("time", "lat", "lon"),
                      coords={"time": t, "lat": [20.5], "lon": [86.5]})
    clim = heat.doy_climatology(da)
    ev = da.sel(time=slice("2010-04-01", "2010-06-30"))
    dep = heat.departure(ev, clim)
    assert float(abs(dep).max()) < 1e-6  # a linear cycle survives a centred mean exactly


def test_area_weighted_binary():
    # 100 points per map class; map-dry covers 90% of the area, map-flood 10%
    m = [[80, 10], [20, 90]]  # rows = reference, cols = map
    r = verify.area_weighted_binary(m, 90.0, 10.0)
    p11, p10, p01 = 0.1 * 0.9, 0.9 * 0.2, 0.1 * 0.1
    assert np.isclose(r["precision_flood"], p11 / (p11 + p01))
    assert np.isclose(r["recall_flood"], p11 / (p11 + p10))   # far lower than the raw 90/110
    assert np.isclose(r["sample_recall"], 90 / 110)
    assert np.isclose(r["estimated_reference_flood_area_in_domain"], (p11 + p10) * 100)


def test_calibration_recovers_reference_spread():
    rng = np.random.default_rng(1)
    t = pd.date_range("1991-01-01", "2024-12-31", freq="D")
    doy = heat.noleap_doy(t)
    base = 34 + 5 * np.sin((doy - 60) / 120 * np.pi)
    anom = rng.normal(0, 2.0, len(t))
    ref = xr.DataArray((base + anom)[:, None, None], dims=("time", "lat", "lon"),
                       coords={"time": t, "lat": [20.5], "lon": [86.5]})
    model = ref.copy(data=(base - 1.0 + 1.5 * anom)[:, None, None])  # cold bias, 1.5x too much spread
    tcal, dcal, scale = heat.calibrate_to_reference(model, ref, slice("2024-04-01", "2024-06-30"))
    assert abs(float(scale.squeeze()) - 1 / 1.5) < 0.05
    ev = ref.sel(time=slice("2024-04-01", "2024-06-30"))
    assert float(abs(tcal - ev).mean()) < 0.3  # calibrated model now tracks the reference closely
