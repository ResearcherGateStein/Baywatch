"""Flood extent from Sentinel-1 SAR change detection, plus exposure and an accuracy check.

Method: calm water reflects radar away from the satellite, so it looks very dark.
Pixels that became much darker between a pre-event and post-event image are flagged
as new water, then false positives are removed (permanent water, steep slopes,
tiny isolated patches).

All functions build server-side Earth Engine objects; nothing here calls getInfo()
except `pass_counts`, `flood_stats` and `s2_accuracy_check`, which return small results.
"""
import ee

from . import config, verify

S1_ID = "COPERNICUS/S1_GRD"
JRC_GSW = "JRC/GSW1_4/GlobalSurfaceWater"
DEM_ID = "COPERNICUS/DEM/GLO30"
WORLDPOP_ID = "WorldPop/GP/100m/R2025A/v1/pop"  # replaced the deprecated WorldPop/GP/100m/pop
GAUL_L2 = "FAO/GAUL/2025/level2"  # replaced the deprecated 2015 version
S2_ID = "COPERNICUS/S2_SR_HARMONIZED"
CSPLUS_ID = "GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED"


def aoi_geometry(bbox=None) -> ee.Geometry:
    return ee.Geometry.Rectangle(bbox or config.FLOOD_AOI_BBOX, None, False)


def _s1(aoi, start, end, orbit_pass) -> ee.ImageCollection:
    return (
        ee.ImageCollection(S1_ID)
        .filterBounds(aoi)
        .filterDate(start, end)
        .filter(ee.Filter.eq("instrumentMode", "IW"))
        .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VH"))
        .filter(ee.Filter.eq("orbitProperties_pass", orbit_pass))
        .select("VH")
    )


def _empty_vh() -> ee.ImageCollection:
    """A fully masked dummy image, so an empty collection still composites to a masked image."""
    dummy = ee.Image.constant(0).toFloat().rename("VH").updateMask(ee.Image.constant(0))
    return ee.ImageCollection([dummy])


def permanent_water() -> ee.Image:
    # unmask(0) is essential: JRC is masked where water never occurs.
    return (
        ee.Image(JRC_GSW).select("seasonality").unmask(0).gte(config.PERM_WATER_MONTHS)
    )


def slope_deg() -> ee.Image:
    dem_ic = ee.ImageCollection(DEM_ID).select("DEM")
    dem = dem_ic.mosaic().setDefaultProjection(dem_ic.first().projection())
    return ee.Terrain.slope(dem)


def _pass_change(aoi, pre, post, orbit_pass, diff_db, abs_db) -> ee.Image:
    """Raw darkening mask (0/1) for ONE orbit direction. Pre and post never mix orbits."""
    before = _s1(aoi, *pre, orbit_pass).merge(_empty_vh()).median()
    after = _s1(aoi, *post, orbit_pass).merge(_empty_vh()).min()
    before = before.focalMedian(50, "circle", "meters")
    after = after.focalMedian(50, "circle", "meters")
    change = after.subtract(before).lt(diff_db).And(after.lt(abs_db))
    return change.unmask(0).rename("flood")


def s1_flood(
    aoi=None,
    pre=config.AMPHAN_PRE,
    post=config.AMPHAN_POST,
    diff_db=config.S1_DIFF_DB,
    abs_db=config.S1_ABS_DB,
    min_pixels=config.S1_MIN_PIXELS,
) -> ee.Image:
    """Flood extent (value 1, other pixels masked).

    Change detection runs separately for ascending and descending passes,
    and the results are combined, so pre/post images always share geometry.
    """
    aoi = aoi or aoi_geometry()
    asc = _pass_change(aoi, pre, post, "ASCENDING", diff_db, abs_db)
    desc = _pass_change(aoi, pre, post, "DESCENDING", diff_db, abs_db)
    flood = asc.max(desc)
    flood = flood.updateMask(permanent_water().Not()).updateMask(slope_deg().lt(config.MAX_SLOPE_DEG))
    flood = flood.selfMask()
    connected = flood.connectedPixelCount(25, False)
    flood = flood.updateMask(connected.gte(min_pixels))
    return flood.rename("flood").clip(aoi)


def pass_counts(aoi=None, pre=config.AMPHAN_PRE, post=config.AMPHAN_POST) -> dict:
    """Number of Sentinel-1 scenes per orbit direction and window (for the README/report)."""
    aoi = aoi or aoi_geometry()
    counts = {
        f"{p.lower()}_{name}": _s1(aoi, *win, p).size()
        for p in ("ASCENDING", "DESCENDING")
        for name, win in (("pre", pre), ("post", post))
    }
    return ee.Dictionary(counts).getInfo()


def districts(aoi=None, state_contains="Bengal") -> ee.FeatureCollection:
    """Indian districts (GAUL 2025) of the state whose name contains `state_contains`, touching the AOI."""
    aoi = aoi or aoi_geometry()
    return (
        ee.FeatureCollection(GAUL_L2)
        .filterBounds(aoi)
        .filter(ee.Filter.eq("ISO3_CODE", "IND"))
        .filter(ee.Filter.stringContains("GAUL1_NAME", state_contains))
    )


def population_2020() -> ee.Image:
    return (
        ee.ImageCollection(WORLDPOP_ID)
        .filter(ee.Filter.eq("country", "IND"))
        .filter(ee.Filter.eq("year", 2020))
        .first()
        .select("population")
    )


def flood_stats(flood: ee.Image, aoi=None, state_contains="Bengal") -> list[dict]:
    """Flooded area (km2) and population in flooded 100 m cells, per district (clipped to the AOI)."""
    aoi = aoi or aoi_geometry()
    dists = districts(aoi, state_contains).map(lambda f: f.intersection(aoi, ee.ErrorMargin(100)))
    area = flood.unmask(0).multiply(ee.Image.pixelArea()).divide(1e6).rename("flood_km2")
    pop = population_2020().updateMask(flood.unmask(0)).rename("pop_exposed")

    area_fc = area.reduceRegions(dists, ee.Reducer.sum().setOutputs(["flood_km2"]), scale=30, tileScale=4)
    pop_fc = pop.reduceRegions(dists, ee.Reducer.sum().setOutputs(["pop_exposed"]), scale=100, tileScale=4)

    area_rows = {f["properties"]["GAUL2_NAME"]: f["properties"].get("flood_km2", 0) for f in area_fc.getInfo()["features"]}
    pop_rows = {f["properties"]["GAUL2_NAME"]: f["properties"].get("pop_exposed", 0) for f in pop_fc.getInfo()["features"]}
    return [
        {"district": d, "flood_km2": round(area_rows[d] or 0, 2), "pop_exposed": int(round(pop_rows.get(d) or 0))}
        for d in sorted(area_rows)
    ]


def s2_water(aoi, window=config.S2_CHECK_WINDOW, index="mndwi", threshold=0.0, cs_threshold=0.6) -> ee.Image:
    """Independent reference: open water from cloud-free Sentinel-2 pixels.

    index="ndwi"  (green vs NIR, McFeeters) or "mndwi" (green vs SWIR, Xu; better for turbid flood water).
    """
    bands = {"ndwi": ["B3", "B8"], "mndwi": ["B3", "B11"]}[index]
    s2 = (
        ee.ImageCollection(S2_ID)
        .filterBounds(aoi)
        .filterDate(*window)
        .linkCollection(ee.ImageCollection(CSPLUS_ID), ["cs"])
        .map(lambda img: img.updateMask(img.select("cs").gte(cs_threshold)))
    )
    wi = s2.map(lambda img: img.normalizedDifference(bands).rename("wi")).median()
    return wi.gt(threshold).rename("s2_water")


def s2_accuracy_check(flood: ee.Image, aoi=None, n_per_class=500, seed=42,
                      pre_window=config.S2_PRE_WINDOW, **ref_kwargs) -> dict:
    """Check the S1 flood map against NEW water seen by Sentinel-2, with area-weighted metrics.

    Reference "flood" = water in cloud-free post-event S2 that was NOT water in pre-event S2.
    (Fish ponds, rivers and other water present before the cyclone are excluded from scoring,
    because the radar map is designed to find only new water.)

    Sampling is stratified by the map (n_per_class points in mapped-flood and mapped-dry).
    Because the mapped-dry stratum is far larger, raw sample counts overstate recall; the
    returned accuracy/precision/recall/F1 are therefore area-weighted estimates following
    Olofsson et al. (2014, Remote Sensing of Environment). Unweighted values are kept as sample_*.
    Caveat: S2 dates differ from S1 dates, so treat this as an approximate check.
    """
    aoi = aoi or aoi_geometry()
    window = ref_kwargs.pop("window", config.S2_CHECK_WINDOW)
    post = s2_water(aoi, window=window, **ref_kwargs)
    pre = s2_water(aoi, window=pre_window, **ref_kwargs)
    domain = (
        post.mask().And(pre.mask()).And(pre.Not())
        .And(permanent_water().Not()).And(slope_deg().lt(config.MAX_SLOPE_DEG))
    )
    pred = flood.unmask(0).rename("s1_flood").toInt()
    stack = pred.addBands(post.toInt()).updateMask(domain)
    pts = stack.stratifiedSample(
        numPoints=n_per_class, classBand="s1_flood", region=aoi, scale=30,
        seed=seed, geometries=True, tileScale=4,
    )
    matrix = pts.errorMatrix("s2_water", "s1_flood", [0, 1])  # rows = reference, cols = map
    areas = (
        ee.Image.pixelArea().divide(1e6).addBands(pred).updateMask(domain)
        .reduceRegion(ee.Reducer.sum().group(groupField=1, groupName="cls"), aoi,
                      scale=30, maxPixels=1e10, tileScale=4)
    )
    raw = ee.Dictionary({"matrix": matrix.array(), "n_points": pts.size(), "areas": areas}).getInfo()

    area = {int(g["cls"]): g["sum"] for g in raw["areas"]["groups"]}
    out = verify.area_weighted_binary(raw["matrix"], area.get(0, 0.0), area.get(1, 0.0))
    out["n_points"] = raw["n_points"]
    out["points"] = pts
    return out



def total_flood_km2(flood: ee.Image, aoi=None, state_contains="Bengal") -> float:
    """Total flooded km2 inside the AOI part of the state (one small server call)."""
    aoi = aoi or aoi_geometry()
    region = districts(aoi, state_contains).geometry().intersection(aoi, ee.ErrorMargin(100))
    area = flood.unmask(0).multiply(ee.Image.pixelArea()).divide(1e6).rename("km2")
    out = area.reduceRegion(ee.Reducer.sum(), region, scale=30, maxPixels=1e10, tileScale=4)
    return float(out.get("km2").getInfo() or 0)
