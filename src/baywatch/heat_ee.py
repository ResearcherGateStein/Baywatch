"""Server-side (Earth Engine) version of the IMD heatwave rule at ERA5-Land resolution (~11 km).

Used to make the map layer for the GEE App. The verified numbers come from heat.py
(on the IMD 1-degree grid); this layer is a screening-level visual.
Leap-year day-of-year offsets (at most 1 day) are ignored here.
"""
import ee

from . import config


def land_and_coastal(coast_km=50):
    img = ee.ImageCollection(config.ERA5_LAND_DAILY).first().select("temperature_2m_max")
    land = img.unmask(-9999).neq(-9999)
    coastal = land.Not().focalMax(coast_km * 1000, "circle", "meters").And(land)
    return land, coastal


def heatwave_days(year=config.EVAL_YEAR, region=None) -> ee.Image:
    """Count of IMD-rule heatwave days (with 2-day persistence) between EVAL_START and EVAL_END."""
    region = region or ee.Geometry.Rectangle(config.HEAT_BBOX, None, False)
    tmax_all = ee.ImageCollection(config.ERA5_LAND_DAILY).select("temperature_2m_max")
    clim_ic = tmax_all.filterDate(f"{config.CLIM_YEARS[0]}-01-01", f"{config.CLIM_YEARS[1] + 1}-01-01")
    land, coastal = land_and_coastal()
    base_thr = ee.Image(config.HW_PLAINS_MIN_C).where(coastal, config.HW_COASTAL_MIN_C)
    half = config.CLIM_WINDOW_DAYS // 2

    end = ee.Date(f"{year}-{config.EVAL_END_MMDD}").advance(1, "day")
    days = tmax_all.filterDate(f"{year}-{config.EVAL_START_MMDD}", end).sort("system:time_start")

    def flag(img):
        doy = img.date().getRelative("day", "year").add(1)
        normal = clim_ic.filter(ee.Filter.calendarRange(doy.subtract(half), doy.add(half), "day_of_year")).mean()
        t = img.subtract(273.15)
        dep = img.subtract(normal)
        departure_rule = t.gte(base_thr).And(dep.gte(config.HW_DEP_MIN))
        absolute_rule = t.gte(config.HW_ABS_C)
        return departure_rule.Or(absolute_rule).unmask(0).rename("hw").toByte()

    flags = days.map(flag).toList(400)
    n = flags.size()

    def persisted(i):
        i = ee.Number(i)
        cur = ee.Image(flags.get(i))
        prev = ee.Image(flags.get(i.subtract(1).max(0))).multiply(i.gt(0))
        nxt = ee.Image(flags.get(i.add(1).min(n.subtract(1)))).multiply(i.lt(n.subtract(1)))
        return cur.And(prev.Or(nxt))

    count = ee.ImageCollection(ee.List.sequence(0, n.subtract(1)).map(persisted)).sum()
    return count.updateMask(land).rename("hw_days").toInt16().clip(region)
