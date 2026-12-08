/**
 * BayWatch-EWS v0 - Google Earth Engine App
 * Paste into https://code.earthengine.google.com, set PROJECT below, click Run,
 * then Apps -> New App to publish a public link.
 * Needs the assets made by scripts/04_export_app_assets.py, shared as "Anyone can read".
 */

// ===== EDIT THESE =====
var PROJECT = 'your-project-id';
var EVAL_YEAR = 2024;
// Paste your real numbers from outputs/ after running the scripts:
var RESULTS_TEXT =
  'Amphan (May 2020) flood: __ km2 flooded, ~__ people in flooded cells. ' +
  'Check vs Sentinel-2: F1 = __.\n' +
  EVAL_YEAR + ' heatwave detection (ERA5-Land vs IMD): POD = __, FAR = __, CSI = __.';
// ======================

var root = 'projects/' + PROJECT + '/assets/';
var floodAoi = ee.Geometry.Rectangle([87.4, 21.5, 89.0, 22.9], null, false);
var heatBox = ee.Geometry.Rectangle([81, 17, 90, 27], null, false);

var flood = ee.Image(root + 'amphan_flood').selfMask();
var hwDays = ee.Image(root + 'hw_days_' + EVAL_YEAR);
var permWater = ee.Image('JRC/GSW1_4/GlobalSurfaceWater').select('seasonality')
  .unmask(0).gte(10).selfMask();
var pop = ee.ImageCollection('WorldPop/GP/100m/R2025A/v1/pop')
  .filter(ee.Filter.eq('country', 'IND')).filter(ee.Filter.eq('year', 2020))
  .first().select('population');
var districts = ee.FeatureCollection('FAO/GAUL/2025/level2')
  .filterBounds(heatBox)
  .filter(ee.Filter.eq('ISO3_CODE', 'IND'))
  .filter(ee.Filter.or(
    ee.Filter.stringContains('GAUL1_NAME', 'Bengal'),
    ee.Filter.stringContains('GAUL1_NAME', 'Odisha'),
    ee.Filter.stringContains('GAUL1_NAME', 'Orissa')));

var hwVis = {min: 0, max: 20, palette: ['ffffb2', 'fecc5c', 'fd8d3c', 'f03b20', 'bd0026']};
var popVis = {min: 0, max: 200, palette: ['000000', '6a51a3', 'fcfbfd']};

Map.setOptions('HYBRID');
Map.centerObject(floodAoi, 8);
Map.addLayer(pop.clip(heatBox), popVis, 'Population 2020 (WorldPop)', false);
Map.addLayer(hwDays, hwVis, 'Heatwave days Apr-Jun ' + EVAL_YEAR + ' (IMD rule, ERA5-Land)', true, 0.75);
Map.addLayer(permWater.clip(floodAoi), {palette: ['0b3d91']}, 'Permanent water (JRC)', false);
Map.addLayer(flood, {palette: ['00e5ff']}, 'Cyclone Amphan flood, May 2020 (Sentinel-1)');
Map.addLayer(districts.style({color: 'ffff00', fillColor: '00000000', width: 1}), {}, 'District boundaries');

// ----- Side panel -----
var panel = ui.Panel({style: {width: '340px', padding: '8px'}});
panel.add(ui.Label('BayWatch-EWS', {fontSize: '22px', fontWeight: 'bold'}));
panel.add(ui.Label('Extreme-weather monitoring for the Odisha-West Bengal coast, India', {fontSize: '13px'}));
panel.add(ui.Label(
  'Layers: Cyclone Amphan flood extent from Sentinel-1 SAR change detection; ' +
  'heatwave days from ERA5-Land using India Meteorological Department criteria; population exposure.',
  {fontSize: '12px', color: '555555'}));
panel.add(ui.Label('Results', {fontWeight: 'bold', margin: '10px 0 2px 8px'}));
panel.add(ui.Label(RESULTS_TEXT, {fontSize: '12px', whiteSpace: 'pre-wrap'}));

// Legend for heatwave days
function legendRow(color, text) {
  return ui.Panel([
    ui.Label('', {backgroundColor: '#' + color, padding: '8px', margin: '2px 6px 2px 8px'}),
    ui.Label(text, {margin: '4px 0', fontSize: '12px'})
  ], ui.Panel.Layout.Flow('horizontal'));
}
panel.add(ui.Label('Legend', {fontWeight: 'bold', margin: '10px 0 2px 8px'}));
panel.add(legendRow('00e5ff', 'Amphan flood water'));
panel.add(legendRow('ffffb2', '0-4 heatwave days'));
panel.add(legendRow('fd8d3c', '~10 heatwave days'));
panel.add(legendRow('bd0026', '20+ heatwave days'));

// Click inspector
var inspector = ui.Label('Click the map to inspect a location.', {fontSize: '12px', whiteSpace: 'pre-wrap'});
panel.add(ui.Label('Inspector', {fontWeight: 'bold', margin: '10px 0 2px 8px'}));
panel.add(inspector);

Map.onClick(function (coords) {
  inspector.setValue('Loading...');
  var pt = ee.Geometry.Point([coords.lon, coords.lat]);
  var stack = hwDays.rename('hw_days').unmask(-1)
    .addBands(flood.unmask(0).rename('flooded'))
    .addBands(pop.rename('pop'));
  stack.reduceRegion(ee.Reducer.first(), pt, 30).evaluate(function (v) {
    if (!v) { inspector.setValue('No data here.'); return; }
    var hw = v.hw_days === null || v.hw_days < 0 ? 'n/a' : v.hw_days;
    inspector.setValue(
      'Lat ' + coords.lat.toFixed(3) + ', Lon ' + coords.lon.toFixed(3) + '\n' +
      'Heatwave days (' + EVAL_YEAR + '): ' + hw + '\n' +
      'Flooded by Amphan: ' + (v.flooded === 1 ? 'yes' : 'no') + '\n' +
      'People in 100 m cell: ' + (v.pop === null ? 'n/a' : Math.round(v.pop)));
  });
});

panel.add(ui.Label('Source code (GitHub)', {fontSize: '12px'}, 'https://github.com/YOUR-USERNAME/baywatch-ews'));
ui.root.insert(0, panel);
