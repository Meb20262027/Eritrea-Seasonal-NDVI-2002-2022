
// ================================================================
// BIAS ONLY: MODIS NDVI vs MODIS EVI, and MODIS NDVI vs Landsat NDVI
// Region: Eritrea | Period: 2002-2022 | Annual mean + seasonal (DJF/MAM/JJA/SON)
// Bias = mean(MODIS_NDVI - other), computed region-wide AND as a per-pixel map.
// ================================================================

// ---------------------- REGION OF INTEREST ----------------------
var Eritrea = ee.FeatureCollection("projects/ee-zerommebye/assets/Eritrea");

var START_DATE = '2001-12-01'; // extended back to cover DJF for year 2002 (Dec 2001)
var END_DATE   = '2022-12-31';

// ================================================================
// 1. MODIS NDVI (MYD13Q1, Aqua)
// ================================================================
function maskModisIndex(bandName) {
  return function(image) {
    var qa = image.select('SummaryQA');
    var mask = qa.lte(1); // 0=good, 1=marginal kept; 2/3 (snow/cloud) excluded
    return image.select(bandName)
      .multiply(0.0001)
      .rename(bandName)
      .updateMask(mask)
      .copyProperties(image, ['system:time_start']);
  };
}

var modisNDVI = ee.ImageCollection('MODIS/061/MYD13Q1')
  .filterDate(START_DATE, END_DATE)
  .filterBounds(Eritrea)
  .map(maskModisIndex('NDVI'));

// ================================================================
// 2. MODIS EVI (MOD13Q1, Terra)
// ================================================================
var modisEVI = ee.ImageCollection('MODIS/061/MOD13Q1')
  .filterDate(START_DATE, END_DATE)
  .filterBounds(Eritrea)
  .map(maskModisIndex('EVI'));

// ================================================================
// 3. LANDSAT NDVI (L7 + L8 + L9)
// ================================================================
function maskL2Clouds(image) {
  var qa = image.select('QA_PIXEL');
  var cloudShadowBit = 1 << 4;
  var cloudBit = 1 << 3;
  var mask = qa.bitwiseAnd(cloudShadowBit).eq(0)
    .and(qa.bitwiseAnd(cloudBit).eq(0));
  return image.updateMask(mask);
}

function processL7(image) {
  var scaled = image.multiply(0.0000275).add(-0.2);
  var ndvi = scaled.normalizedDifference(['SR_B4', 'SR_B3']).rename('NDVI');
  return image.addBands(ndvi).select('NDVI').copyProperties(image, ['system:time_start']);
}

function processL8(image) {
  var scaled = image.multiply(0.0000275).add(-0.2);
  var ndvi = scaled.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI');
  return image.addBands(ndvi).select('NDVI').copyProperties(image, ['system:time_start']);
}

var l7 = ee.ImageCollection('LANDSAT/LE07/C02/T1_L2')
  .filterDate('2002-01-01', END_DATE).filterBounds(Eritrea)
  .map(maskL2Clouds).map(processL7);

var l8 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .filterDate('2002-01-01', END_DATE).filterBounds(Eritrea)
  .map(maskL2Clouds).map(processL8);

var l9 = ee.ImageCollection('LANDSAT/LC09/C02/T1_L2')
  .filterDate('2002-01-01', END_DATE).filterBounds(Eritrea)
  .map(maskL2Clouds).map(processL8);

var landsatNDVI = l7.merge(l8).merge(l9);

// ================================================================
// 4. PERIOD COMPOSITES (Annual + 4 seasons), clipped immediately
// ================================================================
function seasonFilter(season) {
  if (season === 'DJF') {
    return ee.Filter.or(ee.Filter.calendarRange(12, 12, 'month'), ee.Filter.calendarRange(1, 2, 'month'));
  } else if (season === 'MAM') {
    return ee.Filter.calendarRange(3, 5, 'month');
  } else if (season === 'JJA') {
    return ee.Filter.calendarRange(6, 8, 'month');
  } else {
    return ee.Filter.calendarRange(9, 11, 'month');
  }
}

var periods = ['Annual', 'DJF', 'MAM', 'JJA', 'SON'];

function periodMean(collection, period) {
  var filtered = (period === 'Annual')
    ? collection.filterDate('2002-01-01', END_DATE)
    : collection.filter(seasonFilter(period));
  // Clip immediately, before any reprojection/aggregation, to avoid
  // "Object too large" / "Reprojection output too large" errors.
  return filtered.mean().clip(Eritrea.geometry());
}

// ================================================================
// 5. RESAMPLE LANDSAT TO THE MODIS GRID
// ================================================================
var modisProjection = ee.ImageCollection('MODIS/061/MYD13Q1').first().projection();

function toModisGrid(img) {
  return img
    .setDefaultProjection({crs: 'EPSG:4326', scale: 30})
    .reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 1024})
    .reproject({crs: modisProjection})
    .clip(Eritrea.geometry());
}

// ================================================================
// 6. BIAS FUNCTION
// ================================================================
// Bias = mean(A - B). A = MODIS NDVI (anchor); B = MODIS EVI or Landsat NDVI.
function computeBias(imgA, imgB, comparisonLabel, periodLabel) {
  var diff = imgA.subtract(imgB).rename('bias');
  var stats = diff.reduceRegion({
    reducer: ee.Reducer.mean(),
    geometry: Eritrea.geometry(),
    scale: 250,
    bestEffort: true,
    tileScale: 16,
    maxPixels: 1e13
  });
  var bias = ee.Number(stats.get('bias'));
  return {
    feature: ee.Feature(null, {
      'Period': periodLabel,
      'Comparison': comparisonLabel,
      'Bias': bias
    }),
    diffImage: diff
  };
}

// ================================================================
// 7. RUN FOR EACH PERIOD
// ================================================================
var biasFeatures = [];
var biasMapsByPeriod = {};

periods.forEach(function(period) {
  var modisNdviComposite = periodMean(modisNDVI, period).reproject(modisProjection);
  var modisEviComposite  = periodMean(modisEVI, period).reproject(modisProjection);
  var landsatComposite   = toModisGrid(periodMean(landsatNDVI, period));

  var vsEvi = computeBias(modisNdviComposite, modisEviComposite, 'MODIS_NDVI_vs_MODIS_EVI', period);
  var vsLandsat = computeBias(modisNdviComposite, landsatComposite, 'MODIS_NDVI_vs_Landsat_NDVI', period);

  biasFeatures.push(vsEvi.feature, vsLandsat.feature);

  biasMapsByPeriod[period] = ee.Image.cat([
    vsEvi.diffImage.toFloat().rename('MODIS_vs_EVI_bias'),
    vsLandsat.diffImage.toFloat().rename('MODIS_vs_Landsat_bias')
  ]).clip(Eritrea);
});

var biasTable = ee.FeatureCollection(biasFeatures);
print('=== BIAS: MODIS NDVI vs MODIS EVI, and MODIS NDVI vs Landsat NDVI ===', biasTable);

Export.table.toDrive({
  collection: biasTable,
  description: 'Eritrea_Bias_MODIS_vs_EVI_Landsat_2002_2022',
  folder: 'EarthEngineExports',
  fileNamePrefix: 'Eritrea_Bias_MODIS_vs_EVI_Landsat_2002_2022',
  fileFormat: 'CSV'
});

// ================================================================
// 8. EXPORT SPATIAL BIAS MAPS (one 2-band image per period)
// ================================================================
periods.forEach(function(period) {
  Export.image.toDrive({
    image: biasMapsByPeriod[period],
    description: 'Eritrea_BiasMap_' + period + '_2002_2022',
    folder: 'EarthEngineExports',
    fileNamePrefix: 'Eritrea_BiasMap_' + period + '_2002_2022',
    region: Eritrea.geometry(),
    scale: 500,
    crs: 'EPSG:4326',
    maxPixels: 1e13
  });
});

// ================================================================
// MAP PREVIEW — OFF BY DEFAULT
// ================================================================
// The reduceResolution->reproject chain used for Landsat is fine for batch
// export but not for live Map tiles (see prior "Object too large" /
// "Reprojection output too large" errors). Rely on the exported GeoTIFFs
// instead. Uncomment ONE line below only if you want a quick spot-check.
var PREVIEW_ON_MAP = false;
Map.centerObject(Eritrea, 6);
if (PREVIEW_ON_MAP) {
  // Map.addLayer(biasMapsByPeriod['Annual'].select('MODIS_vs_Landsat_bias'), {min:-0.3,max:0.3,palette:['red','white','blue']}, 'Annual: MODIS vs Landsat Bias');
} else {
  Map.addLayer(Eritrea, {color: 'gray'}, 'Eritrea (boundary only)');
}

// ================================================================
// FINAL SUMMARY
// ================================================================
print('=== BIAS ANALYSIS COMPLETE ===');
print('Bias = mean(MODIS_NDVI - other), region-wide over Eritrea');
print('Exports: 1 CSV table (Bias by period x comparison), 5 bias-map rasters (one per period)');
