// ================================================================
// RMSE ONLY: MODIS NDVI vs MODIS EVI, and MODIS NDVI vs Landsat NDVI
// Region: Eritrea | Period: 2002-2022 | Annual mean + seasonal (DJF/MAM/JJA/SON)
// RMSE = sqrt(mean((MODIS_NDVI - other)^2)), computed region-wide.
// A per-pixel squared-error map is also exported as a spatial diagnostic
// (this is the local contribution to RMSE, not a full multi-sample RMSE
// per pixel, since each period is a single long-term mean composite).
// ================================================================

// ---------------------- REGION OF INTEREST ----------------------
var Eritrea = ee.FeatureCollection("projects/ee-zerommebye/assets/Eritrea");

var START_DATE = '2001-12-01';
var END_DATE   = '2022-12-31';

// ================================================================
// 1. MODIS NDVI (MYD13Q1, Aqua)
// ================================================================
function maskModisIndex(bandName) {
  return function(image) {
    var qa = image.select('SummaryQA');
    var mask = qa.lte(1);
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
// 6. RMSE FUNCTION
// ================================================================
// RMSE = sqrt(mean((A - B)^2)). A = MODIS NDVI (anchor); B = MODIS EVI or Landsat NDVI.
function computeRMSE(imgA, imgB, comparisonLabel, periodLabel) {
  var sqDiff = imgA.subtract(imgB).pow(2).rename('sqDiff');
  var stats = sqDiff.reduceRegion({
    reducer: ee.Reducer.mean(),
    geometry: Eritrea.geometry(),
    scale: 250,
    bestEffort: true,
    tileScale: 16,
    maxPixels: 1e13
  });
  var rmse = ee.Number(stats.get('sqDiff')).sqrt();
  return {
    feature: ee.Feature(null, {
      'Period': periodLabel,
      'Comparison': comparisonLabel,
      'RMSE': rmse
    }),
    sqDiffImage: sqDiff
  };
}

// ================================================================
// 7. RUN FOR EACH PERIOD
// ================================================================
var rmseFeatures = [];
var sqDiffMapsByPeriod = {};

periods.forEach(function(period) {
  var modisNdviComposite = periodMean(modisNDVI, period).reproject(modisProjection);
  var modisEviComposite  = periodMean(modisEVI, period).reproject(modisProjection);
  var landsatComposite   = toModisGrid(periodMean(landsatNDVI, period));

  var vsEvi = computeRMSE(modisNdviComposite, modisEviComposite, 'MODIS_NDVI_vs_MODIS_EVI', period);
  var vsLandsat = computeRMSE(modisNdviComposite, landsatComposite, 'MODIS_NDVI_vs_Landsat_NDVI', period);

  rmseFeatures.push(vsEvi.feature, vsLandsat.feature);

  sqDiffMapsByPeriod[period] = ee.Image.cat([
    vsEvi.sqDiffImage.toFloat().rename('MODIS_vs_EVI_sqDiff'),
    vsLandsat.sqDiffImage.toFloat().rename('MODIS_vs_Landsat_sqDiff')
  ]).clip(Eritrea);
});

var rmseTable = ee.FeatureCollection(rmseFeatures);
print('=== RMSE: MODIS NDVI vs MODIS EVI, and MODIS NDVI vs Landsat NDVI ===', rmseTable);

Export.table.toDrive({
  collection: rmseTable,
  description: 'Eritrea_RMSE_MODIS_vs_EVI_Landsat_2002_2022',
  folder: 'EarthEngineExports',
  fileNamePrefix: 'Eritrea_RMSE_MODIS_vs_EVI_Landsat_2002_2022',
  fileFormat: 'CSV'
});

// ================================================================
// 8. EXPORT SPATIAL SQUARED-ERROR MAPS (one 2-band image per period)
// ================================================================
// These show WHERE the error contribution is largest (local (A-B)^2), a
// useful diagnostic even though the overall RMSE figure itself is a single
// region-wide scalar per period/comparison, in the CSV above.
periods.forEach(function(period) {
  Export.image.toDrive({
    image: sqDiffMapsByPeriod[period],
    description: 'Eritrea_SqDiffMap_' + period + '_2002_2022',
    folder: 'EarthEngineExports',
    fileNamePrefix: 'Eritrea_SqDiffMap_' + period + '_2002_2022',
    region: Eritrea.geometry(),
    scale: 500,
    crs: 'EPSG:4326',
    maxPixels: 1e13
  });
});

// ================================================================
// MAP PREVIEW — OFF BY DEFAULT
// ================================================================
var PREVIEW_ON_MAP = false;
Map.centerObject(Eritrea, 6);
if (PREVIEW_ON_MAP) {
  // Map.addLayer(sqDiffMapsByPeriod['Annual'].select('MODIS_vs_Landsat_sqDiff'), {min:0,max:0.1,palette:['white','orange','red']}, 'Annual: MODIS vs Landsat Squared Error');
} else {
  Map.addLayer(Eritrea, {color: 'gray'}, 'Eritrea (boundary only)');
}

// ================================================================
// FINAL SUMMARY
// ================================================================
print('=== RMSE ANALYSIS COMPLETE ===');
print('RMSE = sqrt(mean((MODIS_NDVI - other)^2)), region-wide over Eritrea');
print('Exports: 1 CSV table (RMSE by period x comparison), 5 squared-error-map rasters (one per period)');
