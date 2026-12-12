// ============================================================
// Mean seasonal MODIS NDVI for Eritrea (2002–2022), QA-filtered
// Seasons: winter = Dec(t-1)+Jan+Feb(t); spring = Mar–May;
//          summer = Jun–Aug; autumn = Sep–Nov
// ============================================================

var Eritrea = ee.FeatureCollection('projects/ee-zerommebye/assets/Eritrea');
var region = Eritrea.geometry();

var YEAR_START = 2002;
var YEAR_END = 2022;
// Dec of (YEAR_START-1) to Dec 1 of YEAR_END (end exclusive), so winter of
// year t = Dec(t-1) + Jan–Feb(t) and Dec 2022 is excluded
var START = (YEAR_START - 1) + '-12-01';
var END = YEAR_END + '-12-01';

// ---- QA masking: SummaryQA 0 (good) and 1 (marginal) kept ----
function maskNDVI(image) {
  var qa = image.select('SummaryQA');
  var good = qa.gte(0).and(qa.lte(1));
  return image.select('NDVI').multiply(0.0001)
              .updateMask(good)
              .copyProperties(image, ['system:time_start']);
}

var ndvi = ee.ImageCollection('MODIS/061/MOD13Q1')
  .filterDate(START, END)
  .map(maskNDVI);

// ---- Season definitions ----
var seasons = [
  {name: 'winter', label: 'Winter (DJF)', startMonth: 12, yearOffset: -1,
   filter: ee.Filter.or(ee.Filter.calendarRange(12, 12, 'month'),
                        ee.Filter.calendarRange(1, 2, 'month'))},
  {name: 'spring', label: 'Spring (MAM)', startMonth: 3, yearOffset: 0,
   filter: ee.Filter.calendarRange(3, 5, 'month')},
  {name: 'summer', label: 'Summer (JJA)', startMonth: 6, yearOffset: 0,
   filter: ee.Filter.calendarRange(6, 8, 'month')},
  {name: 'autumn', label: 'Autumn (SON)', startMonth: 9, yearOffset: 0,
   filter: ee.Filter.calendarRange(9, 11, 'month')}
];

var palette = ['#ffffe5', '#c7e9b4', '#41ab5d', '#006837'];
var vis = {min: 0, max: 0.5, palette: palette};
var projection = ndvi.first().projection();

Map.centerObject(Eritrea, 6);

var nationalMeans = {};

// ---- 1. Long-term mean NDVI map for each season (mean of all valid composites) ----
seasons.forEach(function (s) {
  var meanImg = ndvi.filter(s.filter).mean().clip(region);

  Map.addLayer(meanImg, vis, 'Mean NDVI ' + s.label + ' ' + YEAR_START + '–' + YEAR_END);

  nationalMeans[s.name] = meanImg.reduceRegion({
    reducer: ee.Reducer.mean(),
    geometry: region,
    scale: 250,
    maxPixels: 1e13
  }).get('NDVI');

  Export.image.toDrive({
    image: meanImg,
    description: 'MeanNDVI_' + s.name + '_' + YEAR_START + '_' + YEAR_END + '_QA01',
    scale: 250,
    crs: projection.crs(),
    region: region,
    maxPixels: 1e13,
    fileFormat: 'GeoTIFF'
  });
});

print('National mean NDVI, long-term, by season:', nationalMeans);

// ---- 2. Annual national-mean series for each season (21 values per season) ----
var years = ee.List.sequence(YEAR_START, YEAR_END);
var seriesAll = ee.FeatureCollection([]);

seasons.forEach(function (s) {
  var fc = ee.FeatureCollection(years.map(function (y) {
    y = ee.Number(y);
    var start = ee.Date.fromYMD(y.add(s.yearOffset), s.startMonth, 1);
    var end = start.advance(3, 'month');
    var sub = ndvi.filterDate(start, end);
    var m = sub.mean().reduceRegion({
      reducer: ee.Reducer.mean(),
      geometry: region,
      scale: 250,
      maxPixels: 1e13
    }).get('NDVI');
    return ee.Feature(null, {
      season: s.name,
      year: y,
      meanNDVI: m,
      nComposites: sub.size()
    });
  }));
  seriesAll = seriesAll.merge(fc);
});

print('Seasonal national-mean series (first rows):', seriesAll.limit(10));

Export.table.toDrive({
  collection: seriesAll,
  description: 'Seasonal_national_mean_NDVI_' + YEAR_START + '_' + YEAR_END,
  fileFormat: 'CSV',
  selectors: ['season', 'year', 'meanNDVI', 'nComposites']
});
