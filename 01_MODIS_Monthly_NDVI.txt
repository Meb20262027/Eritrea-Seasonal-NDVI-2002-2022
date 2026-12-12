// Define region of interest
var Eritrea = ee.FeatureCollection("projects/ee-zerommebye/assets/Eritrea");

// Define full time range
var startDate = '2002-12-01';
var endDate = '2022-02-28';

// Function to mask out poor-quality pixels using SummaryQA
function maskNDVI(image) {
  var qa = image.select('SummaryQA');
  var mask = qa.eq(0); // Keep only best-quality pixels
  return image.updateMask(mask)
              .select('NDVI')
              .multiply(0.0001)
              .copyProperties(image, ['system:time_start']);
}

// Load and filter MODIS NDVI for winter months: December–February
var winterNDVI = ee.ImageCollection('MODIS/006/MOD13Q1')
  .filterDate('2002-12-01', '2022-02-28')
  .filter(ee.Filter.calendarRange(12, 2, 'month')) // December to February
  .map(maskNDVI);

// Apply median filter to reduce noise
var smoothedNDVI = winterNDVI.median();

// Clip to Eritrea boundary
var meanWinterNDVI = smoothedNDVI.clip(Eritrea);

// Display on map
Map.centerObject(Eritrea, 6);
Map.addLayer(meanWinterNDVI, {min: -0.2, max: 0.9, palette: ['blue', 'white', 'green']}, 'Mean Winter NDVI (2002–2022, QA-filtered)');

// Print mean NDVI value over Eritrea
print('Mean Winter NDVI (2002–2022, QA-filtered):', meanWinterNDVI.reduceRegion({
  reducer: ee.Reducer.mean(),
  geometry: Eritrea.geometry(),
  scale: 500,
  maxPixels: 1e9
}));

// Export to Google Drive
Export.image.toDrive({
  image: meanWinterNDVI,
  description: 'Winter_MeanNDVI_2002_2022_QAFiltered',
  scale: 500,
  region: Eritrea.geometry(),
  maxPixels: 1e9,
  fileFormat: 'GeoTIFF'
});
