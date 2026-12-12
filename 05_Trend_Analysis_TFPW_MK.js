
// ================================================================
// MEAN ANNUAL NDVI TREND ANALYSIS — TFPW-MK + SEN'S SLOPE   (v3, annual)
//
// Same method as the seasonal v3 script, applied to ONE series per pixel:
// the mean annual NDVI of each calendar year, 2002-2022 (n = 21).
//   - Trend-free pre-whitening Mann-Kendall (TFPW-MK; Yue et al., 2002)
//     removes lag-1 serial correlation while retaining the trend.
//   - Classes by Kendall's tau:
//        Strong positive   tau >=  0.50   strong greening
//        Weak positive     0 < tau <  0.50   modest greening
//        Weak negative    -0.50 < tau < 0    modest browning
//        Strong negative   tau <= -0.50   strong browning
//   - Significance (|Z| > 1.96, p < 0.05) is reported separately for each class.
//   - Only pixels with a valid annual mean in all 21 years are analysed.
//
// Dataset: MODIS MOD13Q1 v6.1 (250 m, 16-day NDVI), SummaryQA <= 1
// Annual mean = mean of all valid 16-day NDVI values from 1 Jan to 31 Dec.
//
// TFPW procedure for each pixel (Yue et al., 2002):
//   1. Sen's slope b of the original series X_t (t = 0..n-1).
//   2. Detrend:        D_t = X_t - b*t
//   3. Lag-1 autocorrelation r1 of D_t.
//   4. Pre-whiten:     W_t = D_t - r1*D_(t-1)          (t = 1..n-1)
//   5. Add trend back: Y_t = W_t + b*t                  (n-1 = 20 values)
//   6. Mann-Kendall test on Y_t (n = 20).
// By default (ALWAYS_PREWHITEN = false) TFPW is used only where r1 is
// significant (two-sided 5%, Anderson limits); elsewhere the ordinary MK test
// on the original 21 values is used. The reported Sen's slope is always the
// slope of the ORIGINAL series.
// ================================================================

// ---------------------- REGION OF INTEREST: Eritrea ----------------------
var Eritrea = ee.FeatureCollection("projects/ee-zerommebye/assets/Eritrea");

// ---------------------- SETTINGS ----------------------
var YEAR_START = 2002;
var YEAR_END   = 2022;
var N_YEARS    = YEAR_END - YEAR_START + 1;   // 21
var Z_CRIT     = 1.96;                         // two-sided p < 0.05
var STRONG_TAU = 0.5;                          // strong/weak class limit
var ALWAYS_PREWHITEN = false;                  // false = conditional TFPW (Yue et al., 2002)

// Two-sided 5% limits for the lag-1 autocorrelation of a series of N values
// (Anderson, 1942): (-1 +/- 1.96*sqrt(N-2)) / (N-1)
var R1_LOWER = (-1 - Z_CRIT * Math.sqrt(N_YEARS - 2)) / (N_YEARS - 1);
var R1_UPPER = (-1 + Z_CRIT * Math.sqrt(N_YEARS - 2)) / (N_YEARS - 1);

var years = ee.List.sequence(YEAR_START, YEAR_END);

// ---------------------- MOD13Q1 NDVI, QA-MASKED, SCALED ----------------------
var modisNDVI = ee.ImageCollection('MODIS/061/MOD13Q1')
  .filterBounds(Eritrea.geometry())
  .filterDate(ee.Date.fromYMD(YEAR_START, 1, 1), ee.Date.fromYMD(YEAR_END + 1, 1, 1))
  .map(function(img) {
    var qa = img.select('SummaryQA');
    var goodQuality = qa.lte(1); // 0 = good, 1 = marginal; 2/3 (snow/cloud) excluded
    var ndvi = img.select('NDVI').multiply(0.0001).rename('NDVI');
    return ndvi.updateMask(goodQuality)
      .copyProperties(img, ['system:time_start']);
  });

// ---------------------- ANNUAL MEAN COMPOSITES ----------------------
// One image per calendar year = mean of all valid 16-day NDVI values (1 Jan - 31 Dec).
// Only pixels with a valid value in ALL N_YEARS years are kept, so n is identical
// for every pixel.
function buildAnnualCollection() {
  var imgs = years.map(function(y) {
    y = ee.Number(y);
    var start = ee.Date.fromYMD(y, 1, 1);
    var end   = ee.Date.fromYMD(y.add(1), 1, 1);
    return modisNDVI
      .filterDate(start, end)
      .mean()
      .rename('NDVI')
      .set('year', y)
      .set('system:time_start', start.millis())
      .clip(Eritrea);
  });
  var coll = ee.ImageCollection.fromImages(imgs);
  var complete = coll.count().eq(N_YEARS);
  return coll.map(function(img) { return img.updateMask(complete); });
}

// A single "season" label is kept so the helper functions below are shared
// with the seasonal script; all outputs are prefixed ANNUAL_.
var seasonNames = ['ANNUAL'];
var seasonalCollections = {ANNUAL: buildAnnualCollection()};

// ================================================================
// SEN'S SLOPE (median of pairwise slopes), NDVI per year
// ================================================================
function senSlope(collection) {
  var xy = collection.map(function(img) {
    var yr = ee.Image.constant(ee.Number(img.get('year'))).toFloat().rename('year');
    return yr.addBands(img.select('NDVI'));
  });
  return xy.reduce(ee.Reducer.sensSlope()).select('slope').rename('sen_slope');
}

// ================================================================
// MANN-KENDALL TEST (S, tau, Z, p) on an image collection with a 'year' property
// n is read from the collection, so it is 21 for the original series and
// 20 for the pre-whitened series.
// ================================================================
function mannKendall(collection) {
  var afterFilter = ee.Filter.lessThan({leftField: 'year', rightField: 'year'});
  var joined = ee.ImageCollection(ee.Join.saveAll('after').apply({
    primary: collection,
    secondary: collection,
    condition: afterFilter
  }));

  var mkSignCollection = ee.ImageCollection(joined.map(function(current) {
    var afterImages = ee.ImageCollection.fromImages(current.get('after'));
    return afterImages.map(function(afterImage) {
      return ee.Image(afterImage).subtract(ee.Image(current)).signum();
    });
  }).flatten());
  var S = mkSignCollection.reduce(ee.Reducer.sum()).rename('S');

  var n = ee.Number(collection.size());
  var nPairs = n.multiply(n.subtract(1)).divide(2);
  var varS = n.multiply(n.subtract(1)).multiply(n.multiply(2).add(5)).divide(18); // no tie correction
  var sqrtVarS = ee.Image.constant(varS.sqrt());

  var tau = S.divide(ee.Image.constant(nPairs)).rename('tau');

  var zPos = S.subtract(1).divide(sqrtVarS);
  var zNeg = S.add(1).divide(sqrtVarS);
  var Z = ee.Image(0).where(S.gt(0), zPos).where(S.lt(0), zNeg)
    .updateMask(S.mask()).rename('Z');
  var p = Z.abs().divide(Math.sqrt(2)).erfc().rename('p');   // two-sided, normal approximation

  return {S: S, tau: tau, Z: Z, p: p};
}

// ================================================================
// TREND-FREE PRE-WHITENING (Yue et al., 2002)
// Returns the lag-1 autocorrelation of the detrended series and the
// pre-whitened series with the trend added back (n-1 images).
// ================================================================
function tfpwSeries(collection, slope) {
  var list = collection.sort('year').toList(N_YEARS);
  var raw = [];
  var det = [];
  for (var i = 0; i < N_YEARS; i++) {
    var x = ee.Image(list.get(i)).select('NDVI');
    raw.push(x);
    det.push(x.subtract(slope.multiply(i)).rename('D'));   // D_t = X_t - b*t
  }

  // lag-1 autocorrelation of the detrended series
  var mean = ee.ImageCollection.fromImages(det).mean();
  var num = ee.Image(0);
  var den = ee.Image(0);
  for (var j = 0; j < N_YEARS; j++) {
    var dm = det[j].subtract(mean);
    den = den.add(dm.pow(2));
    if (j < N_YEARS - 1) {
      num = num.add(dm.multiply(det[j + 1].subtract(mean)));
    }
  }
  var r1 = num.divide(den.max(1e-12)).rename('r1');

  // pre-whiten and add the trend back: Y_t = (D_t - r1*D_(t-1)) + b*t
  var out = [];
  for (var k = 1; k < N_YEARS; k++) {
    var y = det[k].subtract(det[k - 1].multiply(r1)).add(slope.multiply(k))
      .rename('NDVI')
      .set('year', YEAR_START + k);
    out.push(y);
  }
  return {r1: r1, collection: ee.ImageCollection.fromImages(out)};
}

// ================================================================
// TFPW-MK FOR THE ANNUAL SERIES
// ================================================================
function trendTFPW(collection) {
  var slope = senSlope(collection);                 // slope of the original series
  var pw = tfpwSeries(collection, slope);

  var mkOrig  = mannKendall(collection);            // n = 21 (naive MK)
  var mkWhite = mannKendall(pw.collection);         // n = 20 (TFPW-MK)

  var acSignificant = pw.r1.lt(R1_LOWER).or(pw.r1.gt(R1_UPPER));
  var usePW = ALWAYS_PREWHITEN ? ee.Image(1).updateMask(pw.r1.mask()) : acSignificant;
  usePW = usePW.rename('tfpw_applied');

  var tau = mkOrig.tau.where(usePW, mkWhite.tau).rename('tau');
  var Z   = mkOrig.Z.where(usePW, mkWhite.Z).rename('Z');
  var p   = mkOrig.p.where(usePW, mkWhite.p).rename('p');
  var significant = Z.abs().gt(Z_CRIT).rename('significant');

  var senMasked = slope.updateMask(significant).updateMask(slope.neq(0)).rename('sen_slope_sig');

  return {
    tau: tau, Z: Z, p: p,
    significant: significant,
    significantNaive: mkOrig.Z.abs().gt(Z_CRIT).rename('significant_naive'),
    senSlope: slope,
    senSlopeSig: senMasked,
    r1: pw.r1,
    tfpwApplied: usePW
  };
}

var seasonalTrends = {};
seasonNames.forEach(function(s) {
  seasonalTrends[s] = trendTFPW(seasonalCollections[s]);
});

// ================================================================
// KENDALL-TAU CLASSES
//   0 = tau exactly 0 (no trend)
//   1 = Strong negative  (tau <= -0.50)  strong browning
//   2 = Weak negative    (-0.50 < tau < 0) modest browning
//   3 = Weak positive    (0 < tau < 0.50)  modest greening
//   4 = Strong positive  (tau >= 0.50)   strong greening
// ================================================================
function classifyTau(tau) {
  return ee.Image(0)
    .where(tau.lte(-STRONG_TAU), 1)
    .where(tau.gt(-STRONG_TAU).and(tau.lt(0)), 2)
    .where(tau.gt(0).and(tau.lt(STRONG_TAU)), 3)
    .where(tau.gte(STRONG_TAU), 4)
    .updateMask(tau.mask())
    .toByte();
}

var classNames = {1: 'strong_negative', 2: 'weak_negative', 3: 'weak_positive', 4: 'strong_positive'};

// ================================================================
// AREA STATISTICS (ANNUAL)
// ================================================================
function areaStats(trend, label, classImg) {
  var pa = ee.Image.pixelArea();
  var bands = [pa.rename('total_m2'),
               pa.updateMask(classImg.mask()).rename('classified_m2'),
               pa.updateMask(classImg.eq(0)).rename('tau_zero_m2'),
               pa.updateMask(trend.significant).rename('sig_m2'),
               pa.updateMask(trend.significantNaive).rename('sig_naive_m2'),
               pa.updateMask(trend.tfpwApplied).rename('tfpw_m2'),
               pa.updateMask(trend.significant.and(trend.tau.gt(0))).rename('sig_pos_m2'),
               pa.updateMask(trend.significant.and(trend.tau.lt(0))).rename('sig_neg_m2')];
  [1, 2, 3, 4].forEach(function(c) {
    bands.push(pa.updateMask(classImg.eq(c)).rename('c' + c + '_m2'));
    bands.push(pa.updateMask(classImg.eq(c).and(trend.significant)).rename('c' + c + '_sig_m2'));
  });
  var s = ee.Image.cat(bands).reduceRegion({
    reducer: ee.Reducer.sum(),
    geometry: Eritrea.geometry(),
    scale: 250,
    bestEffort: true,
    tileScale: 16,
    maxPixels: 1e13
  });
  var num = function(k) { return ee.Number(s.get(k)); };
  var tot = num('total_m2');
  var pct = function(k) { return num(k).divide(tot).multiply(100); };

  var props = {
    'season': label,
    'n_years_original': N_YEARS,
    'n_years_tfpw': N_YEARS - 1,
    'always_prewhiten': ALWAYS_PREWHITEN,
    'total_area_km2': tot.divide(1e6),
    'unclassified_percent_of_total': tot.subtract(num('classified_m2')).divide(tot).multiply(100),
    'tau_zero_percent_of_total': pct('tau_zero_m2'),
    'tfpw_applied_percent_of_total': pct('tfpw_m2'),
    'significant_percent_TFPW_MK': pct('sig_m2'),
    'significant_percent_naive_MK': pct('sig_naive_m2'),
    'sig_positive_percent_of_total': pct('sig_pos_m2'),
    'sig_negative_percent_of_total': pct('sig_neg_m2')
  };
  [1, 2, 3, 4].forEach(function(c) {
    var nm = classNames[c];
    props[nm + '_percent_of_total'] = pct('c' + c + '_m2');
    props[nm + '_significant_percent_of_total'] = pct('c' + c + '_sig_m2');
    props[nm + '_nonsignificant_percent_of_total'] =
      num('c' + c + '_m2').subtract(num('c' + c + '_sig_m2')).divide(tot).multiply(100);
    props[nm + '_significant_percent_of_class'] =
      num('c' + c + '_sig_m2').divide(num('c' + c + '_m2')).multiply(100);
  });
  return ee.Feature(null, props);
}

var classifiedImages = {};
var areaFeatures = [];
seasonNames.forEach(function(s) {
  var cls = classifyTau(seasonalTrends[s].tau).rename(s + '_tau_class');
  classifiedImages[s] = cls;
  areaFeatures.push(areaStats(seasonalTrends[s], s, cls));
});
var areaTable = ee.FeatureCollection(areaFeatures);

print('=== MEAN ANNUAL NDVI: TAU-CLASS AREA, SIGNIFICANCE AND TFPW DIAGNOSTICS ===', areaTable);

Export.table.toDrive({
  collection: areaTable,
  description: 'Eritrea_NDVI_Annual_TFPW_MK_TauClassArea_2002_2022',
  folder: 'EarthEngineExports',
  fileNamePrefix: 'Eritrea_NDVI_Annual_TFPW_MK_TauClassArea_2002_2022',
  fileFormat: 'CSV'
});

// ================================================================
// MAP PREVIEW (OFF BY DEFAULT: pairwise-derived layers are expensive to render)
// ================================================================
var PREVIEW_ON_MAP = false;
Map.centerObject(Eritrea, 7);
if (PREVIEW_ON_MAP) {
  seasonNames.forEach(function(s) {
    Map.addLayer(classifiedImages[s],
      {min: 0, max: 4, palette: ['d9d9d9', 'b2182b', 'ef8a62', '67a9cf', '2166ac']},
      'Mean annual NDVI tau class (0=none,1=strong neg,2=weak neg,3=weak pos,4=strong pos)');
  });
} else {
  Map.addLayer(Eritrea, {color: 'gray'}, 'Eritrea (set PREVIEW_ON_MAP = true for trend layers)');
}

// ================================================================
// EXPORTS
// ================================================================
// 1) Trend bands, 9 bands, all prefixed ANNUAL_:
//    tau, Z, p, significant (TFPW-MK), significant_naive, sen_slope, sen_slope_sig, r1, tfpw_applied
var exportBands = [];
seasonNames.forEach(function(s) {
  var t = seasonalTrends[s];
  var pre = s + '_';
  exportBands.push(
    t.tau.rename(pre + 'tau').toFloat(),
    t.Z.rename(pre + 'Z').toFloat(),
    t.p.rename(pre + 'p').toFloat(),
    t.significant.rename(pre + 'significant').toFloat(),
    t.significantNaive.rename(pre + 'significant_naive').toFloat(),
    t.senSlope.rename(pre + 'sen_slope').toFloat(),
    t.senSlopeSig.rename(pre + 'sen_slope_sig').toFloat(),
    t.r1.rename(pre + 'r1').toFloat(),
    t.tfpwApplied.rename(pre + 'tfpw_applied').toFloat()
  );
});
Export.image.toDrive({
  image: ee.Image.cat(exportBands).clip(Eritrea),
  description: 'Eritrea_NDVI_Annual_TFPW_MK_Sen_2002_2022',
  folder: 'EarthEngineExports',
  fileNamePrefix: 'Eritrea_NDVI_Annual_TFPW_MK_Sen_2002_2022',
  region: Eritrea.geometry(),
  scale: 250,
  crs: 'EPSG:4326',
  maxPixels: 1e13
});

// 2) Tau-class raster, 1 band (ANNUAL_tau_class); values 0-4 as defined above
var classBands = seasonNames.map(function(s) { return classifiedImages[s]; });
Export.image.toDrive({
  image: ee.Image.cat(classBands).clip(Eritrea),
  description: 'Eritrea_NDVI_Annual_TauClass_TFPW_2002_2022',
  folder: 'EarthEngineExports',
  fileNamePrefix: 'Eritrea_NDVI_Annual_TauClass_TFPW_2002_2022',
  region: Eritrea.geometry(),
  scale: 250,
  crs: 'EPSG:4326',
  maxPixels: 1e13
});

// ================================================================
// SUMMARY
// ================================================================
print('=== ANALYSIS COMPLETE (mean annual NDVI, TFPW-MK + tau classes) ===');
print('Dataset: MODIS MOD13Q1 v6.1 (250 m), QA-masked (SummaryQA <= 1); complete 21-year series only');
print('Period: ' + YEAR_START + '-' + YEAR_END + ' (n = ' + N_YEARS + '; n = ' + (N_YEARS - 1) + ' after pre-whitening)');
print('Method: ' + (ALWAYS_PREWHITEN ? 'TFPW-MK applied to every pixel'
  : 'TFPW-MK where lag-1 autocorrelation is significant, ordinary MK elsewhere') + '; Sen\'s slope from the original series');
print('Lag-1 autocorrelation limits (5%, two-sided): ' + R1_LOWER.toFixed(3) + ' to ' + R1_UPPER.toFixed(3));
print('Significance: |Z| > ' + Z_CRIT + ' (p < 0.05, normal approximation, no tie correction)');
print('Classes: 1 strong negative (tau <= -0.5), 2 weak negative, 3 weak positive, 4 strong positive (tau >= 0.5), 0 tau = 0');
