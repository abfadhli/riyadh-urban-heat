/*
 * Dust-Heat Paradox Analysis for Riyadh
 *
 * Key Finding from Research Paper:
 * High dust levels (AOD) in Riyadh LOWER daytime surface temperatures
 * by scattering solar radiation, but INCREASE nighttime temperatures
 * by trapping heat (thermal blanketing effect).
 */

// ============================================================================
// SECTION 1: SETUP
// ============================================================================

var riyadhBounds = ee.Geometry.Point([46.6753, 24.7136]).buffer(50000);

// ============================================================================
// SECTION 2: LOAD MODIS AOD DATA
// ============================================================================

// Load MODIS Aerosol Optical Depth (MCD19A2)
var modisAOD = ee.ImageCollection('MODIS/061/MCD19A2_GRANULES')
  .filterBounds(riyadhBounds)
  .filterDate('2023-01-01', '2023-12-31')
  .select('Optical_Depth_047');

// Create monthly AOD composites
var months = ee.List.sequence(1, 12);
var monthlyAOD = ee.ImageCollection(months.map(function(month) {
  var filtered = modisAOD.filter(ee.Filter.calendarRange(month, month, 'month'));
  return filtered.median()
    .multiply(0.001) // Scale factor
    .set('month', month)
    .set('system:time_start', ee.Date.fromYMD(2023, month, 1).millis())
    .clip(riyadhBounds);
}));

// Annual composite for spatial analysis
var annualAOD = modisAOD.median().multiply(0.001).clip(riyadhBounds).rename('AOD');

// ============================================================================
// SECTION 3: LOAD LAND SURFACE TEMPERATURE (DAY AND NIGHT)
// ============================================================================

// MODIS LST provides both day and night observations
var modisLST = ee.ImageCollection('MODIS/061/MOD11A2')
  .filterBounds(riyadhBounds)
  .filterDate('2023-01-01', '2023-12-31');

// Extract day and night LST
var dayLST = modisLST.select('LST_Day_1km')
  .map(function(image) {
    return image.multiply(0.02).subtract(273.15) // Scale to Celsius
      .copyProperties(image, ['system:time_start']);
  });

var nightLST = modisLST.select('LST_Night_1km')
  .map(function(image) {
    return image.multiply(0.02).subtract(273.15)
      .copyProperties(image, ['system:time_start']);
  });

// Create monthly LST composites
var monthlyDayLST = ee.ImageCollection(months.map(function(month) {
  var filtered = dayLST.filter(ee.Filter.calendarRange(month, month, 'month'));
  return filtered.median()
    .set('month', month)
    .set('system:time_start', ee.Date.fromYMD(2023, month, 1).millis())
    .clip(riyadhBounds)
    .rename('Day_LST');
}));

var monthlyNightLST = ee.ImageCollection(months.map(function(month) {
  var filtered = nightLST.filter(ee.Filter.calendarRange(month, month, 'month'));
  return filtered.median()
    .set('month', month)
    .set('system:time_start', ee.Date.fromYMD(2023, month, 1).millis())
    .clip(riyadhBounds)
    .rename('Night_LST');
}));

// Annual composites
var annualDayLST = dayLST.median().clip(riyadhBounds).rename('Day_LST');
var annualNightLST = nightLST.median().clip(riyadhBounds).rename('Night_LST');

// Calculate diurnal temperature range (DTR)
var diurnalRange = annualDayLST.subtract(annualNightLST).rename('DTR');

// ============================================================================
// SECTION 4: AOD-LST CORRELATION ANALYSIS
// ============================================================================

// Sample points for correlation analysis
var combinedStack = annualAOD.addBands(annualDayLST).addBands(annualNightLST).addBands(diurnalRange);

var samples = combinedStack.sample({
  region: riyadhBounds,
  scale: 1000,
  numPixels: 2000,
  seed: 42,
  geometries: true
});

// Calculate correlation statistics
print('Sample Data:', samples.first());

// ============================================================================
// SECTION 5: TEMPORAL ANALYSIS - DUST EVENTS
// ============================================================================

// Identify high dust days (AOD > 0.5) and low dust days (AOD < 0.2)
var highDustDays = modisAOD.map(function(image) {
  var meanAOD = image.multiply(0.001).reduceRegion({
    reducer: ee.Reducer.mean(),
    geometry: riyadhBounds,
    scale: 1000,
    maxPixels: 1e9
  }).get('Optical_Depth_047');
  return image.set('mean_aod', meanAOD);
}).filter(ee.Filter.gt('mean_aod', 0.5));

var lowDustDays = modisAOD.map(function(image) {
  var meanAOD = image.multiply(0.001).reduceRegion({
    reducer: ee.Reducer.mean(),
    geometry: riyadhBounds,
    scale: 1000,
    maxPixels: 1e9
  }).get('Optical_Depth_047');
  return image.set('mean_aod', meanAOD);
}).filter(ee.Filter.lt('mean_aod', 0.2));

print('High Dust Days Count:', highDustDays.size());
print('Low Dust Days Count:', lowDustDays.size());

// ============================================================================
// SECTION 6: CREATE DUST CLASSIFICATION MAP
// ============================================================================

// Classify areas by typical dust accumulation patterns
var dustZones = annualAOD
  .where(annualAOD.lt(0.3), 1)   // Low dust zones
  .where(annualAOD.gte(0.3).and(annualAOD.lt(0.5)), 2)  // Moderate
  .where(annualAOD.gte(0.5), 3)  // High dust zones
  .rename('Dust_Zone');

// ============================================================================
// SECTION 7: VISUALIZATIONS
// ============================================================================

var aodVis = {
  min: 0.1,
  max: 0.8,
  palette: ['green', 'yellow', 'orange', 'red', 'purple']
};

var dayLSTVis = {
  min: 35,
  max: 55,
  palette: ['blue', 'cyan', 'green', 'yellow', 'orange', 'red']
};

var nightLSTVis = {
  min: 20,
  max: 35,
  palette: ['darkblue', 'blue', 'cyan', 'green', 'yellow', 'orange']
};

var dtrVis = {
  min: 10,
  max: 30,
  palette: ['blue', 'white', 'red']
};

Map.centerObject(riyadhBounds, 10);
Map.addLayer(annualAOD, aodVis, 'Annual AOD (2023)');
Map.addLayer(annualDayLST, dayLSTVis, 'Day LST (°C)');
Map.addLayer(annualNightLST, nightLSTVis, 'Night LST (°C)');
Map.addLayer(diurnalRange, dtrVis, 'Diurnal Temperature Range (°C)');
Map.addLayer(dustZones, {min: 1, max: 3, palette: ['green', 'yellow', 'red']}, 'Dust Zones', false);

// ============================================================================
// SECTION 8: CHARTS
// ============================================================================

// Monthly AOD trend
var aodTrendChart = ui.Chart.image.series({
  imageCollection: monthlyAOD,
  region: riyadhBounds,
  reducer: ee.Reducer.mean(),
  scale: 1000
}).setOptions({
  title: 'Monthly Aerosol Optical Depth - Riyadh 2023',
  hAxis: {title: 'Month'},
  vAxis: {title: 'AOD'},
  lineWidth: 2,
  pointSize: 5,
  colors: ['#8e44ad']
});

print(aodTrendChart);

// Monthly Day LST trend
var dayLSTChart = ui.Chart.image.series({
  imageCollection: monthlyDayLST,
  region: riyadhBounds,
  reducer: ee.Reducer.mean(),
  scale: 1000
}).setOptions({
  title: 'Monthly Daytime LST - Riyadh 2023',
  hAxis: {title: 'Month'},
  vAxis: {title: 'Temperature (°C)'},
  lineWidth: 2,
  pointSize: 5,
  colors: ['#e74c3c']
});

print(dayLSTChart);

// Monthly Night LST trend
var nightLSTChart = ui.Chart.image.series({
  imageCollection: monthlyNightLST,
  region: riyadhBounds,
  reducer: ee.Reducer.mean(),
  scale: 1000
}).setOptions({
  title: 'Monthly Nighttime LST - Riyadh 2023',
  hAxis: {title: 'Month'},
  vAxis: {title: 'Temperature (°C)'},
  lineWidth: 2,
  pointSize: 5,
  colors: ['#3498db']
});

print(nightLSTChart);

// AOD vs Day LST scatter plot
var aodDayLSTChart = ui.Chart.feature.byFeature({
  features: samples.limit(500),
  xProperty: 'AOD',
  yProperties: ['Day_LST']
}).setChartType('ScatterChart')
  .setOptions({
    title: 'AOD vs Daytime LST (Expected: Negative Correlation)',
    hAxis: {title: 'Aerosol Optical Depth'},
    vAxis: {title: 'Day LST (°C)'},
    pointSize: 3,
    colors: ['#e74c3c'],
    trendlines: {0: {type: 'linear', color: 'black', lineWidth: 2}}
  });

print(aodDayLSTChart);

// AOD vs Night LST scatter plot
var aodNightLSTChart = ui.Chart.feature.byFeature({
  features: samples.limit(500),
  xProperty: 'AOD',
  yProperties: ['Night_LST']
}).setChartType('ScatterChart')
  .setOptions({
    title: 'AOD vs Nighttime LST (Expected: Positive Correlation)',
    hAxis: {title: 'Aerosol Optical Depth'},
    vAxis: {title: 'Night LST (°C)'},
    pointSize: 3,
    colors: ['#3498db'],
    trendlines: {0: {type: 'linear', color: 'black', lineWidth: 2}}
  });

print(aodNightLSTChart);

// ============================================================================
// SECTION 9: QUANTIFY THE DUST-HEAT PARADOX
// ============================================================================

// Calculate statistics for high vs low dust conditions
var highDustStats = samples.filter(ee.Filter.gt('AOD', 0.5));
var lowDustStats = samples.filter(ee.Filter.lt('AOD', 0.2));

var highDustDayLST = highDustStats.aggregate_mean('Day_LST');
var lowDustDayLST = lowDustStats.aggregate_mean('Day_LST');
var highDustNightLST = highDustStats.aggregate_mean('Night_LST');
var lowDustNightLST = lowDustStats.aggregate_mean('Night_LST');

print('=== Dust-Heat Paradox Summary ===');
print('High Dust Day LST:', highDustDayLST);
print('Low Dust Day LST:', lowDustDayLST);
print('Daytime Cooling Effect of Dust:', ee.Number(lowDustDayLST).subtract(highDustDayLST));

print('High Dust Night LST:', highDustNightLST);
print('Low Dust Night LST:', lowDustNightLST);
print('Nighttime Warming Effect of Dust:', ee.Number(highDustNightLST).subtract(lowDustNightLST));

// ============================================================================
// SECTION 10: EXPORT
// ============================================================================

Export.table.toDrive({
  collection: samples,
  description: 'AOD_LST_Correlation_Data',
  folder: 'Riyadh_Thermal_Analysis',
  fileFormat: 'CSV'
});

Export.image.toDrive({
  image: combinedStack,
  description: 'Riyadh_AOD_LST_Stack',
  folder: 'Riyadh_Thermal_Analysis',
  region: riyadhBounds,
  scale: 1000,
  maxPixels: 1e13
});

print('====== Dust-Heat Paradox Analysis Complete ======');
print('Key Finding: Dust particles scatter incoming solar radiation during day (cooling)');
print('but trap outgoing thermal radiation at night (warming)');
