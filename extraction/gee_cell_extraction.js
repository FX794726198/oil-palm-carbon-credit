// Google Earth Engine (Code Editor) extraction of the 1-degree cell summaries in data/cells/.
// The extraction was run interactively in the Code Editor; this file collects its image definitions, masks and reducers.
// Outputs (Export.table.toDrive) have the columns of data/cells/prefilter (box, x, y, palm, palm_l),
// tiles_heights.csv (box, x, y, mask, code, p, pv, m, mv) and tiles_gedi.csv (box, x, y, mask, prod, code, s1, s2, n).
//
// code (per 30 m pixel): 1-24  loss year 2001-2024 on primary humid tropical forest
//                        101-124 loss year on other forest with >= 50% tree cover in 2000
//                        201-224 loss year on sparser tree cover
//                        0     no loss 2001-2024

// ---------------------------------------------------------------- inputs
var bp = ee.ImageCollection('BIOPAMA/GlobalOilPalm/v1').select('classification').mosaic().unmask(0);   // 1 industrial, 2 smallholder
var gfc = ee.Image('UMD/hansen/global_forest_change_2024_v1_12');
var ly = gfc.select('lossyear'), tc = gfc.select('treecover2000');
var pf = ee.ImageCollection('UMD/GLAD/PRIMARY_HUMID_TROPICAL_FORESTS/v1').mosaic().select(0).unmask(0).gt(0);
var code = ee.Image(0)
  .where(ly.gt(0).and(pf), ly)
  .where(ly.gt(0).and(pf.not()).and(tc.gte(50)), ly.add(100))
  .where(ly.gt(0).and(pf.not()).and(tc.lt(50)), ly.add(200)).rename('code');
var MASKS = {palm_ind: bp.eq(1), palm_sh: bp.eq(2)};

// Landsat-GEDI canopy height for 2019 (Potapov et al. 2021; values above 60 m excluded) and Meta 1 m canopy height (Tolan et al. 2024)
var pot = ee.ImageCollection('users/potapovpeter/GEDI_V27').mosaic().select(0);
var potv = pot.updateMask(pot.lte(60));
var meta = ee.ImageCollection('projects/meta-forest-monitoring-okw37/assets/CanopyHeight').mosaic().select('cover_code');
var HIMG = ee.Image.cat([potv.unmask(0).rename('p'), potv.mask().gt(0).unmask(0).rename('pv'),
                         meta.unmask(0).rename('m'), meta.mask().gt(0).unmask(0).rename('mv'), code]);
var RED_H = ee.Reducer.sum().repeat(4).group({groupField: 4, groupName: 'code'});

// GEDI L4A footprint biomass, April 2019 - March 2023, quality filtered
var L4 = ee.ImageCollection('LARSE/GEDI/GEDI04_A_002_MONTHLY').filterDate('2019-04-01', '2023-04-01')
  .map(function (im) {
    var q = im.select('l4_quality_flag').eq(1).and(im.select('degrade_flag').eq(0)).and(im.select('sensitivity').gt(0.95));
    var a = im.select('agbd');
    return ee.Image.cat([a.rename('agbd'), a.multiply(a).rename('agbd2'), ee.Image(1).rename('n4')]).updateMask(q);
  }).mosaic();
var GIMG = L4.addBands(code);
var RED_G = ee.Reducer.sum().repeat(3).group({groupField: 3, groupName: 'code'});

// ---------------------------------------------------------------- 1. prefilter: oil palm area per 1-degree cell (km2)
// palm = mapped oil palm; palm_l = mapped oil palm on land with forest loss in 2001-2019. Cells with palm_l >= 20 km2 form the sample.
var BOXES = {sumatra_pen: [95, -6, 106, 6], borneo: [108, -4, 119, 7], thai_s: [99, 6, 103, 8], mainland: [97, 8, 108, 23], vn_ch: [108, 8, 110, 17],
  wafr: [-9, 4, 1, 9], cafr: [9, -5, 16, 7], nga: [3, 4, 9, 8], guinea: [-15, 7, -9, 12], newguinea: [130, -11, 152, -1], sulawesi: [118, -6, 126, 2],
  phil: [117, 5, 127, 19], java: [106, -9, 116, -6], andes: [-81, -14, -69, 12], camerica: [-92, 7, -77, 18], para: [-56, -6, -46, 1],
  bahia: [-41, -17, -38, -12], amazon_w: [-69, -12, -60, -6], drc: [16, -6, 31, 5], car: [16, 5, 24, 8], eafr: [29, -2, 39, 10]};
var A = ee.Image.pixelArea().divide(1e6);
var palm = bp.eq(1).or(bp.eq(2)), lossOK = ly.gte(1).and(ly.lte(19));
var AREA = ee.Image.cat([A.updateMask(palm).rename('palm'), A.updateMask(palm.and(lossOK)).rename('palm_l')]);
var cellsAll = [];
Object.keys(BOXES).forEach(function (b) {
  var bb = BOXES[b];
  for (var x = bb[0]; x < bb[2]; x++) for (var y = bb[1]; y < bb[3]; y++)
    cellsAll.push(ee.Feature(ee.Geometry.Rectangle([x, y, x + 1, y + 1]), {box: b, x: x, y: y}));
});
// 250 m in the first pass; borneo, thai_s, mainland, wafr, cafr, nga and drc were rerun at 300 m and those values kept
var prefilter = AREA.reduceRegions({collection: ee.FeatureCollection(cellsAll), reducer: ee.Reducer.sum(), scale: 250, tileScale: 4})
  .map(function (f) { return f.setGeometry(null); });
Export.table.toDrive({collection: prefilter, description: 'prefilter', fileFormat: 'CSV'});

// ---------------------------------------------------------------- 2. heights and 3. GEDI biomass per cell, mask and code
// CELLS: the selected cells (data/cells/tiles_sel.csv uploaded as a table asset; box = three-letter box prefix as in tiles_heights.csv)
var CELLS = ee.FeatureCollection('users/<your_user>/tiles_sel');
function rows(img, red, scale, tileScale, maskName, props) {
  return CELLS.map(function (c) {
    var x = ee.Number(c.get('x')), y = ee.Number(c.get('y'));
    var geom = ee.Geometry.Rectangle([x, y, x.add(1), y.add(1)]);
    var g = ee.List(img.updateMask(MASKS[maskName]).reduceRegion({reducer: red, geometry: geom, scale: scale, maxPixels: 1e10, tileScale: tileScale}).get('groups'));
    return ee.FeatureCollection(g.map(function (d) {
      d = ee.Dictionary(d); var s = ee.List(d.get('sum'));
      var p = {box: ee.String(c.get('box')).slice(0, 3), x: x, y: y, mask: maskName, code: d.get('code')};
      props.forEach(function (k, i) { p[k] = s.get(i); });
      return ee.Feature(null, p);
    }));
  }).flatten();
}
var heights = rows(HIMG, RED_H, 30, 4, 'palm_ind', ['p', 'pv', 'm', 'mv']).merge(rows(HIMG, RED_H, 30, 4, 'palm_sh', ['p', 'pv', 'm', 'mv']));
Export.table.toDrive({collection: heights, description: 'tiles_heights', fileFormat: 'CSV', selectors: ['box', 'x', 'y', 'mask', 'code', 'p', 'pv', 'm', 'mv']});
var gedi = rows(GIMG, RED_G, 25, 8, 'palm_ind', ['s1', 's2', 'n']).merge(rows(GIMG, RED_G, 25, 8, 'palm_sh', ['s1', 's2', 'n']))
  .map(function (f) { return f.set('prod', 4); });
Export.table.toDrive({collection: gedi, description: 'tiles_gedi', fileFormat: 'CSV', selectors: ['box', 'x', 'y', 'mask', 'prod', 'code', 's1', 's2', 'n']});
