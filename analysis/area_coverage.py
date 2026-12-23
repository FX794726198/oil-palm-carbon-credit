"""Coverage of the DeDuCE oil palm ledger by the satellite sample: attributed area by country and year against sampled
oil palm on forest cleared in the same year (all loss classes and primary-forest loss only) -> results/coverage_country_year.csv."""
import json, numpy as np, pandas as pd
from shapely.geometry import shape, Point
from shapely.strtree import STRtree
from paths import CELLS, DEDUCE, RES, COUNTRIES

H = pd.read_csv(CELLS + 'tiles_heights.csv')
F = json.load(open(COUNTRIES))['features']
geoms = [shape(f['geometry']) for f in F]; iso = [f['properties']['ISO_A3'] if f['properties']['ISO_A3'] != '-99' else f['properties']['ADM0_A3'] for f in F]
tree = STRtree(geoms)
cells = H[['x', 'y']].drop_duplicates().copy()
def country(x, y):
    p = Point(x + 0.5, y + 0.5); hit = [i for i in tree.query(p) if geoms[i].contains(p)]
    if hit: return iso[hit[0]]
    i = tree.nearest(p); return iso[i]
cells['iso'] = [country(x, y) for x, y in zip(cells.x, cells.y)]
H = H.merge(cells, on=['x', 'y'])
H['cls'] = np.select([H.code.between(1, 24), H.code.between(101, 124), H.code.between(201, 224)], ['primary', 'other', 'sparse'], 'none')
H['year'] = 2000 + (H.code % 100)
P = pd.read_parquet(DEDUCE + 'deduce_v21_oilpalm.parquet')
x = H[H['mask'].isin(['palm_ind', 'palm_sh']) & (H.cls != 'none')]
s = x.groupby(['iso', 'year', 'cls']).pv.sum().unstack('cls').fillna(0) * 0.09     # 30 m pixels -> ha
d = P.groupby(['iso', 'year']).agg(area=('area', 'sum'), q=('q', 'mean'))
M = d.join(s, how='outer').fillna(0).reset_index(); M['crop'] = 'palm'
M['sample_all'] = M[['primary', 'other', 'sparse']].sum(axis=1)
M.to_csv(RES + 'coverage_country_year.csv', index=False)
m = M[M.year <= 2019]
g = m.groupby('iso')[['area', 'primary', 'sample_all']].sum().sort_values('area', ascending=False)
g['cov_all'] = g.sample_all / g.area; g['cov_prim'] = g.primary / g.area
print('DeDuCE 2001-19 area %.0f kha, sample all %.0f kha, primary %.0f kha' % (g.area.sum() / 1e3, g.sample_all.sum() / 1e3, g.primary.sum() / 1e3))
print(g.head(12).round(2).to_string())
