"""Figure data for matched plots: TreeMap lag histogram, matched area per 0.5-degree cell, carbon by age (2020 and earlier epochs), production systems."""
from paths import RES, COUNTRIES
from plots import treemap_points
import json, numpy as np, pandas as pd, shapely
from shapely.geometry import shape
O = RES; A_N, B_N, RMID = 1.494, 1.107, 1.275
R = treemap_points()
gj = json.load(open(COUNTRIES)); R['iso'] = 'OTH'
for f in gj['features']:
    iso = f['properties'].get('ISO_A3') or f['properties'].get('ADM0_A3')
    if iso in ('IDN', 'MYS'):
        g = shape(f['geometry']); m = shapely.contains_xy(g, R.lon.values, R.lat.values); R.loc[m, 'iso'] = iso
R = R[R.iso.isin(['IDN', 'MYS'])].copy(); R['ha'] = 1.44 * np.cos(np.radians(R.lat))
R['ly'] = np.where(R.lossyear > 0, 2000 + R.lossyear, 0)
ff = np.where(R.FF == 15, 2015, 2000 + R.FF); yy = np.where(R.YY == 15, 2015, 2000 + R.YY)
q = (R.B == 1) & (R.FF.between(16, 21))
lag = pd.DataFrame({'lag': (yy - ff)[q], 'sys': np.where(R.A[q] == 1, 'ind', 'sh')})
lag.groupby('sys').lag.value_counts(normalize=True).unstack(0).fillna(0).to_csv(O + 'tm_lag_hist.csv')
lag.lag.value_counts(normalize=True).sort_index().to_csv(O + 'tm_lag_hist_all.csv')
cons = ((R.FF == 15) & (R.ly <= 2015)) | ((R.FF >= 16) & (np.abs(ff - R.ly) <= 1))
M = R[(R.B == 1) & R.ly.between(2001, 2019) & cons].copy()
M['gx'] = np.floor(M.lon * 2) / 2; M['gy'] = np.floor(M.lat * 2) / 2
M.groupby(['gx', 'gy', 'iso']).ha.sum().reset_index().to_csv(O + 'tm_matched_cells.csv', index=False)
rows = []
for y in (2005, 2010, 2015, 2020):
    d = M[(M.iso == 'IDN') & (M.ly < y) & M[f'glclu_{y}'].notna()].assign(a=lambda z: y - z.ly)
    g = d.groupby('a').apply(lambda z: pd.Series({'c': A_N * RMID * np.average(z[f'glclu_{y}'] ** B_N, weights=z.ha), 'h': np.average(z[f'glclu_{y}'], weights=z.ha), 'n': len(z)}), include_groups=False)
    rows.append(g.reset_index().assign(epoch=y))
pd.concat(rows).to_csv(O + 'tm_carbon_by_age.csv', index=False)
M['age'] = 2020 - M.ly; d = M[M.glclu_2020.notna()].copy(); d['sys'] = np.where(d.A == 1, 'ind', 'sh'); d['cx'] = np.floor(d.lon).astype(int); d['cy'] = np.floor(d.lat).astype(int)
cnt = d.groupby(['cx', 'cy', 'sys']).size().unstack('sys').fillna(0); common = cnt[(cnt.ind >= 200) & (cnt.sh >= 200)].index
d = d.set_index(['cx', 'cy']).loc[common].reset_index()
d.groupby(['sys', 'age']).apply(lambda z: pd.Series({'h': np.average(z.glclu_2020, weights=z.ha), 'c': A_N * RMID * np.average(z.glclu_2020 ** B_N, weights=z.ha), 'n': len(z)}), include_groups=False).reset_index().to_csv(O + 'tm_prodsys_by_age.csv', index=False)
print(lag.groupby('sys').lag.describe()); print(len(common))
