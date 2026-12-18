"""Same cells and clearing cohorts: Potapov 2019 Landsat-GEDI height (growth-model input) vs GLCLU 2020 height on matched TreeMap plots."""
from paths import RES, COUNTRIES
from plots import treemap_points
from growth_model import load_posterior
import numpy as np, pandas as pd, json
O = RES
R = treemap_points()
R['ly'] = np.where(R.lossyear > 0, 2000 + R.lossyear, 0)
ff = np.where(R.FF == 15, 2015, 2000 + R.FF)
cons = ((R.FF == 15) & (R.ly <= 2015)) | ((R.FF >= 16) & (np.abs(ff - R.ly) <= 1))
M = R[(R.B == 1) & R.ly.between(2001, 2018) & cons & R.glclu_2020.notna()].copy()
M['x'] = np.floor(M.lon).astype(int); M['y'] = np.floor(M.lat).astype(int); M['lyc'] = M.ly - 2000
g = M.groupby(['x', 'y', 'lyc']).agg(hg=('glclu_2020', 'mean'), hg15=('glclu_2015', 'mean'), ng=('glclu_2020', 'size')).reset_index()
P = load_posterior('palm_pot')['data']
P = P[P.box.isin(['sum', 'bor', 'phi'])][['x', 'y', 'ly', 'h', 'n', 'age', 'region']].rename(columns={'ly': 'lyc'})
J = P.merge(g, on=['x', 'y', 'lyc']); J = J[(J.ng >= 30)]
w = np.minimum(J.n, J.ng)
out = {'n_cohorts': int(len(J)), 'n_cells': int(J.groupby(['x', 'y']).ngroups),
       'ratio_glclu_pot_w': float(np.average(J.hg, weights=w) / np.average(J.h, weights=w))}
J['ab'] = pd.cut(J.age, [0, 5, 10, 18], labels=['1-5', '6-10', '11-18'])
out['by_age'] = J.groupby('ab', observed=True).apply(lambda d: pd.Series({'pot': np.average(d.h, weights=np.minimum(d.n, d.ng)), 'glclu': np.average(d.hg, weights=np.minimum(d.n, d.ng)), 'k': len(d)}), include_groups=False).round(2).to_dict()
out['spearman'] = float(J[['h', 'hg']].corr('spearman').iloc[0, 1])
print(json.dumps(out, indent=1)); J.to_csv(O + 'treemap_vs_pot.csv', index=False)
