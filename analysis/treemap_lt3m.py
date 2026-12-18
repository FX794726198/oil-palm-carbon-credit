"""Sensitivity of plot carbon to the height given to GLCLU short-vegetation classes (<3 m): 0 m (main) vs 1.5 m."""
from paths import RES, COUNTRIES
from plots import treemap_points
import json, numpy as np, pandas as pd, shapely
from shapely.geometry import shape
from scipy.optimize import curve_fit
O = RES; A_N, B_N = 1.494, 1.107; RMID = 1.275
R = treemap_points()
gj = json.load(open(COUNTRIES)); R['iso'] = 'OTH'
for f in gj['features']:
    iso = f['properties'].get('ISO_A3') or f['properties'].get('ADM0_A3')
    if iso == 'IDN':
        g = shape(f['geometry']); m = shapely.contains_xy(g, R.lon.values, R.lat.values); R.loc[m, 'iso'] = iso
R = R[R.iso == 'IDN'].copy(); R['ha'] = 1.44 * np.cos(np.radians(R.lat))
R['ly'] = np.where(R.lossyear > 0, 2000 + R.lossyear, 0)
ff = np.where(R.FF == 15, 2015, 2000 + R.FF)
cons = ((R.FF == 15) & (R.ly <= 2015)) | ((R.FF >= 16) & (np.abs(ff - R.ly) <= 1))
M = R[(R.B == 1) & R.ly.between(2001, 2019) & cons & R.glclu_2020.notna()].copy(); M['a'] = 2020 - M.ly
def cr(a, hm, k, q_): return hm * (1 - np.exp(-k * a)) ** q_
ages = np.arange(0, 41) + 0.0; out = {}
out['share_lt3m_by_age'] = M.groupby('a').apply(lambda d: np.average(d.glclu_2020 == 0, weights=d.ha), include_groups=False).round(3).to_dict()
for lab, h0 in [('zero', 0.0), ('h1.5', 1.5), ('h2.0', 2.0)]:
    h = np.where(M.glclu_2020 == 0, h0, M.glclu_2020)
    g = M.assign(w=M.ha * h ** B_N).groupby('a').agg(sw=('w', 'sum'), sh=('ha', 'sum'), n=('ha', 'size'))
    g = g[(g.index >= 1) & (g.index <= 19)]
    p, _ = curve_fit(cr, g.index.values + 0.0, (g.sw / g.sh).values, p0=[25, .1, 1], sigma=1 / np.sqrt(g.n.values), maxfev=20000)
    C = A_N * cr(ages, *p) * RMID
    out[lab] = {'w5': round(float(np.interp(5, ages, C)), 1), 'w20': round(float(np.interp(20, ages, C)), 1), 'rot': round(float(np.interp(np.arange(25) + .5, ages, C).mean()), 1)}
print(json.dumps(out, indent=0)); json.dump(out, open(O + 'treemap_lt3m.json', 'w'), indent=1)
