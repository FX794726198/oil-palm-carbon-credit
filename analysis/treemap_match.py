"""Matched conversion plots (TreeMap old-growth forest -> oil palm by 2024, Hansen loss year, GLCLU heights 2000-2020):
matched area by year against the DeDuCE ledger, same-plot height and carbon curves, the Indonesian directly attributed ledger
recomputed with the same-plot curve, cohort carbon in 2020, and industrial vs smallholder plantations within common cells."""
from paths import RES, COUNTRIES
from plots import treemap_points
import json, numpy as np, pandas as pd, shapely
from shapely.geometry import shape
from scipy.optimize import curve_fit
O = RES; C2 = 44 / 12 / 1e6; A_N, B_N = 1.494, 1.107
R = treemap_points()
gj = json.load(open(COUNTRIES))
R['iso'] = 'OTH'
for f in gj['features']:
    iso = f['properties'].get('ISO_A3') or f['properties'].get('ADM0_A3')
    if iso in ('IDN', 'MYS', 'BRN'):
        g = shape(f['geometry']); m = shapely.contains_xy(g, R.lon.values, R.lat.values); R.loc[m, 'iso'] = iso
R = R[R.iso.isin(['IDN', 'MYS'])].copy()
R['ha'] = 1.44 * np.cos(np.radians(R.lat))                   # 12 x 12 pixels of 10 m
R['ly'] = np.where(R.lossyear > 0, 2000 + R.lossyear, 0)
R['cx'] = np.floor(R.lon).astype(int); R['cy'] = np.floor(R.lat).astype(int)
R['isl'] = np.where(R.lon < 106, 'Sumatra', 'Borneo')
ff = np.where(R.FF == 15, 2015, 2000 + R.FF)
cons = ((R.FF == 15) & (R.ly <= 2015)) | ((R.FF >= 16) & (np.abs(ff - R.ly) <= 1))
M = R[(R.B == 1) & R.ly.between(2001, 2019) & cons].copy()          # matched: old-growth forest in 2000, cleared 2001-2019, oil palm by 2024
M['age'] = 2020 - M.ly
out = {'n_points': int(len(R)), 'n_matched': int(len(M)), 'B1_share_loss_consistent': float(cons[(R.B == 1) & R.ly.between(2001, 2019)].mean())}
# ---- area against the ledger
X = pd.read_parquet(O + 'ledger_rows.parquet'); X = X[(X.scope == 'palm') & X.iso.isin(['IDN', 'MYS'])]
led = X.groupby(['iso', 'year', 'stratum']).area.sum().unstack('stratum').fillna(0)
mat = M.groupby(['iso', 'ly']).ha.sum(); mat.index.names = ['iso', 'year']
A = led.join(mat.rename('matched'), how='left').fillna(0); A = A[A.index.get_level_values('year') <= 2019]
A.to_csv(O + 'treemap_area_by_year.csv')
for iso in ['IDN', 'MYS']:
    a = A.loc[iso]; out[f'{iso}_matched_kha'] = float(a.matched.sum() / 1e3); out[f'{iso}_direct_kha'] = float(a.direct.sum() / 1e3)
    out[f'{iso}_matched_share_of_direct'] = float(a.matched.sum() / a.direct.sum())
# overlap with the growth-curve cells
cells = pd.read_csv(O + 'palm_cells_carbon.csv')[['x', 'y']].drop_duplicates()
key = set(zip(cells.x, cells.y)); M['incell'] = [(x, y) in key for x, y in zip(M.cx, M.cy)]
out['matched_share_in_palm_cells'] = float(np.average(M.incell, weights=M.ha))
# ---- heights and carbon on the same plots
def cr(a, hm, k, q): return hm * (1 - np.exp(-k * a)) ** q
def curve(df):
    df = df[df.glclu_2020.notna()]
    g = df.groupby('age').apply(lambda d: pd.Series({'hb': np.average(d.glclu_2020 ** B_N, weights=d.ha), 'h': np.average(d.glclu_2020, weights=d.ha), 'n': len(d)}), include_groups=False)
    g = g[(g.index >= 1) & (g.index <= 19) & (g.n >= 30)]
    p, _ = curve_fit(cr, g.index.values, g.hb.values, p0=[25, 0.1, 1.0], sigma=1 / np.sqrt(g.n.values), maxfev=20000)
    return g, p
ages = np.arange(0, 41) + 0.0
def stocks(p, scale=1.0):
    C = A_N * cr(ages, *p) * scale
    at = lambda a: np.interp(a, ages, C)
    return {'w5': at(5), 'w20': at(20), 'rot': at(np.arange(25) + 0.5).mean(), 'c25': at(25)}, C
RMID = 1.275
res = {}
for nm, d in [('IDN', M[M.iso == 'IDN']), ('MYS', M[M.iso == 'MYS']), ('IDN_Sumatra', M[(M.iso == 'IDN') & (M.isl == 'Sumatra')]),
              ('IDN_Kalimantan', M[(M.iso == 'IDN') & (M.isl == 'Borneo')]), ('all', M)]:
    g, p = curve(d); s, C = stocks(p, RMID)
    res[nm] = {k: float(v) for k, v in s.items()}; res[nm]['n'] = int(len(d)); res[nm]['h_age'] = g.h.round(2).to_dict()
    res[nm]['c_obs_age'] = (A_N * g.hb * RMID).round(2).to_dict()
out['curves'] = res
# longitudinal: the same plots followed through 2005-2020
lon = []
for y in (2005, 2010, 2015, 2020):
    d = M[(M.iso == 'IDN') & (M.ly < y) & M[f'glclu_{y}'].notna()]; d = d.assign(a=y - d.ly)
    g = d.groupby('a').apply(lambda q: pd.Series({'h': np.average(q[f'glclu_{y}'], weights=q.ha), 'c': A_N * RMID * np.average(q[f'glclu_{y}'] ** B_N, weights=q.ha), 'n': len(q)}), include_groups=False)
    g['epoch'] = y; lon.append(g.reset_index())
L = pd.concat(lon); L.to_csv(O + 'treemap_longitudinal_IDN.csv', index=False)
# cohort carbon in 2020 (observed on the plots, no model)
M['coh'] = pd.cut(M.ly, [2000, 2005, 2010, 2015, 2019], labels=['2001–2005', '2006–2010', '2011–2015', '2016–2019'])
coh = M[(M.iso == 'IDN') & M.glclu_2020.notna()].groupby('coh', observed=True).apply(lambda d: pd.Series({'C2020': A_N * RMID * np.average(d.glclu_2020 ** B_N, weights=d.ha), 'kha': d.ha.sum() / 1e3}), include_groups=False)
out['cohort_C2020_IDN'] = coh.round(2).to_dict()
# ---- uncertainty: cluster bootstrap over 1-degree cells x conversion parameters, Indonesian directly attributed ledger rows
F = None
rng = np.random.default_rng(5); NB = 1000
idn = M[M.iso == 'IDN']; cl = idn.groupby(['cx', 'cy']).size().index.to_list(); gi = idn.groupby(['cx', 'cy']).indices
x = X[(X.iso == 'IDN') & (X.stratum == 'direct')]
a = x.area.values; b0 = (x.em + x.peat).sum(); b1 = b0 + (a * (x.S - 41.0)).sum() * C2
yrs = x.year.values
boot = {w: [] for w in ['w5', 'w20', 'rot', 'real']}; stk = {w: [] for w in ['w5', 'w20', 'rot']}
for b in range(NB):
    pick = rng.integers(0, len(cl), len(cl)); idx = np.concatenate([gi[cl[i]] for i in pick])
    try: g, p = curve(idn.iloc[idx])
    except Exception: continue
    sc = np.exp(rng.normal(0, 0.2)) * rng.uniform(1.20, 1.35)
    s, C = stocks(p, sc)
    for w in ['w5', 'w20', 'rot']:
        net = b0 + (a * x.S.values).sum() * C2 - a.sum() * s[w] * C2; boot[w].append(100 * (net / b1 - 1)); stk[w].append(s[w])
    real = np.interp(2023 - yrs + 0.5, ages, C); net = b0 + (a * x.S.values).sum() * C2 - (a * real).sum() * C2; boot['real'].append(100 * (net / b1 - 1))
q = lambda v: [float(np.median(v)), float(np.percentile(v, 5)), float(np.percentile(v, 95))]
out['IDN_direct_vs_L1_matched'] = {w: q(v) for w, v in boot.items()}; out['IDN_matched_stocks'] = {w: q(v) for w, v in stk.items()}
out['IDN_direct_L0'] = float(b0); out['IDN_direct_L1'] = float(b1)
# ---- industrial vs smallholder within common cells (IDN+MYS)
d = M.copy(); d['sys'] = np.where(d.A == 1, 'ind', 'sh')
cnt = d.groupby(['cx', 'cy', 'sys']).size().unstack('sys').fillna(0); common = cnt[(cnt.ind >= 200) & (cnt.sh >= 200)].index
d = d.set_index(['cx', 'cy']).loc[common].reset_index()
ps = {}
for s_ in ['ind', 'sh']:
    g, p = curve(d[d.sys == s_]); st, _ = stocks(p, RMID); ps[s_] = {k: float(v) for k, v in st.items()}; ps[s_]['n'] = int((d.sys == s_).sum()); ps[s_]['h_age'] = g.h.round(2).to_dict()
# within-cell paired difference of carbon in 2020 for ages 10-19 (cell fixed effects)
w = d[d.age.between(10, 19) & d.glclu_2020.notna()].groupby(['cx', 'cy', 'sys']).apply(lambda q: np.average(q.glclu_2020 ** B_N, weights=q.ha), include_groups=False).unstack('sys').dropna()
ps['n_common_cells'] = int(len(common)); ps['paired_ratio_sh_ind_age10_19'] = q((w.sh / w.ind).values)
bt = [np.median((w.sh / w.ind).values[rng.integers(0, len(w), len(w))]) for _ in range(2000)]
ps['paired_ratio_median_ci'] = [float(np.percentile(bt, 5)), float(np.percentile(bt, 95))]
out['prodsys_common'] = ps
json.dump(out, open(O + 'treemap_match.json', 'w'), indent=1, default=float)
print(json.dumps({k: v for k, v in out.items() if k not in ('curves',)}, indent=1, default=float)[:4000])
for k, v in res.items(): print(k, {kk: round(vv, 1) for kk, vv in v.items() if kk in ('w5', 'w20', 'rot', 'c25', 'n')})
