"""Matched plots, part 3: in-sample credit differences on the Indonesian plots (Mt CO2), sensitivity to plots not yet planted when height
was observed, the 2016-2020 cohort gap between model-held carbon and a fixed credit, and a cell x cohort summary table."""
from paths import RES, COUNTRIES
from plots import treemap_points
import json, numpy as np, pandas as pd, shapely
from shapely.geometry import shape
from scipy.optimize import curve_fit
O = RES; C2 = 44 / 12 / 1e6; A_N, B_N = 1.494, 1.107; RMID = 1.275; FIX = 0.75 * 41.0
R = treemap_points()
gj = json.load(open(COUNTRIES)); R['iso'] = 'OTH'
for f in gj['features']:
    iso = f['properties'].get('ISO_A3') or f['properties'].get('ADM0_A3')
    if iso in ('IDN', 'MYS'):
        g = shape(f['geometry']); m = shapely.contains_xy(g, R.lon.values, R.lat.values); R.loc[m, 'iso'] = iso
R = R[R.iso.isin(['IDN', 'MYS'])].copy(); R['ha'] = 1.44 * np.cos(np.radians(R.lat))
R['ly'] = np.where(R.lossyear > 0, 2000 + R.lossyear, 0); R['cx'] = np.floor(R.lon).astype(int); R['cy'] = np.floor(R.lat).astype(int)
ff = np.where(R.FF == 15, 2015, 2000 + R.FF); R['yy'] = np.where(R.YY == 15, 2015, 2000 + R.YY)
cons = ((R.FF == 15) & (R.ly <= 2015)) | ((R.FF >= 16) & (np.abs(ff - R.ly) <= 1))
MA = R[(R.B == 1) & R.ly.between(2001, 2019) & cons].copy()
# ---- cell x cohort summary table (IDN and MYS)
tab = MA.groupby(['iso', 'cx', 'cy', 'ly']).apply(lambda d: pd.Series({
    'points': len(d), 'area_ha': d.ha.sum(), 'share_smallholder': (d.A == 2).mean(), 'share_planted_by_2020': (d.yy <= 2020).mean(),
    **{f'h{y}_mean_m': d[f'glclu_{y}'].mean() for y in (2005, 2010, 2015, 2020)},
    'hb2020_mean': (d.glclu_2020 ** B_N).mean(), 'valid_2020': d.glclu_2020.notna().mean()}), include_groups=False).reset_index()
tab.round(4).to_csv(O + 'plots_cell_cohort.csv', index=False)
M = MA[MA.iso == 'IDN'].copy()
def cr(a, hm, k, q_): return hm * (1 - np.exp(-k * a)) ** q_
ages = np.arange(0, 41) + 0.0
def fit(age, hb, n):
    p, _ = curve_fit(cr, age, hb, p0=[25, 0.1, 1.0], sigma=1 / np.sqrt(n), maxfev=20000); return p
def stocks(p, sc):
    C = A_N * cr(ages, *p) * sc; at = lambda a: np.interp(a, ages, C)
    return {'w5': float(at(5)), 'w20': float(at(20)), 'rot': float(at(np.arange(25) + 0.5).mean())}, C
def agg(d):
    d = d[d.glclu_2020.notna()].assign(a=lambda z: 2020 - z.ly, w=lambda z: z.ha * z.glclu_2020 ** B_N)
    return d.groupby(['cx', 'cy', 'a']).agg(sw=('w', 'sum'), sh=('ha', 'sum'), n=('ha', 'size')).reset_index()
out = {}
# planted at observation
M['planted2020'] = M.yy <= 2020
sh = M[M.glclu_2020.notna()].assign(a=lambda z: 2020 - z.ly).groupby('a').apply(lambda d: np.average(~d.planted2020, weights=d.ha), include_groups=False)
out['share_not_planted_2020_by_age'] = sh.round(4).to_dict()
out['share_not_planted_2020_all'] = float(np.average(~M.planted2020, weights=M.ha))
AGs = {'all': agg(M), 'planted': agg(M[M.planted2020])}
cells = AGs['all'][['cx', 'cy']].drop_duplicates().reset_index(drop=True); cells['cid'] = np.arange(len(cells))
for k in AGs: AGs[k] = AGs[k].merge(cells, on=['cx', 'cy'])
def curve_w(A, wc):
    A = A.assign(k=wc[A.cid.values]); A = A[A.k > 0]; A = A.assign(sw=A.sw * A.k, sh=A.sh * A.k, n=A.n * A.k)
    g = A.groupby('a')[['sw', 'sh', 'n']].sum(); g = g[(g.index >= 1) & (g.index <= 19) & (g.n >= 30)]
    return fit(g.index.values, (g.sw / g.sh).values, g.n.values)
# in-sample credit differences, by clearing year area of the Indonesian plots
area = M.groupby('ly').ha.sum(); yrs = area.index.values; ar = area.values
out['plots_area_Mha'] = float(ar.sum() / 1e6)
rng = np.random.default_rng(13); NB = 1000; nc = len(cells)
res = {k: {f'{w}_{ref}': [] for w in ['w5', 'w20', 'rot', 'real'] for ref in ['L1', 'fixed', 'L0']} for k in AGs}
stk = {k: {w: [] for w in ['w5', 'w20', 'rot']} for k in AGs}
for b in range(NB + 1):
    wc = np.ones(nc) if b == 0 else np.bincount(rng.integers(0, nc, nc), minlength=nc).astype(float)
    e = 1.0 if b == 0 else np.exp(rng.normal(0, 0.2)) * rng.uniform(1.20, 1.35) / RMID
    for k, A in AGs.items():
        try: p = curve_w(A, wc)
        except Exception: continue
        s, C = stocks(p, RMID * e)
        for w in ['w5', 'w20', 'rot']:
            if b: stk[k][w].append(s[w])
            for ref, S in [('L1', 41.0), ('fixed', FIX), ('L0', 52.28)]:
                v = (ar * (S - s[w])).sum() * C2
                if b: res[k][f'{w}_{ref}'].append(v)
                else: out.setdefault('point', {}).setdefault(k, {})[f'{w}_{ref}'] = v
        held = np.interp(2023 - yrs + 0.5, ages, C)
        for ref, S in [('L1', 41.0), ('fixed', FIX), ('L0', 52.28)]:
            v = (ar * (S - held)).sum() * C2
            if b: res[k][f'real_{ref}'].append(v)
            else: out['point'][k][f'real_{ref}'] = v
qq = lambda v: [round(float(np.median(v)), 1), round(float(np.percentile(v, 5)), 1), round(float(np.percentile(v, 95)), 1)]
out['credit_shortfall_MtCO2'] = {k: {kk: qq(vv) for kk, vv in d.items()} for k, d in res.items()}
out['stocks'] = {k: {kk: qq(vv) for kk, vv in d.items()} for k, d in stk.items()}
# 2016-2020 cohort gap, model-held carbon (end 2023) vs a fixed credit, posterior draws
X = pd.read_parquet(O + 'ledger_rows.parquet'); ST = np.load(O + 'stocks_rows.npz')
m = (X.crop == 'palm').values; xp = X[m].reset_index(drop=True); real = ST['real'][m]
s = xp.year.between(2016, 2020).values
booked = (xp.area[s] * xp.S[s]).sum() * C2; held = (xp.area[s].values[:, None] * real[s]).sum(0) * C2
fixed = (xp.area[s] * FIX).sum() * C2
out['cohort_2016_2020'] = {'booked_MtCO2': float(booked), 'fixed_MtCO2': float(fixed), 'fixed_share': float(fixed / booked),
                           'held_MtCO2': qq(held), 'held_share': qq(held / booked), 'fixed_minus_held_MtCO2': qq(fixed - held),
                           'held_share_median_of_cohort_medians': float((xp.area[s] * np.median(real[s], 1)).sum() * C2 / booked)}
json.dump(out, open(O + 'treemap_match3.json', 'w'), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != 'share_not_planted_2020_by_age'}, indent=1))
print('not planted by age', {k: round(v, 3) for k, v in out['share_not_planted_2020_by_age'].items()})
