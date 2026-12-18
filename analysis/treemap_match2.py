"""Matched plots, part 2: pooled-epoch (cohort-followed) curve, product rescaling, fixed-credit comparison, cohort shares, TreeMap planting lag."""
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
ff = np.where(R.FF == 15, 2015, 2000 + R.FF); yy = np.where(R.YY == 15, 2015, 2000 + R.YY)
out = {}
# TreeMap planting lag for clearings 2016-2021 (yearly loss and planting years)
q = (R.B == 1) & (R.FF.between(16, 21)); lag = (yy - ff)[q]
out['tm_lag'] = {'n': int(q.sum()), 'median': float(np.median(lag)), 'le1': float((lag <= 1).mean()), 'ge3': float((lag >= 3).mean()), 'neg': float((lag < 0).mean())}
for s, nm in [(1, 'ind'), (2, 'sh')]:
    l2 = (yy - ff)[q & (R.A == s)]; out['tm_lag'][nm] = {'median': float(np.median(l2)), 'le1': float((l2 <= 1).mean()), 'ge3': float((l2 >= 3).mean())}
cons = ((R.FF == 15) & (R.ly <= 2015)) | ((R.FF >= 16) & (np.abs(ff - R.ly) <= 1))
M = R[(R.B == 1) & R.ly.between(2001, 2019) & cons & (R.iso == 'IDN')].copy()
def cr(a, hm, k, q_): return hm * (1 - np.exp(-k * a)) ** q_
ages = np.arange(0, 41) + 0.0
def fit(age, hb, n):
    p, _ = curve_fit(cr, age, hb, p0=[25, 0.1, 1.0], sigma=1 / np.sqrt(n), maxfev=20000); return p
def stocks(p, sc):
    C = A_N * cr(ages, *p) * sc; at = lambda a: np.interp(a, ages, C)
    return {'w5': float(at(5)), 'w20': float(at(20)), 'rot': float(at(np.arange(25) + 0.5).mean()), 'c25': float(at(25))}, C
# per-cell aggregates: sum of ha*H^b, sum of ha and point counts by cell, epoch and age (bootstrap resamples cells)
parts = []
for y in (2005, 2010, 2015, 2020):
    d = M[(M.ly < y) & M[f'glclu_{y}'].notna()].assign(a=lambda z: y - z.ly, w=lambda z: z.ha * z[f'glclu_{y}'] ** B_N)
    g = d.groupby(['cx', 'cy', 'a']).agg(sw=('w', 'sum'), sh=('ha', 'sum'), n=('ha', 'size')).reset_index().assign(epoch=y); parts.append(g)
AG = pd.concat(parts); AG = AG[(AG.a >= 1) & (AG.a <= 19)]
cells = AG[['cx', 'cy']].drop_duplicates().reset_index(drop=True); cells['cid'] = np.arange(len(cells))
AG = AG.merge(cells, on=['cx', 'cy'])
def curves_w(wc):
    A = AG.assign(k=wc[AG.cid.values]); A = A[A.k > 0]
    A = A.assign(sw=A.sw * A.k, sh=A.sh * A.k, n=A.n * A.k)
    cs = A[A.epoch == 2020].groupby('a')[['sw', 'sh', 'n']].sum(); cs = cs[cs.n >= 30]
    pe = A.groupby(['epoch', 'a'])[['sw', 'sh', 'n']].sum(); pe = pe[pe.n >= 30]; pe['hb'] = pe.sw / pe.sh
    pg = pe.groupby('a').apply(lambda z: pd.Series({'hb': np.average(z.hb, weights=z.n), 'n': z.n.sum()}), include_groups=False)
    return fit(cs.index.values, (cs.sw / cs.sh).values, cs.n.values), fit(pg.index.values, pg.hb.values, pg.n.values)
pc, pp = curves_w(np.ones(len(cells)))
KPROD = 1.0 / 0.8654 ** B_N        # Potapov 2019 / GLCLU 2020 height on the same cells and cohorts (treemap_vs_pot.py), on the H^b scale
out['KPROD'] = KPROD
out['stocks'] = {'cross2020': stocks(pc, RMID)[0], 'pooled_epochs': stocks(pp, RMID)[0], 'cross2020_potequiv': stocks(pc, RMID * KPROD)[0]}
X = pd.read_parquet(O + 'ledger_rows.parquet'); x = X[(X.scope == 'palm') & (X.iso == 'IDN') & (X.stratum == 'direct')]
a = x.area.values; S = x.S.values; yrs = x.year.values; b0 = (x.em + x.peat).sum(); b1 = b0 + (a * (S - 41.0)).sum() * C2; bf = b0 + (a * (S - FIX)).sum() * C2
out['IDN_direct_fixed_vs_L1'] = float(100 * (bf / b1 - 1))
rng = np.random.default_rng(7); NB = 1000; nc = len(cells)
res = {v: {w: [] for w in ['w5', 'w20', 'rot', 'real']} for v in ['cross2020', 'pooled_epochs', 'cross2020_potequiv']}
resf = {v: {w: [] for w in ['w5', 'w20', 'rot', 'real']} for v in res}
stk = {v: {w: [] for w in ['w5', 'w20', 'rot']} for v in res}
for b in range(NB):
    wc = np.bincount(rng.integers(0, nc, nc), minlength=nc).astype(float)
    try: pc_b, pp_b = curves_w(wc)
    except Exception: continue
    e = np.exp(rng.normal(0, 0.2)) * rng.uniform(1.20, 1.35)
    for v, p, k in [('cross2020', pc_b, 1.0), ('pooled_epochs', pp_b, 1.0), ('cross2020_potequiv', pc_b, KPROD)]:
        s, C = stocks(p, e * k)
        for w in ['w5', 'w20', 'rot']:
            net = b0 + (a * S).sum() * C2 - a.sum() * s[w] * C2; res[v][w].append(100 * (net / b1 - 1)); resf[v][w].append(100 * (net / bf - 1)); stk[v][w].append(s[w])
        real = np.interp(2023 - yrs + 0.5, ages, C); net = b0 + (a * S).sum() * C2 - (a * real).sum() * C2
        res[v]['real'].append(100 * (net / b1 - 1)); resf[v]['real'].append(100 * (net / bf - 1))
qq = lambda v: [round(float(np.median(v)), 2), round(float(np.percentile(v, 5)), 2), round(float(np.percentile(v, 95)), 2)]
out['IDN_direct_vs_L1'] = {v: {w: qq(z) for w, z in d.items()} for v, d in res.items()}
out['IDN_direct_vs_fixed'] = {v: {w: qq(z) for w, z in d.items()} for v, d in resf.items()}
out['stocks_ci'] = {v: {w: qq(z) for w, z in d.items()} for v, d in stk.items()}
out['n_cells'] = int(nc)
# cohort carbon in 2020 against credits (observed on the plots)
M['coh'] = pd.cut(M.ly, [2000, 2005, 2010, 2015, 2019], labels=['2001–2005', '2006–2010', '2011–2015', '2016–2019'])
mm = M[M.glclu_2020.notna()]
coh = mm.groupby('coh', observed=True).apply(lambda d: pd.Series({'C2020': A_N * RMID * np.average(d.glclu_2020 ** B_N, weights=d.ha), 'kha': d.ha.sum() / 1e3,
      'C2020_potequiv': A_N * RMID * KPROD * np.average(d.glclu_2020 ** B_N, weights=d.ha)}), include_groups=False)
Sbar = np.average(S, weights=a)
coh['share_S'] = coh.C2020 / Sbar; coh['share_L1'] = coh.C2020 / 41.0; coh['share_fixed'] = coh.C2020 / FIX
out['Sbar_IDN_direct'] = float(Sbar); out['cohort'] = coh.round(3).to_dict()
# whole matched set held in 2020 vs credits (area-weighted)
Cm = A_N * RMID * np.average(mm.glclu_2020 ** B_N, weights=mm.ha)
out['all_C2020'] = float(Cm); out['all_C2020_share_L1'] = float(Cm / 41); out['all_C2020_share_fixed'] = float(Cm / FIX)
json.dump(out, open(O + 'treemap_match2.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
