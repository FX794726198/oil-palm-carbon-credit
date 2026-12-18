"""Route 3 input: Chapman-Richards fit of GEDI L4A aboveground biomass density (Mg/ha) against years since clearing
for oil palm on primary forest cleared 2001-2020, anchored at maturity (age 30) by plantations without forest loss since
2001 (code 0). Cluster bootstrap over 1-degree cells (1,000 resamples) -> data/model/gedi_palm_boot.npy (c0, cmax, k)."""
import numpy as np, pandas as pd
from scipy.optimize import curve_fit
from paths import CELLS, MODEL

d = pd.read_csv(CELLS + 'tiles_gedi.csv')     # s1 = sum of agbd, s2 = sum of agbd^2, n = footprints
pm = d['mask'].isin(['palm_ind', 'palm_sh']) & (d['prod'] == 4)
p = d[pm & d.code.between(1, 20)].copy(); p['age'] = 21 - p.code      # GEDI footprints 2019-2023, nominal year 2021
p['key'] = p.box + '_' + p.x.astype(str) + '_' + p.y.astype(str)
q = d[pm & (d.code == 0)].copy(); q['key'] = q.box + '_' + q.x.astype(str) + '_' + q.y.astype(str)
f = lambda a, c0, cm, k: c0 + (cm - c0) * (1 - np.exp(-k * a))


def fit(P, Q):
    b = P.groupby('age')[['s1', 'n']].sum(); a = list(b.index.values.astype(float)); y = list((b.s1 / b.n).values); w = list(np.sqrt(b.n.values))
    a.append(30.0); y.append(Q.s1.sum() / Q.n.sum()); w.append(np.median(w))
    pr, _ = curve_fit(f, np.array(a), np.array(y), p0=[20, 80, 0.1], sigma=1 / np.array(w), bounds=([0, 20, 0.01], [100, 150, 1]), maxfev=20000)
    return pr


pr = fit(p, q); print('all cells', pr.round(3), [round(f(a, *pr), 1) for a in (1, 5, 10, 15, 20, 25, 30)])
rng = np.random.default_rng(3); keys = p.key.unique(); B = []
pg = {k: v for k, v in p.groupby('key')}; qg = {k: v for k, v in q.groupby('key')}
for i in range(1000):
    s = rng.choice(keys, len(keys))
    B.append(fit(pd.concat([pg[k] for k in s]), pd.concat([qg[k] for k in s if k in qg])))
B = np.array(B); print(np.percentile(B, [5, 50, 95], axis=0).round(3))
for a in (5, 10, 20, 25):
    v = B[:, 0] + (B[:, 1] - B[:, 0]) * (1 - np.exp(-B[:, 2] * a)); print(a, np.percentile(v, [5, 50, 95]).round(1))
np.save(MODEL + 'gedi_palm_boot.npy', B)
