"""Industrial vs smallholder oil palm: height curves (Sumatra-Peninsula and Borneo, rescaled to landscape means) and route-A2 carbon.
Needs the industrial and smallholder fits: python fit_growth_models.py palmind_pot palmind_meta palmsh_pot palmsh_meta
(not stored in data/model/ because of their size; results/prodsys.json and prodsys_curves.csv hold the published output)."""
from paths import RES
from growth_model import load_posterior
import json, numpy as np, pandas as pd
import palm_carbon as F
O = RES
rng = np.random.default_rng(21); N = F.N
rows, out = [], {}
for sysn in ['palmind', 'palmsh', 'palm']:
    for src in ['pot', 'meta']:
        P = load_posterior(f'{sysn}_{src}')
        k = F.kappa(P, 1.0); kb = F.kappa(P, F.B_N)
        # area-weighted mixture of SE Asian region curves (Sumatra-Peninsula, Borneo) by sample pixels
        d = P['data']; w = d[d.region.isin(['Sumatra-Peninsula', 'Borneo'])].groupby('region').n.sum(); w = w / w.sum()
        cur = sum(w[r] * np.asarray(P['curves'][r]) for r in w.index) * k
        for i, a in enumerate(P['ages']):
            rows.append(dict(sys=sysn, src=src, age=a, med=np.median(cur[i]), lo=np.percentile(cur[i], 5), hi=np.percentile(cur[i], 95)))
        if src == 'pot':
            idx = rng.integers(0, cur.shape[1], N)
            Cm = F.A_N * (cur[:, idx] / k * kb) ** F.B_N * F.eps * F.R
            v = F.window_vals(Cm, [2010], 25)
            out[sysn] = {wn: [float(np.median(v[wn])), float(np.percentile(v[wn], 5)), float(np.percentile(v[wn], 95))] for wn in ['w5', 'w20', 'rot']}
            out[sysn]['H15'] = float(np.median(cur[np.argmin(abs(P['ages'] - 15))]))
            out[sysn]['n_units'] = int(len(d)); out[sysn]['pixels'] = float(d.n.sum())
        else:
            out[sysn]['H15_meta'] = float(np.median(cur[np.argmin(abs(P['ages'] - 15))]))
            out[sysn]['H5_meta'] = float(np.median(cur[np.argmin(abs(P['ages'] - 5))]))
pd.DataFrame(rows).to_csv(O + 'prodsys_curves.csv', index=False)
json.dump(out, open(O + 'prodsys.json', 'w'), indent=1); print(json.dumps(out, indent=1))
