"""Fixed credit (0.75 x 41 = 30.75 Mg C/ha) on the same ledger rows as the dynamic estimate, and sensitivity of the
oil palm ledger to a common multiplicative bias in observed stocks."""
from paths import RES, FAO_PALM
import json, numpy as np, pandas as pd
O = RES; C2 = 44 / 12 / 1e6; FIX = 0.75 * 41.0
X = pd.read_parquet(O + 'ledger_rows.parquet'); ST = dict(np.load(O + 'stocks_rows.npz'))
p = (X.scope == 'palm').values
out = {}
for name, m in [('all', p), ('direct', p & (X.stratum == 'direct').values), ('IDN_direct', p & (X.stratum == 'direct').values & (X.iso == 'IDN').values),
                ('MYS_direct', p & (X.stratum == 'direct').values & (X.iso == 'MYS').values)]:
    x = X[m]; a = x.area.values; b0 = (x.em + x.peat).sum(); b1 = b0 + (a * (x.S - 41.0)).sum() * C2
    bf = b0 + (a * (x.S - FIX)).sum() * C2
    r = {'L0': b0, 'L1': b1, 'fixed': bf, 'fixed_vs_L1': 100 * (bf / b1 - 1), 'fixed_vs_L0': 100 * (bf / b0 - 1)}
    for w in ['w5', 'w20', 'rot', 'real']:
        net = b0 + ((a * x.S.values)[:, None] * C2 - a[:, None] * ST[w][m] * C2).sum(0)
        r[w] = [100 * np.median(net / b1 - 1), 100 * np.percentile(net / b1 - 1, 5), 100 * np.percentile(net / b1 - 1, 95)]
        r[w + '_vs_fixed'] = [100 * np.median(net / bf - 1), 100 * np.percentile(net / bf - 1, 5), 100 * np.percentile(net / bf - 1, 95)]
    if name in ('all', 'direct'):
        bias = {}
        for k in np.round(np.arange(0.8, 1.61, 0.02), 2):
            net = b0 + ((a * x.S.values)[:, None] * C2 - a[:, None] * ST['rot'][m] * k * C2).sum(0)
            ch = 100 * (net / b1 - 1); bias[float(k)] = [float(np.median(ch)), float(np.percentile(ch, 5)), float(np.percentile(ch, 95))]
        r['bias_rot'] = bias
        ks = np.array(list(bias)); med = np.array([v[0] for v in bias.values()]); lo = np.array([v[1] for v in bias.values()])
        r['bias_lo_zero'] = float(np.interp(0, lo[::-1], ks[::-1])); r['bias_med_zero'] = float(np.interp(0, med[::-1], ks[::-1]))
    out[name] = r
# held share at end-2023 by cohort under the fixed credit, relative to DeDuCE credit: constant FIX/52.28
out['fixed_share_of_DeDuCE'] = FIX / 52.28
# intensities 2019 under fixed credit
fao = pd.read_csv(FAO_PALM); fao.columns = ['entity', 'iso', 'year', 'prod']
for iso in ['IDN', 'MYS']:
    x = X[(X.crop == 'palm') & (X.iso == iso)]; t = 2019; sel = (x.year >= t - 4) & (x.year <= t)
    emf = x.em + x.area * (x.S - FIX) * C2; pt = x[x.year == t].peat.sum(); P = fao[(fao.iso == iso) & (fao.year == t)]['prod'].iloc[0] / 1e6
    out[f'I_fixed_{iso}'] = float((emf[sel].sum() / 5 + pt) / P)
json.dump(out, open(O + 'fixed_bias.json', 'w'), indent=1)
for k in ['all', 'direct', 'IDN_direct', 'MYS_direct']:
    r = out[k]; print(k, {kk: (np.round(v, 2) if not isinstance(v, dict) else '') for kk, v in r.items() if kk != 'bias_rot'})
print('I fixed', out['I_fixed_IDN'], out['I_fixed_MYS'])
