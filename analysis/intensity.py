"""Emission intensity of palm oil (t CO2 per t palm oil) for the main producers within the DeDuCE boundary (5-year trailing
amortisation of land-use-change emissions + same-year peat drainage), under L0, L1 and L2 by window -> results/intensity_v2.csv."""
import numpy as np, pandas as pd
from paths import RES, FAO_PALM

O = RES; C2 = 44 / 12 / 1e6
X = pd.read_parquet(O + 'ledger_rows.parquet'); ST = np.load(O + 'stocks_rows.npz')
fao = pd.read_csv(FAO_PALM); fao.columns = ['entity', 'iso', 'year', 'prod']
rows = []
for iso in ['IDN', 'MYS', 'PNG', 'THA', 'COL', 'NGA', 'GTM', 'HND', 'BRA', 'PER', 'ECU', 'CMR', 'CIV', 'GHA', 'LBR']:
    m = ((X.crop == 'palm') & (X.iso == iso)).values
    if m.sum() == 0: continue
    x = X[m].reset_index(drop=True)
    yrs = x.year.values
    em0 = x.em.values; peat = x.peat.values
    em1 = em0 + x.area.values * (x.S.values - 41.0) * C2
    em2 = {w: em0[:, None] + (x.area.values * x.S.values)[:, None] * C2 - x.area.values[:, None] * ST[w][m] * C2 for w in ['w5', 'w20', 'rot']}
    pr = fao[fao.iso == iso].set_index('year')['prod']
    for t in [2019, 2023]:
        if t not in pr.index or pr[t] <= 0: continue
        sel = (yrs >= t - 4) & (yrs <= t); pt = peat[yrs == t].sum()
        if sel.sum() < 5: continue
        P = pr[t] / 1e6  # Mt
        i0 = (em0[sel].sum() / 5 + pt) / P
        i1 = (em1[sel].sum() / 5 + pt) / P
        r = dict(crop='palm', iso=iso, year=t, prod_Mt=P, I0=i0, I1=i1, peat_share=pt / (em0[sel].sum() / 5 + pt) if (em0[sel].sum() / 5 + pt) else np.nan)
        for w in em2:
            v = (em2[w][sel].sum(0) / 5 + pt) / P
            r[f'I2_{w}'] = np.median(v); r[f'I2_{w}_lo'] = np.percentile(v, 5); r[f'I2_{w}_hi'] = np.percentile(v, 95)
            r[f'd0_{w}'] = 100 * np.median(v / i0 - 1) if i0 > 0 else np.nan
            r[f'd1_{w}'] = 100 * np.median(v / i1 - 1) if i1 > 0 else np.nan
        rows.append(r)
R = pd.DataFrame(rows); R.to_csv(O + 'intensity_v2.csv', index=False)
pd.set_option('display.width', 250)
print(R[['iso', 'year', 'prod_Mt', 'I0', 'I1', 'I2_rot', 'I2_rot_lo', 'I2_rot_hi', 'I2_w5', 'I2_w20', 'd0_rot', 'd1_rot', 'peat_share']].round(2).to_string(index=False))
