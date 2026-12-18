"""Supplementary Tables S1-S5: S1 coverage, S2 growth-model posteriors, S3 ledgers by stratum and window,
S4 carbon routes, S5 emission intensity -> results/tableS1.csv ... tableS5.csv."""
import re, numpy as np, pandas as pd
import palm_carbon as F
import growth_model as H
from paths import RES, MODEL

C2 = 44 / 12 / 1e6
def f0(v): return f'{v:,.0f}'
X = pd.read_parquet(RES + 'ledger_rows.parquet')
names = {'IDN': 'Indonesia', 'MYS': 'Malaysia', 'PNG': 'Papua New Guinea', 'THA': 'Thailand', 'COL': 'Colombia', 'COD': 'DR Congo',
         'PER': 'Peru', 'CIV': "Côte d'Ivoire", 'GTM': 'Guatemala', 'ECU': 'Ecuador', 'NGA': 'Nigeria', 'GHA': 'Ghana', 'CMR': 'Cameroon',
         'HND': 'Honduras', 'MEX': 'Mexico', 'LBR': 'Liberia', 'BRA': 'Brazil'}
T = {}
# ---------------- S1 coverage
M = pd.read_csv(RES + 'coverage_country_year.csv'); M = M[M.year <= 2019]
def row(lab, xx, mm):
    e = xx[xx.year <= 2019]; r = xx[xx.year >= 2020]
    a = e.area.sum(); d = e[e.stratum == 'direct'].area.sum()
    return {'Country': lab, 'Attributed area 2001–2019 (kha)': f0(a / 1e3), 'Well-attributed (%)': f0(100 * d / a) if a else '—',
            'Sampled oil palm on forest cleared 2001–2019 (kha)': f0(mm.sample_all.sum() / 1e3),
            'Sampled / attributed (%)': f0(100 * mm.sample_all.sum() / a) if a else '—',
            'Of which on primary forest (kha)': f0(mm.primary.sum() / 1e3),
            'Attributed area 2020–2023 (kha)': f0(r.area.sum() / 1e3),
            'Quality index 2020–2023': f'{(r.q * r.area).sum() / r.area.sum():.2f}' if r.area.sum() > 0 else '—'}
rows = [row(names[i], X[X.iso == i], M[M.iso == i]) for i in ['IDN', 'MYS', 'COD', 'COL', 'PNG', 'THA', 'PER', 'CIV', 'GTM', 'ECU', 'CMR', 'NGA', 'GHA']]
rows.append(row('All producers', X, M[M.iso.isin(X.iso.unique())]))
T['S1'] = pd.DataFrame(rows)
# ---------------- S2 posterior summaries
PS = pd.read_csv(MODEL + 'posterior_summary.csv').set_index(['model', 'param'])
d0 = H.heights()
def summ(nm, lab, prod):
    s = PS.loc[nm]; e = lambda k: (np.exp(s.loc[k, 'mean']), np.exp(s.loc[k, 'eti89_lb']), np.exp(s.loc[k, 'eti89_ub']))
    h = e('mu15'); k = np.exp(s.loc['muk', 'mean'])
    l15 = np.exp(s.loc[[i for i in s.index if i.startswith('l15[')], 'mean'].astype(float)); lk = np.exp(s.loc[[i for i in s.index if i.startswith('lk[')], 'mean'].astype(float))
    m, src, a, b = H.SPECS[nm]; dat = H.prep(d0, m, src, a, b)
    ci = lambda k: f"{s.loc[k, 'mean']:.2f} ({s.loc[k, 'eti89_lb']:.2f}–{s.loc[k, 'eti89_ub']:.2f})"
    return {'Plantations': lab, 'Height product': prod, 'Units': f'{len(dat):,}', 'Cells': dat.tile_id.nunique(), 'Regions': dat.region.nunique(),
            'H15 mean (m)': f'{h[0]:.1f} ({h[1]:.1f}–{h[2]:.1f})', 'H15 by region (m)': f'{l15.min():.1f}–{l15.max():.1f}',
            'k mean (yr−1)': f'{k:.2f}', 'k by region (yr−1)': f'{lk.min():.2f}–{lk.max():.2f}', 'q': ci('q'), 'σu': ci('su'), 'σε': ci('se')}
T['S2'] = pd.DataFrame([summ(f'{p}_{s}', lab, pl) for p, lab in [('palm', 'All'), ('palmind', 'Industrial'), ('palmsh', 'Smallholder')]
                        for s, pl in [('meta', 'Meta 1 m'), ('pot', 'Landsat–GEDI 30 m')]])
# ---------------- S3 ledgers
L = pd.read_csv(RES + 'ledgers_v2.csv')
lab = {'palm:all': 'All strata', 'palm:direct': 'Well-attributed', 'palm:statistical': 'Statistical', 'palm:recent': '2020–2023',
       'palm:IDN:direct': 'Indonesia, well-attributed', 'palm:MYS:direct': 'Malaysia, well-attributed'}
rows = []
for k, v in lab.items():
    for peat in ([True, False] if k in ('palm:all', 'palm:direct') else [True]):
        g = L[(L.set == k) & (L.peat == peat)].set_index(['ledger', 'window'])
        r = {'Ledger set': v, 'Peat drainage': 'included' if peat else 'excluded', 'L0 DeDuCE': f0(g.loc[('L0', '-'), 'net']), 'L1 root-corrected': f0(g.loc[('L1', '-'), 'net'])}
        base = g.loc[('L1', '-'), 'net']
        for w, wl in [('w5', 'L2 C(5)'), ('real', 'L2 realised 2023'), ('rot', 'L2 rotation mean'), ('w20', 'L2 C(20)')]:
            q = g.loc[('L2', w)]
            r[wl] = f"{f0(q.net)} ({q.lo:,.0f} to {q.hi:,.0f})" + (f"; {q['chg1']:+.0f}%" if base > 0 and q.lo > 0 else '')
        rows.append(r)
T['S3'] = pd.DataFrame(rows)
# ---------------- S4 carbon routes (all strata and well-attributed, incl. peat)
xp = X.reset_index(drop=True)
rows = []
for route, rl in [('ens', 'Central estimate (routes 2 and 3)'), ('A2', 'Route 2: Landsat–GEDI height + lidar model'), ('B', 'Route 3: GEDI L4A biomass'), ('A', 'Route 1: Meta height + lidar model (lowest carbon)')]:
    vals = {w: np.zeros((len(xp), F.N)) for w in ['w5', 'w20', 'rot', 'real']}
    for c, idx in xp.groupby('country').groups.items():
        pos = [xp.index.get_loc(i) for i in idx]
        v = F.window_vals(F.palm_curve(c, route), xp.loc[idx].year.values, 25)
        for w in vals: vals[w][pos] = v[w] if w == 'real' else np.repeat(v[w][None, :], len(idx), 0)
    for st, sl in [('all', 'all strata'), ('direct', 'well-attributed')]:
        m = np.ones(len(xp), bool) if st == 'all' else (xp.stratum == 'direct').values
        xx = xp[m]; b0 = (xx.em + xx.peat).sum(); b1 = b0 + (xx.area * (xx.S - 41.0) * C2).sum()
        r = {'Oil palm ledger set': sl, 'Carbon estimate': rl, 'L0 DeDuCE': f0(b0), 'L1 root-corrected': f0(b1)}
        for w, wl in [('w5', 'C(5)'), ('real', 'Realised 2023'), ('rot', 'Rotation mean'), ('w20', 'C(20)')]:
            net = b0 + ((xx.area.values * xx.S.values)[:, None] * C2 - xx.area.values[:, None] * vals[w][m] * C2).sum(0)
            md = np.median(net); r[wl] = f'{f0(md)} ({100 * (md / b0 - 1):+.0f}%; {100 * (md / b1 - 1):+.0f}%)'
        rows.append(r)
T['S4'] = pd.DataFrame(rows)
# ---------------- S5 intensity
I = pd.read_csv(RES + 'intensity_v2.csv'); I = I[(I.year == 2019) & (I.prod_Mt > 0.2)]
rows = []
for _, r in I.sort_values('prod_Mt', ascending=False).iterrows():
    rows.append({'Country': names.get(r.iso, r.iso), 'Production 2019 (Mt)': f'{r.prod_Mt:.2f}',
                 'Peat share of DeDuCE intensity (%)': f'{100 * r.peat_share:.0f}' if r.I0 > 0 else '—',
                 'DeDuCE': f'{r.I0:.2f}', 'Root-corrected': f'{r.I1:.2f}',
                 'Observed, C(5)': f'{r.I2_w5:.2f} ({r.I2_w5_lo:.2f} to {r.I2_w5_hi:.2f})', 'Observed, rotation mean': f'{r.I2_rot:.2f} ({r.I2_rot_lo:.2f} to {r.I2_rot_hi:.2f})',
                 'Observed, C(20)': f'{r.I2_w20:.2f} ({r.I2_w20_lo:.2f} to {r.I2_w20_hi:.2f})',
                 'Change, rotation mean': (f'{r.d0_rot:+.0f}%' if r.I0 > 0 else ('becomes positive' if r.I2_rot > 0 else 'smaller net removal'))})
T['S5'] = pd.DataFrame(rows)
for t, D in T.items():
    D = D.astype(str).map(lambda v: re.sub(r'(?<![\w.])-(?=\d)', '−', v))
    fn = RES + f'table{t}.csv'; D.to_csv(fn, index=False)
    pd.read_csv(fn).to_csv(fn, index=False)        # plain numeric columns are written in their shortest form
    print('==', t); print(pd.read_csv(fn).to_string(index=False)[:3000])
