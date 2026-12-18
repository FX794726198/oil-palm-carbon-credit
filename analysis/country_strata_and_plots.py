"""Oil palm by producer group and on converted plots:
(1) Fig 1d: attributed carbon loss per ha by stratum for Indonesia, Malaysia and other producers, with the observed rotation-mean carbon of each group;
(2) Fig 4c: root-corrected credit minus carbon held in 2020 on converted plots, per 0.5-degree cell (IDN and MYS);
(3) Fig 2e: clearing cohorts of Indonesian plots followed through the 2005-2020 GLCLU maps."""
from paths import RES, COUNTRIES
from plots import treemap_points
import json, numpy as np, pandas as pd, shapely
from shapely.geometry import shape
O = RES; V = RES; C2 = 44 / 12 / 1e6
out = {}
# ---------- (1) strata by country group
X = pd.read_parquet(O + 'ledger_rows.parquet'); Z = np.load(O + 'stocks_rows.npz')
m = (X.crop == 'palm').values; xp = X[m].reset_index(drop=True); rot = Z['rot'][m]
xp['grp'] = np.where(xp.iso == 'IDN', 'IDN', np.where(xp.iso == 'MYS', 'MYS', 'OTH'))
rows = []
for g, d in xp.groupby('grp'):
    tot = d.area.sum()
    for st, e in d.groupby('stratum'):
        rows.append(dict(grp=g, stratum=st, area=e.area.sum(), area_share=e.area.sum() / tot,
                         loss_MgC_ha=e.loss.sum() / (e.area.sum() * 44 / 12 / 1e6) if e.area.sum() > 0 else np.nan))
    i = d.index.values; w = d.area.values
    r = (w[:, None] * rot[i]).sum(0) / w.sum()
    out[f'rot_{g}'] = [float(np.median(r)), float(np.percentile(r, 5)), float(np.percentile(r, 95))]
    out[f'area_{g}_Mha'] = float(tot / 1e6)
pd.DataFrame(rows).to_csv(V + 'strata_country.csv', index=False)
# ---------- (2) plot carbon in 2020 per cell
A_N, B_N, RMID = 1.494, 1.107, 1.275
R = treemap_points()
gj = json.load(open(COUNTRIES)); R['iso'] = 'OTH'
for f in gj['features']:
    iso = f['properties'].get('ISO_A3') or f['properties'].get('ADM0_A3')
    if iso in ('IDN', 'MYS'):
        g = shape(f['geometry']); mm = shapely.contains_xy(g, R.lon.values, R.lat.values); R.loc[mm, 'iso'] = iso
R = R[R.iso.isin(['IDN', 'MYS'])].copy(); R['ha'] = 1.44 * np.cos(np.radians(R.lat))
R['ly'] = np.where(R.lossyear > 0, 2000 + R.lossyear, 0)
ff = np.where(R.FF == 15, 2015, 2000 + R.FF)
cons = ((R.FF == 15) & (R.ly <= 2015)) | ((R.FF >= 16) & (np.abs(ff - R.ly) <= 1))
M = R[(R.B == 1) & R.ly.between(2001, 2019) & cons & R.glclu_2020.notna()].copy()
M['c2020'] = A_N * M.glclu_2020 ** B_N * RMID
M['gx'] = np.floor(M.lon * 2) / 2; M['gy'] = np.floor(M.lat * 2) / 2
M['recent'] = M.ly >= 2011
cell = M.groupby(['iso', 'gx', 'gy']).apply(lambda d: pd.Series({'ha': d.ha.sum(), 'c2020': np.average(d.c2020, weights=d.ha),
                                                                 'share_after2010': np.average(d.recent, weights=d.ha),
                                                                 'mean_age': np.average(2020 - d.ly, weights=d.ha)}), include_groups=False).reset_index()
cell['deficit_tCO2_ha'] = (41.0 - cell.c2020) * 44 / 12
cell.to_csv(V + 'plots_deficit_cells.csv', index=False)
for iso in ['IDN', 'MYS']:
    d = M[M.iso == iso]
    c = np.average(d.c2020, weights=d.ha)
    out[f'plots_{iso}'] = {'Mha': float(d.ha.sum() / 1e6), 'c2020_MgC_ha': float(c), 'share_of_41': float(c / 41), 'share_of_fixed': float(c / 30.75),
                           'deficit_vs_L1_MtCO2': float((d.ha * (41 - d.c2020)).sum() * C2), 'share_after2010': float(np.average(d.recent, weights=d.ha))}
# by island (IDN): Sumatra lon<106, Kalimantan lon>=108
d = M[M.iso == 'IDN']; isl = np.where(d.lon < 106.5, 'Sumatra', np.where(d.lon >= 108.5, 'Borneo', 'other'))
for k in ['Sumatra', 'Borneo']:
    e = d[isl == k]; out[f'plots_IDN_{k}'] = {'Mha': float(e.ha.sum() / 1e6), 'c2020': float(np.average(e.c2020, weights=e.ha)),
                                              'share_after2010': float(np.average(e.recent, weights=e.ha)), 'mean_age': float(np.average(2020 - e.ly, weights=e.ha))}
# correlation of cell deficit with share cleared after 2010 (area-weighted, cells >= 1 kha)
cc = cell[cell.ha >= 1000]
out['cells_n'] = int(len(cc))
out['corr_deficit_recent'] = float(np.corrcoef(cc.deficit_tCO2_ha, cc.share_after2010)[0, 1])
q = cc.deficit_tCO2_ha.quantile([0.1, 0.5, 0.9]); out['deficit_cells_q10_50_90'] = q.round(1).tolist()
# ---------- (3) cohort trajectories, Indonesian plots, all four maps
d = R[(R.iso == 'IDN') & (R.B == 1) & R.ly.between(2001, 2019) & cons].copy()
traj = []
for ep in (2005, 2010, 2015, 2020):
    e = d[(d.ly < ep) & d[f'glclu_{ep}'].notna()]
    g = e.groupby('ly').apply(lambda z: pd.Series({'h': np.average(z[f'glclu_{ep}'], weights=z.ha), 'n': len(z)}), include_groups=False).reset_index()
    g['epoch'] = ep; g['a'] = ep - g.ly; traj.append(g)
T = pd.concat(traj); T.to_csv(V + 'plots_cohort_traj.csv', index=False)
json.dump(out, open(V + 'country_strata_plots.json', 'w'), indent=1)
print(json.dumps(out, indent=1)); print(pd.DataFrame(rows).round(3).to_string())
print(T[T.ly.isin([2003, 2006, 2009, 2012, 2015])].round(2).to_string())
