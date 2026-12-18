"""Independent validation with the oil palm planting-year map (Descals et al. 2024) on four 10x10 deg tiles
(Sumatra, Peninsular Malaysia, Borneo; 0-10S and 0-10N, 100-120E): GLCLU 2000-2020 heights, Hansen loss year.
(1) clearing -> planting lag; (2) height vs planting age vs age since clearing; (3) old-age plateau beyond the
chronosequence; (4) replanting (height collapse after planting)."""
from paths import RES, PLOTS, COUNTRIES
import json, numpy as np, pandas as pd, shapely
from shapely.geometry import shape
from scipy.optimize import curve_fit
O = RES
cols = ['lon', 'lat', 'yop', 'op', 'h2000', 'h2005', 'h2010', 'h2015', 'h2020', 'loss']
A = pd.read_parquet(PLOTS + 'yop_points_south.parquet', columns=cols); A = A[A.op == 1]
B = pd.read_parquet(PLOTS + 'yop_points_north.parquet', columns=cols)
D = pd.concat([A, B], ignore_index=True); del A, B
D['loss'] = D.loss.astype(np.int16); D['yop'] = D.yop.astype(np.int16)
gj = json.load(open(COUNTRIES))
D['iso'] = 'OTH'
for f in gj['features']:
    iso = f['properties'].get('ISO_A3') or f['properties'].get('ADM0_A3')
    if iso in ('IDN', 'MYS', 'BRN', 'THA', 'SGP'):
        g = shape(f['geometry']); m = shapely.contains_xy(g, D.lon.values, D.lat.values); D.loc[m, 'iso'] = iso
D['isl'] = np.where(D.lon < 106, 'Sumatra-Peninsula', 'Borneo')
print('points', len(D), D.iso.value_counts().to_dict(), flush=True)
D = D[D.iso.isin(['IDN', 'MYS'])]
H = ['h2000', 'h2005', 'h2010', 'h2015', 'h2020']
D = D.dropna(subset=H)
D['ly'] = np.where(D.loss > 0, 2000 + D.loss, 0)
# forest-origin: tall (>=20 m) tree cover in 2000, cleared 2001-2019, planting mapped 2001-2021
F = D[(D.h2000 >= 20) & (D.loss.between(1, 19)) & (D.yop >= 1990)].copy()
F['lag'] = F.yop - F.ly
out = {}
out['n_forest_origin'] = len(F)
lagt = F.groupby('iso').lag.describe(percentiles=[.1, .25, .5, .75, .9]); print(lagt)
F2 = F[F.yop >= 2001]
out['lag_median'] = float(F2.lag.median()); out['lag_mean_0_10'] = float(F2.lag[F2.lag.between(-2, 10)].mean())
out['lag_share_le1'] = float((F2.lag <= 1).mean()); out['lag_share_neg'] = float((F2.lag < 0).mean()); out['lag_share_ge4'] = float((F2.lag >= 4).mean())
lag_hist = F2.lag.clip(-5, 12).value_counts(normalize=True).sort_index(); lag_hist.to_csv(O + 'yop_lag_hist.csv')
lag_by_iso = F2.groupby('iso').lag.median().to_dict(); out['lag_by_iso'] = lag_by_iso
lag_by_ly = F2.groupby('ly').lag.median(); lag_by_ly.to_csv(O + 'yop_lag_by_year.csv')
print('lag', {k: (round(v, 3) if isinstance(v, float) else v) for k, v in out.items()})
# heights in 2020 by age since clearing and by planting age (forest origin, single planting)
F['age_c'] = 2020 - F.ly; F['age_p'] = 2020 - F.yop
hc = F[F.yop >= 2001].groupby('age_c').h2020.agg(['mean', 'median', 'size'])
hp = F[F.yop >= 2001].groupby('age_p').h2020.agg(['mean', 'median', 'size'])
hc.to_csv(O + 'yop_h_by_agec.csv'); hp.to_csv(O + 'yop_h_by_agep.csv')
# all mapped palm (any origin): height in 2020 by planting age 1-30, excluding pixels with collapse (replanted) after planting
D['age_p'] = 2020 - D.yop
drop = np.zeros(len(D), bool)
pairs = [('h2000', 'h2005', 2005), ('h2005', 'h2010', 2010), ('h2010', 'h2015', 2015), ('h2015', 'h2020', 2020)]
for a, b, yr in pairs:
    drop |= ((D[a] >= 8) & (D[b] <= 3) & (D.yop < yr - 8)).values
D['collapse'] = drop
old = D[D.yop.between(1990, 2000)]
out['replant_share_yop1990_2000'] = float(old.collapse.mean())
out['replant_share_by_iso'] = old.groupby('iso').collapse.mean().round(3).to_dict()
# per-epoch replanting rate among plantations aged >=15 at epoch start
rr = {}
for a, b, yr in pairs[1:]:
    el = D[(D.yop >= 1990) & (D.yop <= yr - 5 - 15)]
    if len(el): rr[yr] = float(((el[a] >= 8) & (el[b] <= 3)).mean())
out['collapse_rate_5yr_age15plus'] = rr
print('replant', out['replant_share_yop1990_2000'], out['replant_share_by_iso'], rr)
P = D[(~D.collapse) & D.yop.between(1990, 2019)]
hpa = P.groupby(['age_p']).h2020.agg(['mean', 'median', 'size']); hpa.to_csv(O + 'yop_h_by_agep_all.csv')
hpi = P.groupby(['iso', 'age_p']).h2020.mean().unstack(0); hpi.to_csv(O + 'yop_h_by_agep_iso.csv')
# old-age extrapolation test: CR fit on planting ages 1-19 (single planting), predict ages 20-30
cr = lambda a, Hm, k, p: Hm * (1 - np.exp(-k * a)) ** p
fit = hpa[(hpa.index >= 1) & (hpa.index <= 19)]
par, _ = curve_fit(cr, fit.index.values.astype(float), fit['mean'].values, p0=[15, 0.15, 1.5], maxfev=20000)
ex = hpa[(hpa.index >= 20) & (hpa.index <= 30)].copy(); ex['pred'] = cr(ex.index.values.astype(float), *par)
ex['err_pct'] = 100 * (ex.pred / ex['mean'] - 1); print('CR(1-19) params', par.round(3)); print(ex.round(2))
out['cr_params_1_19'] = par.tolist(); out['old_age_err_pct_mean'] = float(ex.err_pct.mean())
out['old_age_err_pct_by_age'] = ex.err_pct.round(1).to_dict()
# same test using age since clearing curve: fit on forest-origin age_c 1-19
fitc = hc[(hc.index >= 1) & (hc.index <= 19)]
parc, _ = curve_fit(cr, fitc.index.values.astype(float), fitc['mean'].values, p0=[15, 0.15, 1.5], maxfev=20000)
out['cr_params_agec'] = parc.tolist()
# rotation-mean height (ages 0.5..24.5) from planting-age curve: observed (ages<=30 single planting) vs CR extrapolated
ag = np.arange(25) + 0.5
obs_rot = np.interp(ag, hpa.index.values.astype(float), hpa['mean'].values)
out['rot_mean_h_obs'] = float(obs_rot.mean()); out['rot_mean_h_cr119'] = float(cr(ag, *par).mean())
# lag-shifted comparison: planting-age curve shifted by median lag vs age-since-clearing curve
json.dump(out, open(O + 'yop_validation.json', 'w'), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
F[['lon', 'lat', 'iso', 'isl', 'ly', 'yop', 'lag', 'h2020']].sample(min(len(F), 400000), random_state=1).to_parquet(O + 'yop_forest_origin_sample.parquet')
D[['lon', 'lat', 'iso', 'yop', 'h2020', 'collapse']].sample(min(len(D), 600000), random_state=1).to_parquet(O + 'yop_all_sample.parquet')
