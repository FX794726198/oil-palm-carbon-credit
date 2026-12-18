"""Cell-level rotation-mean carbon of oil palm landscapes (route A2: Landsat-GEDI height x Nunes lidar model, roots 1.275):
region curve (posterior median) x cell anomaly (pixel-weighted mean log ratio of observed to region-curve height)."""
from paths import RES
from growth_model import load_posterior
import numpy as np, pandas as pd
P = load_posterior('palm_pot'); d = P['data'].copy(); ages = P['ages']
med = {r: np.median(np.asarray(v), 1) for r, v in P['curves'].items()}
d['pred'] = [np.interp(a, ages, med[r]) for a, r in zip(d.age, d.region)]
d['lr'] = np.log(d.h / d.pred)
kP = (d.n * d.h ** 1.107).sum() / (d.n * d.pred ** 1.107).sum()
c = d.groupby(['tile_id', 'region', 'box', 'x', 'y']).apply(lambda g: pd.Series(dict(anom=(g.n * g.lr).sum() / g.n.sum(), n=g.n.sum(), units=len(g))), include_groups=False).reset_index()
ag = np.arange(25) + 0.5
def crot(r, an):
    h = np.interp(ag, ages, med[r]) * np.exp(an)
    return np.mean(1.494 * h ** 1.107) * 1.275 * (kP ** 1)   # kappa applied on H^b scale
c['C_rot'] = [crot(r, a) for r, a in zip(c.region, c.anom)]
c['C5'] = [1.494 * (np.interp(5, ages, med[r]) * np.exp(a)) ** 1.107 * 1.275 * kP for r, a in zip(c.region, c.anom)]
c.to_csv(RES + 'palm_cells_carbon.csv', index=False)
print(len(c), c.C_rot.describe().round(1).to_dict())
print(c.groupby('region').C_rot.agg(['size', 'median', lambda v: np.percentile(v, 10), lambda v: np.percentile(v, 90)]).round(1))
print('share of cells with C_rot >= 41:', (c.C_rot >= 41).mean().round(3), '>=52.28', (c.C_rot >= 52.28).mean().round(3))
w = np.average(c.C_rot, weights=c.n); print('pixel-weighted mean', round(w, 1))
