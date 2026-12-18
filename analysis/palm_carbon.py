"""Carbon held by oil palm landscapes after forest clearing (Monte Carlo, N draws), and the accounting windows.

Three height-to-carbon routes give total biomass carbon including roots (Mg C/ha) by years since clearing:
  A  (route 1): Meta mean canopy height -> Nunes et al. 2017 airborne-lidar model ACD = 1.494 TCH^1.107, Meta bias U(0.85, 1.15)
  A2 (route 2): Landsat-GEDI height used as TCH -> same lidar model
  B  (route 3): GEDI L4A footprint biomass by time since clearing, anchored at maturity by plantations without loss since 2001
                (carbon fraction U(0.46, 0.49))
Root:shoot multiplier U(1.20, 1.35). Region curves (posterior median cell) are rescaled to area-weighted landscape means (kappa).
The central estimate draws route A2 or B with equal probability; route A is reported as the lowest-carbon bound.
Windows: w5 = C(5), w20 = C(20), rot = mean C over a 25-year rotation, real = C(2023 - year + 0.5).

Importing this module builds the draws; running it writes results/stock_curves.csv."""
import json, numpy as np, pandas as pd
from paths import MODEL, CELLS, DEDUCE, RES
from regions import REG
from growth_model import load_posterior

rng = np.random.default_rng(11)
N = 3000
C2 = 44 / 12 / 1e6
A_N, B_N = 1.494, 1.107
S_DEDUCE = 52.28          # DeDuCE oil palm stock (Mg C/ha) subtracted in the year of clearing


def kappa(P, b):
    d = P['data']; ages = P['ages']; pred = np.zeros(len(d))
    for r, v in P['curves'].items():
        if r == 'global': continue
        m = (d.region == r).values
        if m.any(): pred[m] = np.interp(d.age.values[m], ages, np.median(np.asarray(v), axis=1))
    return (d.n * d.h ** b).sum() / (d.n * pred ** b).sum()


def draws(P, region, idx):
    v = np.asarray(P['curves'][region if region in P['curves'] else 'global']); return v[:, idx % v.shape[1]]


PA, PP = load_posterior('palm_meta'), load_posterior('palm_pot')
ages = PA['ages']
kA, kP = kappa(PA, B_N), kappa(PP, B_N)
iA = rng.integers(0, 10 ** 9, N); iP = rng.integers(0, 10 ** 9, N)
_ = rng.integers(0, 10 ** 9, N)      # third index stream, unused for oil palm; kept so that all later draws match the published run
beta = rng.uniform(0.85, 1.15, N); eps = np.exp(rng.normal(0, 0.2, N)); R = rng.uniform(1.20, 1.35, N)
gb = np.load(MODEL + 'gedi_palm_boot.npy'); gsel = gb[rng.integers(0, len(gb), N)]
cf = rng.uniform(0.46, 0.49, N); epsB = np.exp(rng.normal(0, 0.15, N))


def palm_route(route, region):
    if route == 'A':
        return A_N * (beta * draws(PA, region, iA)) ** B_N * kA * eps * R
    if route == 'A2':
        return A_N * draws(PP, region, iP) ** B_N * kP * eps * R
    c0, cm, k = gsel[:, 0], gsel[:, 1], gsel[:, 2]
    agb = c0[None, :] + (cm - c0)[None, :] * (1 - np.exp(-k[None, :] * ages[:, None]))
    return agb * cf * R * epsB


ROUTES = ['A', 'A2', 'B']
pick = rng.integers(1, 3, N)          # central ensemble: each draw takes route A2 (1) or B (2)

# country -> region mixture, weighted by mapped oil palm on land cleared 2001-2019 in the screened cells
t = pd.read_csv(CELLS + 'tiles_sel.csv'); t['region'] = t.box.str[:3].map(REG)
t.loc[(t.box.str[:3] == 'phi') & (t.x < 120), 'region'] = 'Borneo'
pw = t.groupby('region').palm_l.sum()
def mix(regs): w = pw.reindex(regs).fillna(0); return (w / w.sum()).to_dict()
CMAP = {'Indonesia': mix(['Sumatra-Peninsula', 'Borneo', 'Sulawesi', 'New Guinea']), 'Malaysia': mix(['Sumatra-Peninsula', 'Borneo'])}
for c in ['Thailand', 'Myanmar', 'Cambodia', 'Vietnam', 'Laos', "Lao People's Democratic Republic", 'Viet Nam']: CMAP[c] = {'Mainland SE Asia': 1}
for c in ['Philippines']: CMAP[c] = {'Philippines': 1}
for c in ['Papua New Guinea', 'Solomon Islands']: CMAP[c] = {'New Guinea': 1}
for c in ['Peru', 'Ecuador', 'Colombia']: CMAP[c] = {'Andes-Pacific': 1}
for c in ['Brazil', 'Venezuela', 'Bolivia', 'Paraguay', 'Suriname', 'Guyana']: CMAP[c] = {'Brazil': 1}
for c in ['Guatemala', 'Honduras', 'Mexico', 'Nicaragua', 'Costa Rica', 'Panama', 'Dominican Republic', 'Belize']: CMAP[c] = {'Central America': 1}
for c in ['Liberia', 'Sierra Leone', "Côte d'Ivoire", 'Ghana', 'Guinea', 'Togo', 'Benin', 'Guinea-Bissau']: CMAP[c] = {'West Africa': 1}
for c in ['Nigeria', 'Cameroon', 'Gabon', 'Republic of the Congo', 'Democratic Republic of the Congo', 'Central African Republic',
          'Equatorial Guinea', 'Uganda', 'Burundi', 'Rwanda', 'Angola', 'Tanzania']: CMAP[c] = {'Central Africa': 1}

curve_cache = {}
def palm_curve(country, route):
    """(ages x N) carbon curve for a producer country; route 'ens' is the central estimate."""
    key = (country, route)
    if key not in curve_cache:
        m = CMAP.get(country, {'global': 1})
        if route == 'ens':
            parts = [sum(w * palm_route(r, reg) for reg, w in m.items()) for r in ROUTES]
            curve_cache[key] = np.where(pick[None, :] == 0, parts[0], np.where(pick[None, :] == 1, parts[1], parts[2]))
        else:
            curve_cache[key] = sum(w * palm_route(route, reg) for reg, w in m.items())
    return curve_cache[key]


def window_vals(Cm, years, rot):
    """per-draw stock (Mg C/ha) for each window; real is (n_years x N)"""
    at = lambda a: np.array([np.interp(a, ages, Cm[:, j]) for j in range(Cm.shape[1])]).T   # (len(a), N)
    out = {'w5': at(np.array([5.0]))[0], 'w20': at(np.array([20.0]))[0], 'rot': at(np.arange(rot) + 0.5).mean(0)}
    out['real'] = at(2023 - np.asarray(years, float) + 0.5)
    return out


# DeDuCE v2.1 oil palm rows (country x year): attributed area, net land-use-change emission, stock subtracted
D = pd.read_parquet(DEDUCE + 'deduce_v21_oilpalm.parquet')
D['S'] = S_DEDUCE; D['credit'] = D.area * D.S * C2; D['gross'] = D.em + D.credit; D['grp2'] = 'palm'

if __name__ == '__main__':
    print(f'kappa A {kA:.3f}  A2 {kP:.3f}; country mix', json.dumps({k: {r: round(w, 2) for r, w in v.items()} for k, v in CMAP.items() if k in ('Indonesia', 'Malaysia')}))
    q = lambda x: f'{np.median(x):5.1f} [{np.percentile(x, 5):4.1f}-{np.percentile(x, 95):4.1f}]'
    stocks = []
    for route in ROUTES + ['ens']:
        Cm = palm_curve('Indonesia', route); v = window_vals(Cm, [2010], 25)
        print(f'Indonesia {route:3s} C5 {q(v["w5"])} C20 {q(v["w20"])} rot {q(v["rot"])} C25 {q(np.array([np.interp(25, ages, Cm[:, j]) for j in range(N)]))}')
        for a in ages: stocks.append(dict(crop='palm', route=route, age=a, med=np.median(Cm[ages == a]), lo=np.percentile(Cm[ages == a], 5), hi=np.percentile(Cm[ages == a], 95)))
    pd.DataFrame(stocks).to_csv(RES + 'stock_curves.csv', index=False)
