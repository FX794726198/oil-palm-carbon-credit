"""Bayesian hierarchical growth model of oil palm canopy height against years since forest clearing.

log(y_ia) = log H_r(a) + u_i + e_ia,   H_r(a) = H15_r * ((1 - exp(-k_r a)) / (1 - exp(-15 k_r)))**q
log H15_r ~ N(mu15, s15), log k_r ~ N(muk, sk), q ~ LogNormal; u_i ~ N(0, su) cell effects;
e_ia ~ N(0, sqrt(se^2 + c^2 / neff)) with neff = pixel count / 10 (30 m pixels).
Fitted separately for each height product (Meta 1 m mean height; Landsat-GEDI 30 m height) with NUTS (PyMC).

`load_posterior(name)` returns the posterior height curves used by every downstream script, together with the
fitted data table (rebuilt from data/cells/tiles_heights.csv with the same selection as the fit)."""
import numpy as np, pandas as pd
from paths import CELLS, MODEL

# name: (plantation masks, height product, first and last loss year used)
SPECS = {'palm_meta': (['palm_ind', 'palm_sh'], 'meta', 1, 13),
         'palm_pot': (['palm_ind', 'palm_sh'], 'pot', 1, 18),
         'palmind_meta': (['palm_ind'], 'meta', 1, 13), 'palmind_pot': (['palm_ind'], 'pot', 1, 18),
         'palmsh_meta': (['palm_sh'], 'meta', 1, 13), 'palmsh_pot': (['palm_sh'], 'pot', 1, 18)}
AREF = 15.0


def prep(d, mask_list, src, lymin, lymax):
    """Cell x loss-year units on primary forest cleared in year `ly` (codes 1-24): mean height h, pixel count n, age."""
    x = d[d['mask'].isin(mask_list) & d.code.between(1, 24)].copy()
    x = x.groupby(['region', 'box', 'x', 'y', 'code'], as_index=False)[['p', 'pv', 'm', 'mv']].sum()
    x['ly'] = x.code
    if src == 'meta':
        x['h'] = x.m / x.mv; x['n'] = x.mv; x['age'] = 19.0 - x.ly  # nominal image year 2019
    else:
        x['h'] = x.p / x.pv; x['n'] = x.pv; x['age'] = 19.0 - x.ly  # Landsat-GEDI height for 2019
    x = x[(x.ly >= lymin) & (x.ly <= lymax) & (x.n >= 50) & (x.h > 0.3)].copy()
    x['tile_id'] = x.box + '_' + x['x'].astype(str) + '_' + x['y'].astype(str)
    return x


def fit(x, draws=2000, tune=2000, seed=1, target_accept=0.97):
    """H_r(a) parametrised by the height at 15 years (well identified)."""
    import pymc as pm
    reg = pd.Categorical(x.region); tile = pd.Categorical(x.tile_id)
    with pm.Model():
        mu15 = pm.Normal('mu15', np.log(7), 0.7); s15 = pm.HalfNormal('s15', 0.4)
        muk = pm.Normal('muk', np.log(0.12), 0.7); sk = pm.HalfNormal('sk', 0.4)
        q = pm.LogNormal('q', np.log(1.5), 0.4)
        z15 = pm.Normal('z15', 0, 1, shape=len(reg.categories)); zk = pm.Normal('zk', 0, 1, shape=len(reg.categories))
        one = len(reg.categories) == 1      # single region: region layer collapses onto the mean
        l15 = pm.Deterministic('l15', mu15 + (0 * s15 * z15 if one else s15 * z15)); lk = pm.Deterministic('lk', muk + (0 * sk * zk if one else sk * zk))
        su = pm.HalfNormal('su', 0.4); zu = pm.Normal('zu', 0, 1, shape=len(tile.categories))
        se = pm.HalfNormal('se', 0.3); c = 0.6
        a = x.age.values; kk = pm.math.exp(lk[reg.codes])
        mu = l15[reg.codes] + q * (pm.math.log1mexp(-kk * a) - pm.math.log1mexp(-kk * AREF)) + su * zu[tile.codes]
        sd = pm.math.sqrt(se ** 2 + c ** 2 / (x.n.values / 10.0))
        pm.Normal('obs', mu, sd, observed=np.log(x.h.values))
        idata = pm.sample(draws=draws, tune=tune, chains=4, cores=4, target_accept=target_accept, random_seed=seed, progressbar=False)
    return idata, list(reg.categories)


def curves(idata, regs, ages=np.arange(0.5, 30.5, 0.5)):
    post = idata.posterior
    st = lambda v: post[v].stack(s=('chain', 'draw')).values
    l15, lk, q, mu15, muk = st('l15'), st('lk'), st('q'), st('mu15'), st('muk')
    f = lambda L, K: np.exp(L)[None, :] * ((1 - np.exp(-np.exp(K)[None, :] * ages[:, None])) / (1 - np.exp(-np.exp(K)[None, :] * AREF))) ** q[None, :]
    out = {r: f(l15[i], lk[i]) for i, r in enumerate(regs)}
    out['global'] = f(mu15, muk)
    return ages, out


def heights():
    return pd.read_csv(CELLS + 'tiles_heights.csv')


def load_posterior(name):
    """dict(ages, curves={region: (ages x draws)}, regs, data) for a fitted model in data/model/posterior_<name>.npz."""
    z = np.load(MODEL + f'posterior_{name}.npz')
    regs = [str(r) for r in z['regions']]
    m, src, a, b = SPECS[name]
    return dict(ages=z['ages'], curves={r: z['curves'][i] for i, r in enumerate(regs)}, regs=[str(r) for r in z['fit_regions']],
                data=prep(heights(), m, src, a, b))
