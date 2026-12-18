"""Fit the hierarchical growth models (growth_model.SPECS) and write posterior height curves to data/model/.
Usage: python fit_growth_models.py [name ...]   (default: palm_meta palm_pot)
palm_meta and palm_pot are provided in data/model/; the industrial and smallholder fits (palmind_*, palmsh_*) feed
analysis/prodsys.py and are not stored because of their size. MCMC draws depend on the PyMC version."""
import sys, numpy as np, pandas as pd, arviz as az
import growth_model as H
from paths import MODEL

which = sys.argv[1:] or ['palm_meta', 'palm_pot']
d = H.heights()
for nm in which:
    m, src, a, b = H.SPECS[nm]
    x = H.prep(d, m, src, a, b)
    print(nm, len(x), x.tile_id.nunique(), x.region.value_counts().to_dict(), flush=True)
    idata, regs = H.fit(x)
    summ = az.summary(idata, var_names=['mu15', 's15', 'muk', 'sk', 'q', 'su', 'se', 'l15', 'lk'])
    print(summ.round(3).to_string(), flush=True); print('divergences', int(idata.sample_stats.diverging.sum()), flush=True)
    ages, cur = H.curves(idata, regs)
    keys = list(cur)
    np.savez_compressed(MODEL + f'posterior_{nm}.npz', ages=ages, regions=np.array(keys), curves=np.stack([cur[r] for r in keys]), fit_regions=np.array(regs))
    s = pd.DataFrame(summ).copy(); s.insert(0, 'param', s.index); s.insert(0, 'model', nm)
    s.to_csv(MODEL + f'posterior_summary_{nm}.csv', index=False)
