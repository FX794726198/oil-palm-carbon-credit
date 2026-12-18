"""Oil palm canopy height by years since clearing for three kinds of cleared land (primary forest, other closed forest,
sparse tree cover) from the cell sums -> results/palm_h_by_lossclass.csv (Fig. S2)."""
import numpy as np, pandas as pd
from paths import CELLS, RES

d = pd.read_csv(CELLS + 'tiles_heights.csv')
d = d[d['mask'].isin(['palm_ind', 'palm_sh'])]
d['cls'] = np.select([d.code.between(1, 24), d.code.between(101, 124), d.code.between(201, 224)], ['primary', 'other', 'sparse'], 'none')
d['ly'] = np.where(d.cls == 'primary', d.code, np.where(d.cls == 'other', d.code - 100, np.where(d.cls == 'sparse', d.code - 200, np.nan)))
x = d[d.cls != 'none']; x = x[(x.ly >= 1) & (x.ly <= 18)]
x['age'] = 19 - x.ly
g = x.groupby(['cls', 'age'])[['p', 'pv', 'm', 'mv']].sum(); g['hp'] = g.p / g.pv; g['hm'] = g.m / g.mv
print(g.hp.unstack(0).round(1)); print(g.hm.unstack(0).round(2))
g.to_csv(RES + 'palm_h_by_lossclass.csv')
