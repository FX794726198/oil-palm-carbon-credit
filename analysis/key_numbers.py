"""Carbon held by oil palm landscapes in Indonesia and Malaysia by window (central estimate and each route):
median and 5-95% range, Mg C/ha -> results/numbers_v2.json."""
import json, numpy as np
import palm_carbon as F
from paths import RES

q = lambda v: [float(np.median(v)), float(np.percentile(v, 5)), float(np.percentile(v, 95))]
out = {}
for c in ['Indonesia', 'Malaysia']:
    Cm = F.palm_curve(c, 'ens'); v = F.window_vals(Cm, [2010], 25)
    out[f'palm_{c}'] = {w: q(v[w]) for w in ['w5', 'w20', 'rot']}
    out[f'palm_{c}']['c25'] = q(np.array([np.interp(25, F.ages, Cm[:, j]) for j in range(Cm.shape[1])]))
    for r in ['A', 'A2', 'B']:
        Cr = F.palm_curve(c, r); vr = F.window_vals(Cr, [2010], 25); out[f'palm_{c}_{r}'] = {w: q(vr[w]) for w in ['w5', 'w20', 'rot']}
json.dump(out, open(RES + 'numbers_v2.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
