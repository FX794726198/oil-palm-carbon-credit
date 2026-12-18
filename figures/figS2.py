"""Supplementary Fig. S2: oil palm canopy height by years since clearing for three kinds of cleared land (primary forest, other forest
with >=50% cover, sparser tree cover); Landsat-GEDI (a) and Meta (b)."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'analysis'))
import numpy as np, pandas as pd
from style import *
from paths import RES
g = pd.read_csv(RES + 'palm_h_by_lossclass.csv')
fig, axs = plt.subplots(1, 2, figsize=(180 * MM, 62 * MM), gridspec_kw=dict(wspace=0.22, left=0.075, right=0.985, top=0.93, bottom=0.17))
CL = dict(primary=('#191919', 'Primary forest'), other=('#f47230', 'Other forest (≥50% cover)'), sparse=('#9a9a9a', 'Sparser tree cover'))
for ax, col, yl, lab in [(axs[0], 'hp', 18, 'Landsat–GEDI height (m)'), (axs[1], 'hm', 16, 'Meta mean height (m)')]:
    for k, (c, l) in CL.items():
        x = g[g.cls == k]
        if col == 'hm': x = x[x.age >= 6]
        ax.plot(x.age, x[col], color=c, lw=1.0, marker='o', ms=3, label=l)
    ax.set_xlim(0, 19); ax.set_xticks([0, 5, 10, 15]); ax.set_ylim(0, yl); ax.set_yticks([0, 5, 10, 15]); ax.set_xlabel('Years since clearing'); ax.set_ylabel(lab)
axs[0].legend(loc='lower right', handlelength=1.6, fontsize=8.5, labelspacing=0.3)
for a, l in zip(axs, 'ab'): letter(a, l, x=-0.1)
fig.savefig(OUT + 'FigS2.png', dpi=400); fig.savefig(OUT + 'FigS2.pdf')
