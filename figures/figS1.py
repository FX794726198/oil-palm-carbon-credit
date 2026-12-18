"""Supplementary Fig. S1: regional growth curves of oil palm landscapes (Meta and Landsat-GEDI heights)."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'analysis'))
import numpy as np, pandas as pd
from style import *
from growth_model import heights, load_posterior
from scipy.stats import spearmanr
H = heights()
P = load_posterior
def binned(masks, src, region):
    x = H[H['mask'].isin(masks) & H.code.between(1, 24) & (H.region == region)]
    g = x.groupby('code')[['p', 'pv', 'm', 'mv']].sum(); n = g.mv if src == 'meta' else g.pv
    v = (g.m / g.mv) if src == 'meta' else (g.p / g.pv)
    return 19 - g.index.values, v.values, n.values

# ---------- Fig. S1: regional oil palm curves ----------
PM, PP = P('palm_meta'), P('palm_pot'); a = PM['ages']
regs = ['Sumatra-Peninsula', 'Borneo', 'Sulawesi', 'New Guinea', 'Philippines', 'Mainland SE Asia', 'West Africa', 'Central Africa',
        'Central America', 'Andes-Pacific', 'Brazil']
fig, axs = plt.subplots(3, 4, figsize=(180 * MM, 120 * MM), sharex=True, sharey=True, gridspec_kw=dict(hspace=0.35, wspace=0.12, left=0.07, right=0.99, top=0.95, bottom=0.08))
for ax, r in zip(axs.flat, regs):
    for Pp, src, c, mina in [(PM, 'meta', COL['palm'], 6), (PP, 'pot', COL['blue'], 1)]:
        d = Pp['data']; pr = np.zeros(len(d))
        for rr, vv in Pp['curves'].items():
            m = (d.region == rr).values
            if rr != 'global' and m.any(): pr[m] = np.interp(d.age.values[m], a, np.median(np.asarray(vv), 1))
        kk = (d.n * d.h).sum() / (d.n * pr).sum()
        v = np.asarray(Pp['curves'][r]) * kk
        ax.fill_between(a, np.percentile(v, 5, 1), np.percentile(v, 95, 1), color=c, alpha=0.18, lw=0)
        ax.plot(a, np.median(v, 1), color=c, lw=1.3)
        ag, h, n = binned(['palm_ind', 'palm_sh'], src, r); ok = (ag >= mina) & (n >= 50)
        ax.scatter(ag[ok], h[ok], s=5 + 25 * np.sqrt(n[ok] / n[ok].max()), color='white', edgecolor=c, lw=0.6, zorder=3)
    nt = PM['data'][PM['data'].region == r].tile_id.nunique()
    ax.set_title(f"{r.replace('Sumatra-Peninsula', 'Sumatra–Malaya').replace('Andes-Pacific', 'Andes–Pacific')} ({nt} cells)", loc='left', fontsize=8.3, pad=2)
    ax.set_xlim(0, 30); ax.set_ylim(0, 25)
axs.flat[-1].axis('off')
axs.flat[-1].plot([], [], color=COL['palm'], lw=1.3, label='Meta mean height'); axs.flat[-1].plot([], [], color=COL['blue'], lw=1.3, label='Landsat–GEDI height')
axs.flat[-1].legend(loc='center left', fontsize=8.3, bbox_to_anchor=(0.02, 0.5), frameon=False)
for ax in axs[-1, :]: ax.set_xlabel('Years since clearing')
for ax in axs[:, 0]: ax.set_ylabel('Canopy height (m)')
fig.savefig(OUT + 'FigS1.png'); plt.close(fig)

