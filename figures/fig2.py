"""Fig. 2: growth of oil palm landscapes after forest clearing. (a) mean clearing-to-planting lag per 0.5 degree cell; (b) lag distribution
in Indonesia and Malaysia; (c) canopy height of industrial and smallholder oil palm (Landsat-GEDI, Meta); (d) 2020 canopy height by planting age
and by years since clearing; (e) clearing cohorts of Indonesian converted plots followed through the 2005-2020 maps."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'analysis'))
import json, numpy as np, pandas as pd
from style import *
from paths import RES
import matplotlib.gridspec as gs
from matplotlib.patches import Rectangle, FancyArrow
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm
R = RES; Gd = RES
FW, FH = 180, 122
fig = plt.figure(figsize=(FW * MM, FH * MM))
ext = (95, 120, -6.2, 7.3)
# ---------- (a) lag map
ax = fig.add_axes([0.07, 0.525, 0.555, 0.435])
land(ax, extent=ext, fc='#f2f2f2', ec='#a6a6a6', lw=0.3)
Fo = pd.read_parquet(R + 'yop_forest_origin_sample.parquet'); Fo = Fo[Fo.yop >= 2001]
Fo['cx'] = np.floor(Fo.lon * 2) / 2; Fo['cy'] = np.floor(Fo.lat * 2) / 2
g = Fo.groupby(['cx', 'cy']).agg(n=('lag', 'size'), mean=('lag', lambda v: v.clip(-3, 10).mean())).reset_index(); g = g[g.n >= 100]
bounds = [-3, 0.5, 1, 1.5, 2, 3, 10]
cmap = LinearSegmentedColormap.from_list('lag', ['#fde9d4', '#f9a66c', '#d9541a', '#7a2a07'], N=len(bounds) - 1); norm = BoundaryNorm(bounds, cmap.N)
for _, r in g.iterrows():
    ax.add_patch(Rectangle((r.cx, r.cy), 0.5, 0.5, facecolor=cmap(norm(r['mean'])), edgecolor='white', lw=0.25, zorder=2))
ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3]); ax.set_aspect('equal')
xt = [95, 100, 105, 110, 115, 120]; yt = [-5, 0, 5]
ax.set_xticks(xt); ax.set_xticklabels([f'{v}°E' for v in xt]); ax.set_yticks(yt); ax.set_yticklabels(['5°S', '0°', '5°N'])
for s in ['top', 'right']: ax.spines[s].set_visible(True)
ax.grid(color='#bdbdbd', lw=0.3, ls=(0, (2, 2)), zorder=0.5)
for x_, y_, t_ in [(97.2, 0.2, 'Sumatra'), (105.6, 5.6, 'Peninsular\nMalaysia'), (113.0, -1.2, 'Borneo')]:
    ax.text(x_, y_, t_, fontsize=7.8, color='#666666', style='italic', ha='center', va='center', zorder=3)
# key
cax = ax.inset_axes([0.42, 0.105, 0.22, 0.045])
for i in range(len(bounds) - 1): cax.add_patch(Rectangle((i, 0), 1, 1, color=cmap(i), ec='white', lw=0.3))
cax.set_xlim(0, len(bounds) - 1); cax.set_ylim(0, 1); cax.set_yticks([])
cax.set_xticks(range(1, len(bounds) - 1)); cax.set_xticklabels(['0.5', '1', '1.5', '2', '3'], fontsize=7.8)
for s in cax.spines.values(): s.set_visible(False)
cax.tick_params(length=2, pad=1.5)
cax.set_title('Mean lag (years)', fontsize=7.8, pad=2.5, loc='left')
# north arrow and scale bar
ax.annotate('', xy=(96.0, 6.9), xytext=(96.0, 5.6), arrowprops=dict(arrowstyle='-|>', color='#191919', lw=0.8, mutation_scale=7))
ax.text(96.0, 5.45, 'N', ha='center', va='top', fontsize=8.3)
x0, y0, km = 115.0, -5.6, 300; dx = km / 111.32
ax.plot([x0, x0 + dx], [y0, y0], color='#191919', lw=1.2, solid_capstyle='butt'); ax.plot([x0, x0], [y0 - 0.12, y0 + 0.12], color='#191919', lw=0.6)
ax.plot([x0 + dx, x0 + dx], [y0 - 0.12, y0 + 0.12], color='#191919', lw=0.6)
ax.text(x0 + dx / 2, y0 + 0.2, f'{km} km', ha='center', va='bottom', fontsize=7.8)
letter(ax, 'a', x=-0.07)
# ---------- (b) lag distribution
ax = fig.add_axes([0.725, 0.575, 0.265, 0.385])
lag = Fo.copy(); lag['l'] = lag.lag.clip(-3, 10)
h = lag.groupby('iso').l.value_counts(normalize=True).unstack(0).fillna(0) * 100
xs = h.index.values
for j, (iso, c, lab) in enumerate([('IDN', '#4d4d4d', 'Indonesia'), ('MYS', '#b3b3b3', 'Malaysia')]):
    ax.bar(xs + (j - 0.5) * 0.4, h[iso].values, width=0.4, color=c, lw=0, label=lab)
ax.set_xticks([-3, 0, 3, 6, 9]); ax.set_xticklabels(['≤−3', '0', '3', '6', '≥9'][:4] + ['9'])
ax.set_xticks([-3, 0, 3, 6, 10]); ax.set_xticklabels(['≤−3', '0', '3', '6', '≥10'])
ax.set_xlabel('Planting year − clearing year'); ax.set_ylabel('Share of pixels (%)'); ax.set_ylim(0, 50)
ax.legend(loc='upper right', handlelength=1.0, borderaxespad=0.1)
J = json.load(open(R + 'yop_validation.json'))
letter(ax, 'b', x=-0.25)
# ---------- bottom row
Gb = gs.GridSpec(1, 3, figure=fig, wspace=0.42, left=0.07, right=0.99, top=0.43, bottom=0.085)
# (c) industrial vs smallholder
ax = fig.add_subplot(Gb[0])
pc = pd.read_csv(R + 'prodsys_curves.csv'); PS = json.load(open(R + 'prodsys.json'))
SC = dict(palmind=('#f47230', 'Industrial'), palmsh=('#6a4ce2', 'Smallholder'))
for sysn, (c, lab) in SC.items():
    for src, ls, lw in [('pot', '-', 1.6), ('meta', (0, (3, 1.5)), 1.2)]:
        x = pc[(pc.sys == sysn) & (pc.src == src)]
        if src == 'pot': ax.fill_between(x.age, x.lo, x.hi, color=c, alpha=0.15, lw=0)
        ax.plot(x.age, x.med, color=c, lw=lw, ls=ls)
ax.set_xlim(0, 25); ax.set_ylim(0, 18); ax.set_xlabel('Years since clearing'); ax.set_ylabel('Canopy height (m)')
l1 = ax.legend(handles=[Line2D([], [], color=SC['palmind'][0], lw=1.6, label='Industrial'),
                        Line2D([], [], color=SC['palmsh'][0], lw=1.6, label='Smallholder')],
               loc='lower right', handlelength=1.6, labelspacing=0.25, borderaxespad=0.1)
ax.add_artist(l1)
ax.legend(handles=[Line2D([], [], color='#4d4d4d', lw=1.6, label='Landsat–GEDI height'), Line2D([], [], color='#4d4d4d', lw=1.2, ls=(0, (3, 1.5)), label='Meta mean height')],
          loc='upper left', handlelength=1.6, labelspacing=0.25, borderaxespad=0.1)
letter(ax, 'c', x=-0.2)
# (d) planting-age validation
ax = fig.add_subplot(Gb[1])
hp = pd.read_csv(R + 'yop_h_by_agep_all.csv'); hc = pd.read_csv(R + 'yop_h_by_agec.csv')
hp = hp[(hp.age_p >= 1) & (hp.age_p <= 30)]; hc = hc[(hc.age_c >= 1) & (hc.age_c <= 19)]
ax.axvspan(19.5, 30.5, color='#ececec', lw=0, zorder=0)
cr = lambda a, Hm, k, p: Hm * (1 - np.exp(-k * a)) ** p
P1 = J['cr_params_1_19']; aa = np.linspace(0.5, 30, 120)
ax.plot(aa[aa <= 19.5], cr(aa[aa <= 19.5], *P1), color='#191919', lw=1.2, zorder=2)
ax.plot(aa[aa >= 19.5], cr(aa[aa >= 19.5], *P1), color='#191919', lw=1.2, ls=(0, (3, 1.5)), zorder=2)
ax.scatter(hp.age_p, hp['mean'], s=11, color='#f47230', lw=0, zorder=3, label='By planting year (all plantations)')
ax.scatter(hc.age_c, hc['mean'], s=11, facecolor='white', edgecolor='#191919', lw=0.7, marker='s', zorder=3, label='By clearing year (forest origin)')
ax.set_xlim(0, 30.5); ax.set_ylim(0, 18); ax.set_xlabel('Plantation age or years since clearing'); ax.set_ylabel('Canopy height, 2020 (m)')
ax.legend(handles=[Line2D([], [], marker='o', ls='', color='#f47230', ms=3.5, label='Planting age'),
                   Line2D([], [], marker='s', ls='', mfc='white', mec='#191919', mew=0.7, ms=3.5, label='Years since clearing'),
                   Line2D([], [], color='#191919', lw=1.2, label='Fit to ages 1–19')],
          loc='lower right', handlelength=1.4, labelspacing=0.25, borderaxespad=0.1)
letter(ax, 'd', x=-0.2)
# (e) converted plots followed through four maps
ax = fig.add_subplot(Gb[2])
T = pd.read_csv(R + 'plots_cohort_traj.csv')
from matplotlib.colors import Normalize
cm_ = LinearSegmentedColormap.from_list('coh', ['#5c1d02', '#d9541a', '#f9a66c'], N=256); nm_ = Normalize(2001, 2014)
for ly, d in T[T.ly <= 2014].groupby('ly'):
    d = d.sort_values('a')
    if len(d) < 2: continue
    ax.plot(d.a, d.h, color=cm_(nm_(ly)), lw=0.9, marker='o', ms=2.6, mec='white', mew=0.3, zorder=3)
c20 = T[T.epoch == 2020].sort_values('a')
ax.plot(c20.a, c20.h, color='#191919', lw=0.7, ls=(0, (2, 1.5)), marker='o', ms=3.4, mfc='white', mec='#191919', mew=0.7, zorder=4)
ax.set_xlim(0, 20); ax.set_ylim(0, 14); ax.set_xticks([0, 5, 10, 15, 20]); ax.set_xlabel('Years since clearing'); ax.set_ylabel('Canopy height (m)')
ax.legend(handles=[Line2D([], [], color='#191919', lw=0.7, ls=(0, (2, 1.5)), marker='o', ms=3.4, mfc='white', mec='#191919', mew=0.7, label='All cohorts in 2020'),
                   Line2D([], [], color='#d9541a', lw=0.9, marker='o', ms=2.6, mec='white', mew=0.3, label='One cohort, 2005–2020')],
          loc='upper left', handlelength=1.8, labelspacing=0.25, borderaxespad=0.1, fontsize=7.6)
kx = ax.inset_axes([0.55, 0.1, 0.4, 0.045])
kx.imshow(np.linspace(0, 1, 100)[None, :], aspect='auto', cmap=cm_, extent=(2001, 2014, 0, 1))
kx.set_yticks([]); kx.set_xticks([2001, 2007, 2014]); kx.tick_params(length=2, pad=1.5, labelsize=7.6)
for s_ in kx.spines.values(): s_.set_visible(False)
kx.set_title('Clearing year', fontsize=7.6, pad=2.5, loc='left')
letter(ax, 'e', x=-0.2)
fig.savefig(OUT + 'Fig2.png', dpi=400); fig.savefig(OUT + 'Fig2.pdf')
print('ok')
