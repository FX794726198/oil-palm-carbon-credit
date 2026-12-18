"""Fig. 3: carbon of oil palm landscapes against the DeDuCE credit. (a) rotation-mean carbon per 1-degree cell; (b) cells by region;
(c) carbon by years since clearing from the three routes against the credits; (d) carbon held in 2020 on converted plots by clearing year;
(e) industrial and smallholder plots."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'analysis'))
import json, numpy as np, pandas as pd
from style import *
from paths import RES
import matplotlib.gridspec as gs
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm
R = RES; Gd = RES
NUM = json.load(open(R + 'numbers_v2.json'))
c = pd.read_csv(R + 'palm_cells_carbon.csv')
FW, FH = 180, 134
fig = plt.figure(figsize=(FW * MM, FH * MM))
ext = (95, 152, -10, 8)
mw = 0.585; mh = mw * FW * (ext[3] - ext[2]) / (ext[1] - ext[0]) / FH
ax = fig.add_axes([0.065, 0.965 - mh, mw, mh])
land(ax, extent=ext, fc='#f2f2f2', ec='#a6a6a6', lw=0.3)
bounds = [0, 20, 30, 41, 52.3, 100]
cmap = LinearSegmentedColormap.from_list('cg', ['#e5f5e0', '#a1d99b', '#41ab5d', '#006d2c', '#00441b'], N=5); norm = BoundaryNorm(bounds, cmap.N)
for _, r in c.iterrows():
    if not (ext[0] <= r.x <= ext[1] and ext[2] <= r.y <= ext[3]): continue
    ax.add_patch(Rectangle((r.x, r.y), 1, 1, facecolor=cmap(norm(r.C_rot)), edgecolor='white', lw=0.3, zorder=2))
ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3]); ax.set_aspect('equal')
xt = [100, 110, 120, 130, 140]; ax.set_xticks(xt); ax.set_xticklabels([f'{v}°E' for v in xt])
ax.set_yticks([-5, 0, 5]); ax.set_yticklabels(['5°S', '0°', '5°N'])
for s in ['top', 'right']: ax.spines[s].set_visible(True)
ax.grid(color='#bdbdbd', lw=0.3, ls=(0, (2, 2)), zorder=0.5)
cax = ax.inset_axes([0.66, 0.70, 0.22, 0.045])
for i in range(5): cax.add_patch(Rectangle((i, 0), 1, 1, color=cmap(i), ec='white', lw=0.3))
cax.set_xlim(0, 5); cax.set_ylim(0, 1); cax.set_yticks([]); cax.set_xticks([1, 2, 3, 4]); cax.set_xticklabels(['20', '30', '41', '52'], fontsize=7.8)
for s in cax.spines.values(): s.set_visible(False)
cax.tick_params(length=2, pad=1.5)
cax.set_title('Rotation-mean carbon\n(Mg C ha$^{-1}$)', fontsize=7.8, pad=2.5, loc='left')
ax.annotate('', xy=(149.5, 7.3), xytext=(149.5, 5.6), arrowprops=dict(arrowstyle='-|>', color='#191919', lw=0.8, mutation_scale=7))
ax.text(149.5, 5.45, 'N', ha='center', va='top', fontsize=8.3)
x0, y0, km = 96.0, -9.0, 500; dx = km / 111.32
ax.plot([x0, x0 + dx], [y0, y0], color='#191919', lw=1.2, solid_capstyle='butt')
for xx in (x0, x0 + dx): ax.plot([xx, xx], [y0 - 0.15, y0 + 0.15], color='#191919', lw=0.6)
ax.text(x0 + dx / 2, y0 + 0.25, f'{km} km', ha='center', va='bottom', fontsize=7.8)
letter(ax, 'a', x=-0.06)
# (b) strip plot by region
ax = fig.add_axes([0.80, 0.965 - mh, 0.19, mh])
order = c.groupby('region').C_rot.median().sort_values().index.tolist()
rng = np.random.default_rng(2)
for i, r in enumerate(order):
    v = c[c.region == r]
    ax.scatter(v.C_rot, i + rng.uniform(-0.22, 0.22, len(v)), s=4 + 14 * np.sqrt(v.n / c.n.max()), color=COL['palm'], alpha=0.55, lw=0, zorder=3)
    ax.plot([v.C_rot.median()] * 2, [i - 0.32, i + 0.32], color='#191919', lw=1.2, zorder=4)
ax.axvline(52.28, color='#191919', lw=0.9); ax.axvline(41.0, color='#191919', lw=0.8, ls=(0, (3, 1.5)))
ax.set_yticks(range(len(order))); ax.set_yticklabels([o.replace('Sumatra-Peninsula', 'Sumatra–Malaya').replace('Mainland SE Asia', 'Mainland SE Asia') for o in order], fontsize=7.8)
ax.set_xlim(0, 80); ax.set_xlabel('Rotation-mean carbon\n(Mg C ha$^{-1}$)'); ax.set_ylim(-0.6, len(order) - 0.4)
letter(ax, 'b', x=-0.75)
# ---------- bottom row
Gb = gs.GridSpec(1, 3, figure=fig, width_ratios=[1.15, 1.0, 1.0], wspace=0.38, left=0.065, right=0.99, top=0.965 - mh - 0.15, bottom=0.125)
ax = fig.add_subplot(Gb[0])
S = pd.read_csv(Gd + 'stock_curves.csv')
for rt, lab, cc in [('A', 'Meta height (low bound)', '#9a9a9a'), ('A2', 'Landsat–GEDI height', '#257de0'), ('B', 'GEDI L4A biomass', '#00b894')]:
    x = S[(S.crop == 'palm') & (S.route == rt)]
    if rt != 'A': ax.fill_between(x.age, x.lo, x.hi, color=cc, alpha=0.14, lw=0)
    ax.plot(x.age, x.med, color=cc, lw=1.4 if rt != 'A' else 1.0, ls='-' if rt != 'A' else (0, (3, 1.5)), label=lab)
x = S[(S.crop == 'palm') & (S.route == 'ens')]; ax.plot(x.age, x.med, color='#191919', lw=1.0, label='Central estimate')
ax.axhline(52.28, color='#191919', lw=1.0); ax.axhline(41.0, color='#191919', lw=0.8, ls=(0, (3, 1.5)))
ax.text(0.5, 53.3, 'DeDuCE credit 52.3', fontsize=7.8, ha='left', va='bottom'); ax.text(0.5, 42.0, 'Root-corrected credit 41.0', fontsize=7.8, ha='left', va='bottom')
m, lo, hi = NUM['palm_Indonesia']['rot']
ax.plot([0.5, 25], [m, m], color=COL['palm'], lw=1.6, solid_capstyle='butt', zorder=5)
ax.text(25.6, m - 0.8, f'rotation\nmean {m:.0f}', color=COL['palm'], fontsize=7.8, ha='left', va='top', linespacing=0.9)
ax.axhline(30.75, color='#4d4d4d', lw=0.8, ls=(0, (1, 1.3)))
ax.text(0.5, 31.6, 'Fixed 75% 30.8', fontsize=7.8, ha='left', va='bottom', color='#4d4d4d')
TM = pd.read_csv(RES + 'tm_carbon_by_age.csv'); TM = TM[(TM.epoch == 2020) & TM.a.between(1, 19) & (TM.n >= 30)]
ax.scatter(TM.a, TM.c, s=11, facecolor='white', edgecolor='#a63603', lw=0.8, zorder=7, label='Converted plots, Indonesia')
for a_, w in [(5, 'w5'), (20, 'w20')]:
    v = NUM['palm_Indonesia'][w][0]; ax.scatter(a_, v, s=16, color=COL['palm'], edgecolor='white', lw=0.6, zorder=6)
    if a_ == 5: ax.annotate(f'C(5) {v:.0f}', xy=(a_, v), xytext=(1.2, 23.5), fontsize=7.8, color=COL['palm'], va='bottom', ha='left',
                            arrowprops=dict(arrowstyle='-', color=COL['palm'], lw=0.5, shrinkA=0, shrinkB=2.5))
    else: ax.text(a_ + 0.7, v - 1.6, f'C({a_}) {v:.0f}', fontsize=7.8, color=COL['palm'], va='top')
ax.set_xlim(0, 30); ax.set_ylim(0, 85); ax.set_xlabel('Years since clearing'); ax.set_ylabel('Biomass carbon (Mg C ha$^{-1}$)')
ax.legend(loc='upper left', handlelength=1.6, labelspacing=0.2, borderaxespad=0.1, fontsize=7.6)
letter(ax, 'c', x=-0.17)
# (d) carbon held in 2020 by clearing cohort, converted plots
J2 = json.load(open(R + 'treemap_match2.json')); J1 = json.load(open(R + 'treemap_match.json'))
ax = fig.add_subplot(Gb[1])
co = J2['cohort']; labs = list(co['C2020'].keys())
v = [co['C2020'][k] for k in labs]; vp = [co['C2020_potequiv'][k] for k in labs]
xs = np.arange(len(labs))
ax.bar(xs - 0.18, v, width=0.34, color='#d9541a', lw=0, label='Plot heights')
ax.bar(xs + 0.18, vp, width=0.34, color='#f9a66c', lw=0, label='Rescaled to model heights')
for v_, ls in [(41.0, (0, (3, 1.5))), (30.75, (0, (1, 1.3)))]: ax.axhline(v_, color='#191919', lw=0.8, ls=ls)
ax.text(3.6, 41.8, 'root-corrected 41', fontsize=7.8, ha='right', va='bottom'); ax.text(3.6, 31.5, 'fixed 75% 30.8', fontsize=7.8, ha='right', va='bottom')
for x, k in zip(xs, labs): ax.text(x - 0.18, co['C2020'][k] + 0.8, f"{100 * co['share_fixed'][k]:.0f}%", fontsize=7.8, ha='center', va='bottom')
ax.set_xticks(xs); ax.set_xticklabels([l.replace('20', '', 1).replace('–20', '–') for l in labs])
ax.set_xticklabels(['2001–\n2005', '2006–\n2010', '2011–\n2015', '2016–\n2019'])
ax.set_xlabel('Clearing cohort'); ax.set_ylabel('Carbon held in 2020 (Mg C ha$^{-1}$)')
ax.set_ylim(0, 57); ax.set_xlim(-0.6, 3.6)
ax.legend(loc='upper left', handlelength=1.0, borderaxespad=0.1, fontsize=7.6, labelspacing=0.25)
letter(ax, 'd', x=-0.2)
# (e) industrial and smallholder plots within common cells
ax = fig.add_subplot(Gb[2])
P = pd.read_csv(R + 'tm_prodsys_by_age.csv'); P = P[P.age.between(1, 19)]
for sy, cl, lab in [('ind', '#f47230', 'Industrial'), ('sh', '#6a4ce2', 'Smallholder')]:
    t = P[P.sys == sy]; ax.plot(t.age, t.c, color=cl, lw=1.2, marker='o', ms=3, mfc=cl, mec='white', mew=0.4, label=lab)
ax.axvspan(9.5, 19.5, color='#f2f2f2', lw=0, zorder=0)
PS = J1['prodsys_common']
ax.text(14.5, 4.0, f"ratio {PS['paired_ratio_sh_ind_age10_19'][0]:.2f}", fontsize=7.8, ha='center', va='bottom', color='#4d4d4d')
ax.set_xlim(0, 20); ax.set_xticks([0, 5, 10, 15, 20]); ax.set_ylim(0, 40); ax.set_xlabel('Years since clearing'); ax.set_ylabel('Biomass carbon (Mg C ha$^{-1}$)')
ax.legend(loc='upper left', handlelength=1.4, borderaxespad=0.1, fontsize=7.6, labelspacing=0.25)
letter(ax, 'e', x=-0.2)
fig.savefig(OUT + 'Fig3.png', dpi=400); fig.savefig(OUT + 'Fig3.pdf')
print('ok', PS)
