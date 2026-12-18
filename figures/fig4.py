"""Fig. 4: oil palm net emissions under three ledgers and a fixed credit. (a) net emissions 2001-2023 incl. peat drainage, L0, L1, L2;
(b) change from L1 under four crediting choices; (c) root-corrected credit minus carbon held in 2020 on converted plots per 0.5 degree cell;
(d) common multiplicative bias in observed carbon."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'analysis'))
import json, numpy as np, pandas as pd
from style import *
from paths import RES
import matplotlib.gridspec as gs
from matplotlib.patches import Patch, Rectangle
from matplotlib.lines import Line2D
R = RES; C2 = 44 / 12 / 1e6
L = pd.read_csv(R + 'ledgers_v2.csv'); X = pd.read_parquet(R + 'ledger_rows.parquet'); ST = np.load(R + 'stocks_rows.npz')
def get(set_, peat, led, win='-'):
    r = L[(L.set == set_) & (L.peat == peat) & (L.ledger == led) & (L.window == win)].iloc[0]; return r
fig = plt.figure(figsize=(180 * MM, 124 * MM))
G = gs.GridSpec(2, 2, figure=fig, width_ratios=[1.12, 1], height_ratios=[1.05, 1], hspace=0.62, wspace=0.22, left=0.105, right=0.985, top=0.965, bottom=0.11)
# ---------- (a) waterfall
ax = fig.add_subplot(G[0, 0])
peat = get('palm:all', True, 'L0').net - get('palm:all', False, 'L0').net
L0 = get('palm:all', True, 'L0').net; L1 = get('palm:all', True, 'L1').net; L2 = get('palm:all', True, 'L2', 'rot')
PC = '#8c6d4f'; NC = '#bdbdbd'
def stack(x, tot, lab_top=None):
    ax.bar(x, peat, width=0.6, color='white', edgecolor=PC, hatch='//////', lw=0.6)
    ax.bar(x, tot - peat, bottom=peat, width=0.6, color=NC, lw=0)
stack(0, L0); stack(2, L1); stack(4, L2.net)
ax.bar(1, L1 - L0, bottom=L0, width=0.6, color='#191919', lw=0)
ax.bar(3, L2.net - L1, bottom=L1, width=0.6, color=COL['palm'], lw=0)
ax.errorbar(4, L2.net, yerr=[[L2.net - L2.lo], [L2.hi - L2.net]], color='#191919', lw=0.8, capsize=2)
for x0, x1, y in [(0.3, 0.7, L0), (1.3, 1.7, L1), (2.3, 2.7, L1)]: ax.plot([x0, x1], [y, y], color='#808080', lw=0.5)
FB = json.load(open(R + 'fixed_bias.json')); fx = FB['all']['fixed']
for (w, mk), ly in zip([('w5', '^'), ('real', 'D'), ('fix', '_'), ('w20', 'v')], [6250, 5800, 5350, 4900]):
    if w == 'fix': v = fx; ax.scatter(4.62, v, marker='_', s=40, color='#191919', lw=1.1, zorder=5)
    else: v = get('palm:all', True, 'L2', w).net; ax.scatter(4.45, v, marker=mk, s=14, color=WINC[w], edgecolor='white', lw=0.4, zorder=5)
    ax.plot([4.72 if w == 'fix' else 4.55, 4.85], [v, ly], color='#9a9a9a', lw=0.4)
    ax.text(4.9, ly, {'w5': 'C(5)', 'real': 'realised', 'w20': 'C(20)', 'fix': 'fixed 75%'}[w], fontsize=7.5, va='center')
d75 = get('palm:all', False, 'L0').net * 1.1674 + peat
for x, v, t in [(0, L0, f'{L0:,.0f}'), (1, L1, f'+{L1 - L0:,.0f}'), (2, L1, f'{L1:,.0f}'), (3, L2.net, f'+{L2.net - L1:,.0f}')]:
    ax.text(x, v + 70, t, ha='center', va='bottom', fontsize=7.8)
ax.text(4, L2.hi + 70, f'{L2.net:,.0f}', ha='center', va='bottom', fontsize=7.8)
ax.set_xticks(range(5)); ax.set_xticklabels(['DeDuCE\n(L0)', 'Roots', 'Root-\ncorrected\n(L1)', 'Land-\nscapes', 'Satellite\n(L2)'], fontsize=7.8)
ax.set_xlim(-0.55, 5.75); ax.set_ylim(0, 7000); ax.set_ylabel('Oil palm net emission,\n2001–2023 (Mt CO$_2$)')
ax.legend(handles=[Patch(facecolor=NC, label='Land-use change'), Patch(facecolor='white', edgecolor=PC, hatch='//////', lw=0.6, label='Peat drainage')],
          loc='upper left', handlelength=1.2, labelspacing=0.25, borderaxespad=0.1)
letter(ax, 'a', x=-0.17)
# ---------- (b) forest plot of change vs L1 (direct stratum)
ax = fig.add_subplot(G[0, 1])
rows = [('palm:direct', 'Well-attributed, all producers', 'direct'), ('palm:IDN:direct', 'Well-attributed, Indonesia', 'IDN_direct'),
        ('match', 'Converted-plot curve, Indonesia (211 Mt CO$_2$ on plots)', 'IDN_direct'), ('palm:MYS:direct', 'Well-attributed, Malaysia', 'MYS_direct'), ('palm:all', 'All strata', 'all')]
MT = json.load(open(R + 'treemap_match2.json'))['IDN_direct_vs_L1']['cross2020']
W = [('w5', 'C(5)'), ('real', 'Realised by 2023'), ('rot', 'Rotation mean'), ('w20', 'C(20)')]
for i, (st, lab, fk) in enumerate(rows):
    y0 = len(rows) - 1 - i
    for j, (w, wl) in enumerate(W):
        if st == 'match': c, lo, hi = MT[w]
        else: r = get(st, True, 'L2', w); c, lo, hi = r.chg1, r.chg1_lo, r.chg1_hi
        y = y0 + 0.22 - j * 0.16
        ax.plot([lo, hi], [y, y], color=WINC[w], lw=1.2, solid_capstyle='butt')
        ax.scatter(c, y, s=14, color=WINC[w], edgecolor='white', lw=0.4, zorder=4, marker='D' if st == 'match' else 'o', label=wl if i == 0 else None)
    fv = FB[fk]['fixed_vs_L1']
    ax.plot([fv, fv], [y0 - 0.32, y0 + 0.30], color='#191919', lw=0.9, ls=(0, (1, 1)), zorder=3, label='Fixed 75% credit' if i == 0 else None)
    tl = lab if st == 'match' else f"{lab} (root factor {get(st, True, 'L1').chg0:+.0f}%)"
    ax.text(-11.5, y0 + 0.47, tl, fontsize=7.8, va='center', ha='left', bbox=dict(fc='white', ec='none', pad=0.5), zorder=6)
ax.axvline(0, color='#808080', lw=0.6)
ax.set_yticks([]); ax.spines['left'].set_visible(False)
ax.set_xlim(-12, 47); ax.set_xticks([-10, 0, 10, 20, 30, 40]); ax.set_ylim(-0.4, len(rows) - 0.36)
ax.set_xlabel('Change from root-corrected ledger (%)')
ax.legend(loc='upper center', bbox_to_anchor=(0.45, -0.3), ncol=3, handlelength=1.1, handletextpad=0.4, borderaxespad=0.0, labelspacing=0.3, columnspacing=1.0, fontsize=7.8)
letter(ax, 'b', x=-0.04)
# ---------- (c) map: root-corrected credit minus carbon held in 2020 on converted plots
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm
ext = (95, 120, -6.2, 7.3)
pos = G[1, 0].get_position(fig); cw = pos.width; ch = cw * 180 * (ext[3] - ext[2]) / (ext[1] - ext[0]) / 124
ax = fig.add_axes([pos.x0, pos.y0 + (pos.height - ch) / 2, cw, ch])
land(ax, extent=ext, fc='#f2f2f2', ec='#a6a6a6', lw=0.3)
D = pd.read_csv(R + 'plots_deficit_cells.csv'); D = D[D.ha >= 1000]
bd = [-200, 40, 60, 80, 100, 120, 400]
cmd = LinearSegmentedColormap.from_list('d', ['#fff5eb', '#fdbe85', '#fd8d3c', '#e6550d', '#a63603', '#5c1d02'], N=len(bd) - 1); nd = BoundaryNorm(bd, cmd.N)
for _, r in D.iterrows():
    ax.add_patch(Rectangle((r.gx, r.gy), 0.5, 0.5, facecolor=cmd(nd(r.deficit_tCO2_ha)), edgecolor='white', lw=0.2, zorder=2))
ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3]); ax.set_aspect('equal')
ax.set_xticks([95, 105, 115]); ax.set_xticklabels(['95°E', '105°E', '115°E']); ax.set_yticks([-5, 0, 5]); ax.set_yticklabels(['5°S', '0°', '5°N'])
for s_ in ['top', 'right']: ax.spines[s_].set_visible(True)
ax.grid(color='#bdbdbd', lw=0.3, ls=(0, (2, 2)), zorder=0.5)
k = ax.inset_axes([0.385, 0.80, 0.33, 0.04])
for i_ in range(len(bd) - 1): k.add_patch(Rectangle((i_, 0), 1, 1, color=cmd(i_), ec='white', lw=0.3))
k.set_xlim(0, len(bd) - 1); k.set_ylim(0, 1); k.set_yticks([]); k.set_xticks([1, 3, 5]); k.set_xticklabels(['40', '80', '120'], fontsize=7.6)
for s_ in k.spines.values(): s_.set_visible(False)
k.tick_params(length=2, pad=1.5); k.set_title('Credit minus carbon held\nin 2020 (t CO$_2$ ha$^{-1}$)', fontsize=7.6, pad=2.0, loc='left', linespacing=0.95)
ax.annotate('', xy=(97.0, 6.85), xytext=(97.0, 5.3), arrowprops=dict(arrowstyle='-|>', color='#191919', lw=0.8, mutation_scale=7))
ax.text(97.0, 5.15, 'N', ha='center', va='top', fontsize=8)
x0, y0, km = 114.6, -5.5, 300; dx = km / 111.32
ax.plot([x0, x0 + dx], [y0, y0], color='#191919', lw=1.2, solid_capstyle='butt')
for xx in (x0, x0 + dx): ax.plot([xx, xx], [y0 - 0.12, y0 + 0.12], color='#191919', lw=0.6)
ax.text(x0 + dx / 2, y0 + 0.25, f'{km} km', ha='center', va='bottom', fontsize=7.8)
letter(ax, 'c', x=-0.1)
# ---------- (d) a bias shared by all carbon routes
p1 = G[1, 1].get_position(fig); ax = fig.add_axes([p1.x0 + 0.06, p1.y0, p1.width - 0.06, p1.height])
for key, cl, lab in [('direct', COL['palm'], 'Well-attributed stratum'), ('all', '#4d4d4d', 'All strata')]:
    br = FB[key]['bias_rot']; ks = sorted(br, key=float); xb = np.array([float(q) for q in ks]); yb = np.array([br[q] for q in ks])
    if key == 'direct': ax.fill_between(xb, yb[:, 1], yb[:, 2], color=cl, alpha=0.18, lw=0)
    ax.plot(xb, yb[:, 0], color=cl, lw=1.3, label=lab, ls='-' if key == 'direct' else (0, (3, 1.5)))
ax.axhline(0, color='#808080', lw=0.6); ax.axvline(1, color='#bdbdbd', lw=0.6)
for v_, t_, ha_ in [(FB['direct']['bias_lo_zero'], 'lower bound\nreaches zero', 'right'), (FB['direct']['bias_med_zero'], 'median\nreaches zero', 'right')]:
    ax.plot([v_, v_], [-12, 0], color='#191919', lw=0.7, ls=(0, (1, 1.2)))
    ax.text(v_ + (0.015 if ha_ == 'left' else -0.015), -11.5, f'×{v_:.2f}\n' + t_, fontsize=7.4, va='bottom', ha=ha_, linespacing=0.95)
ax.set_xlim(0.8, 1.6); ax.set_ylim(-12, 22); ax.set_xlabel('Common factor on all oil palm carbon')
ax.set_ylabel('Change from root-\ncorrected ledger (%)')
ax.legend(loc='upper right', handlelength=1.6, labelspacing=0.25, borderaxespad=0.1, fontsize=7.6)
letter(ax, 'd', x=-0.22)
fig.savefig(OUT + 'Fig4.png', dpi=400); fig.savefig(OUT + 'Fig4.pdf')
print('L0', L0, 'L1', L1, 'L2', L2.net)
