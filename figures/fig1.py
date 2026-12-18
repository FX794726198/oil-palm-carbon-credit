"""Fig. 1: the oil palm ledger and the satellite data that check its credit. (a) oil palm sample cells over countries shaded by the
sampled share of the attributed area; (b) attributed area by stratum and year; (c) Indonesian and Malaysian plots of old-growth forest
converted to oil palm; (d) attributed carbon loss per hectare by stratum and producer against the credits and the observed carbon."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'analysis'))
import json, numpy as np, pandas as pd
from style import *
from paths import RES, CELLS, COUNTRIES
from matplotlib.patches import Patch, Rectangle, Polygon as Poly
from matplotlib.collections import PatchCollection
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm
import matplotlib.colors as mc
R = RES; V = RES
t = pd.read_csv(CELLS + 'tiles_sel.csv'); t = t[t.palm_l >= 20]
cov = pd.read_csv(R + 'coverage_country_year.csv'); cov = cov[(cov.year <= 2019) & (cov.crop == 'palm')]
cc = cov.groupby('iso')[['area', 'sample_all']].sum(); cc['cov'] = cc.sample_all / cc.area
cc = cc[cc.area >= 30000]
X = pd.read_parquet(R + 'ledger_rows.parquet'); X = X[X.crop == 'palm']
J = json.load(open(V + 'country_strata_plots.json')); SCN = pd.read_csv(V + 'strata_country.csv')
OP = COL['palm']
def tint(c, a):
    r = np.array(mc.to_rgb(c)); return tuple(1 - a * (1 - r))
def frame(ax, xt, yt):
    ax.set_xticks(xt); ax.set_yticks(yt)
    ax.set_xticklabels([f'{abs(v)}°{"W" if v < 0 else ("E" if v > 0 else "")}' for v in xt])
    ax.set_yticklabels([f'{abs(v)}°{"S" if v < 0 else ("N" if v > 0 else "")}' for v in yt])
    for s in ['top', 'right']: ax.spines[s].set_visible(True)
    ax.grid(color='#bdbdbd', lw=0.3, ls=(0, (2, 2)), zorder=0.5)


# ---------- layout in mm (shared constants so rows align)
FW = 180
XL, XR = 13.0, 178.0                       # outer left/right edges of every row
ext = (-95, 158, -21, 23)
AW = XR - XL; AH = AW * (ext[3] - ext[2]) / (ext[1] - ext[0])
T0 = 4.0                                   # top of panel a
RH = 42.0                                  # height of row 2 (b, c, d)
T1 = T0 + AH + 12.0                        # top of row 2
ext2 = (95, 120, -6.2, 7.3)
CW = RH * (ext2[1] - ext2[0]) / (ext2[3] - ext2[2])
BW = 31.0                                  # width of b
CX = XL + BW + 11.0                        # left of c
DX = CX + CW + 15.0                        # left of d
FH = T1 + RH + 14.0
fig = plt.figure(figsize=(FW * MM, FH * MM))
def axmm(x, top, w, h): return fig.add_axes([x / FW, 1 - (top + h) / FH, w / FW, h / FH])
def plab(s, xmm, top): fig.text(xmm / FW, 1 - (top - 0.6) / FH, s, fontsize=11.5, fontweight='bold', va='bottom', ha='left')
# ---------- (a) world map
ax = axmm(XL, T0, AW, AH)
land(ax, extent=ext, fc='#f2f2f2', ec='#b3b3b3', lw=0.25)
g = json.load(open(COUNTRIES))
bounds = [0, 0.25, 0.5, 0.75, 10]
GR = ['#e3e3e3', '#c6c6c6', '#a3a3a3', '#7d7d7d']
cmap = mc.ListedColormap(GR); norm = BoundaryNorm(bounds, cmap.N)
fill, hatch = [], []
for f in g['features']:
    iso = f['properties']['ADM0_A3'] if f['properties']['ISO_A3'] in ('-99', None) else f['properties']['ISO_A3']
    if iso not in cc.index: continue
    geom = f['geometry']; polys = geom['coordinates'] if geom['type'] == 'MultiPolygon' else [geom['coordinates']]
    v = cc.loc[iso, 'cov']
    for p in polys: (fill if v > 0.005 else hatch).append((Poly(np.asarray(p[0]), closed=True), v))
pc = PatchCollection([p for p, _ in fill], cmap=cmap, norm=norm, edgecolor='#8c8c8c', linewidth=0.3, zorder=1)
pc.set_array(np.array([v for _, v in fill])); ax.add_collection(pc)
if hatch: ax.add_collection(PatchCollection([p for p, _ in hatch], facecolor='white', edgecolor='#8c8c8c', hatch='//////', linewidth=0.3, zorder=1))
ax.scatter(t.x + 0.5, t.y + 0.5, s=2.5 + 20 * np.sqrt(t.palm_l / t.palm_l.max()), marker='s', color=OP, lw=0.25, edgecolor='white', zorder=3)
ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3]); ax.set_aspect('equal')
frame(ax, range(-90, 161, 30), [-20, -10, 0, 10, 20])
# one legend block in the empty Indian Ocean (52-93 E)
x0 = (48 - ext[0]) / (ext[1] - ext[0])
ax.scatter([], [], s=14, marker='s', color=OP, lw=0.25, edgecolor='white', label='Sample cells (1°)')
ax.legend(loc='upper left', bbox_to_anchor=(x0 - 0.012, 0.50), handletextpad=0.2, borderaxespad=0, borderpad=0, fontsize=8.5)
cax = ax.inset_axes([x0, 0.14, 0.17, 0.065])
for i in range(4): cax.add_patch(Rectangle((i, 0), 1, 1, facecolor=GR[i], edgecolor='#8c8c8c', lw=0.3))
cax.add_patch(Rectangle((4.4, 0), 1, 1, facecolor='white', edgecolor='#8c8c8c', hatch='//////', lw=0.3))
cax.set_xlim(0, 5.4); cax.set_ylim(0, 1); cax.set_yticks([])
cax.set_xticks([0, 1, 2, 3, 4.9]); cax.set_xticklabels(['0', '25', '50', '75', 'None'], fontsize=8.5)
for s_ in cax.spines.values(): s_.set_visible(False)
cax.tick_params(length=0, pad=1.5); cax.set_title('Area sampled (%)', fontsize=8.5, pad=2.5, loc='left')
plab('a', 2.0, T0)
# ---------- (b) attributed area by stratum and year
SC = dict(direct=1.0, statistical=0.45, recent=0.18)
SL = dict(direct='Well-attributed', statistical='Statistical', recent='Extrapolated')
ax = axmm(XL, T1, BW, RH)
yy = np.arange(2001, 2024); bot = np.zeros(len(yy))
for st in ['direct', 'statistical', 'recent']:
    v = X[X.stratum == st].groupby('year').area.sum().reindex(yy).fillna(0).values / 1e3
    ax.bar(yy, v, bottom=bot, width=0.8, color=tint(OP, SC[st]), lw=0, hatch='//////' if st == 'recent' else None, edgecolor=tint(OP, 0.6) if st == 'recent' else None)
    bot += v
sh = X.groupby('stratum').area.sum(); sh = sh / sh.sum()
ax.set_xlim(2000.2, 2023.8); ax.set_xticks([2001, 2008, 2015, 2022]); ax.set_ylim(0, 1500); ax.set_yticks([0, 500, 1000, 1500])
ax.set_ylabel('Deforestation (kha yr$^{-1}$)', labelpad=2)
ax.legend(handles=[Patch(facecolor=tint(OP, SC[s]), hatch='//////' if s == 'recent' else None, edgecolor=tint(OP, 0.6) if s == 'recent' else 'none', lw=0,
                         label=f'{SL[s]} {100 * sh[s]:.0f}%') for s in ['direct', 'statistical', 'recent']],
          loc='upper left', handlelength=1.0, handletextpad=0.4, borderaxespad=0.1, labelspacing=0.25, fontsize=8)
plab('b', 2.0, T1)
# ---------- (c) converted plots
ax = axmm(CX, T1, CW, RH)
land(ax, extent=ext2, fc='#f2f2f2', ec='#a6a6a6', lw=0.3)
C = pd.read_csv(R + 'tm_matched_cells.csv'); C['kha'] = C.ha / 1e3
b2 = [0, 5, 10, 20, 40, 80]
cm2 = LinearSegmentedColormap.from_list('m', ['#fde0c5', '#f9a66c', '#d9541a', '#a63603', '#5c1d02'], N=len(b2) - 1); n2 = BoundaryNorm(b2, cm2.N)
for _, r in C[C.kha >= 0.5].iterrows():
    ax.add_patch(Rectangle((r.gx, r.gy), 0.5, 0.5, facecolor=cm2(n2(min(r.kha, 79))), edgecolor='none', zorder=2))
ax.set_xlim(ext2[0], ext2[1]); ax.set_ylim(ext2[2], ext2[3]); ax.set_aspect('equal')
frame(ax, [95, 100, 105, 110, 115, 120], [-5, 0, 5])
ax.set_xticklabels(['', '100°E', '', '110°E', '', '120°E'])
# colour key in the South China Sea
k = ax.inset_axes([0.388, 0.865, 0.28, 0.04])
for i in range(len(b2) - 1): k.add_patch(Rectangle((i, 0), 1, 1, color=cm2(i), ec='white', lw=0.3))
k.set_xlim(0, len(b2) - 1); k.set_ylim(0, 1); k.set_yticks([]); k.set_xticks(range(1, len(b2) - 1)); k.set_xticklabels(['5', '10', '20', '40'], fontsize=8.5)
for s_ in k.spines.values(): s_.set_visible(False)
k.tick_params(length=2, pad=1.0)
k.text(0, 1.5, 'Converted plots (kha)', transform=k.transData, ha='left', va='bottom', fontsize=8.5)
# north arrow and scale bar in the open sea at the bottom left
ax.annotate('', xy=(96.0, -3.4), xytext=(96.0, -5.4), arrowprops=dict(arrowstyle='-|>', color='#191919', lw=0.8, mutation_scale=7))
ax.text(96.0, -3.45, 'N', ha='center', va='bottom', fontsize=8.5)
xs, ys, km = 97.4, -5.5, 300; dx = km / 111.32
ax.plot([xs, xs + dx], [ys, ys], color='#191919', lw=1.2, solid_capstyle='butt')
for xx in (xs, xs + dx): ax.plot([xx, xx], [ys - 0.12, ys + 0.12], color='#191919', lw=0.6)
ax.text(xs + dx / 2, ys + 0.25, f'{km} km', ha='center', va='bottom', fontsize=8.5)
ax.text(98.3, 3.0, 'Sumatra', fontsize=8.5, color='#595959', style='italic', ha='center', rotation=-48)
ax.text(113.9, 0.35, 'Borneo', fontsize=8.5, color='#595959', style='italic', ha='center')
plab('c', CX - 9.5, T1)
# ---------- (d) carbon loss per ha by stratum and producer (rows)
ax = axmm(DX, T1, XR - DX, RH)
grp = [('IDN', 'Indonesia'), ('MYS', 'Malaysia'), ('OTH', 'Other')]
yrow = dict(IDN=2, MYS=1, OTH=0)
off = dict(direct=0.2, statistical=0.0, recent=-0.2)
hw = 0.36
for key, lab in grp:
    yi = yrow[key]
    ax.plot([52.28, 52.28], [yi - hw, yi + hw], color='#191919', lw=1.0, zorder=2)
    ax.plot([41.0, 41.0], [yi - hw, yi + hw], color='#191919', lw=0.8, ls=(0, (3, 1.5)), zorder=2)
    m, lo, hi = J[f'rot_{key}']
    ax.add_patch(Rectangle((lo, yi - hw), hi - lo, 2 * hw, color=OP, alpha=0.16, lw=0, zorder=1))
    ax.plot([m, m], [yi - hw, yi + hw], color=OP, lw=0.9, zorder=2)
    for st in ['direct', 'statistical', 'recent']:
        r = SCN[(SCN.grp == key) & (SCN.stratum == st)]
        if r.empty: continue
        r = r.iloc[0]
        ax.scatter(r.loss_MgC_ha, yi + off[st], s=5 + 60 * r.area_share, color=tint(OP, SC[st]), edgecolor=OP, lw=0.6, zorder=4,
                   hatch='//////' if st == 'recent' else None)
ax.axvline(0, color='#808080', lw=0.4, zorder=0)
ax.set_yticks([2, 1, 0]); ax.set_yticklabels([g_[1] for g_ in grp]); ax.tick_params(axis='y', length=0)
ax.set_ylim(-0.55, 3.75); ax.set_xlim(-5, 165); ax.set_xticks([0, 50, 100, 150])
ax.set_xlabel('Carbon loss\n(Mg C ha$^{-1}$)', labelpad=2, linespacing=1.0)
ax.legend(handles=[Line2D([], [], color='#191919', lw=1.0, label='DeDuCE credit'),
                   Line2D([], [], color='#191919', lw=0.8, ls=(0, (3, 1.5)), label='Root-corrected'),
                   Patch(facecolor=tint(OP, 0.16), edgecolor=OP, lw=0.6, label='Observed carbon')],
          loc='upper left', bbox_to_anchor=(0.0, 1.0), handlelength=1.4, handletextpad=0.4, borderaxespad=0.0, labelspacing=0.2, fontsize=8)
plab('d', DX - 15.0, T1)
fig.savefig(OUT + 'Fig1.png', dpi=400); fig.savefig(OUT + 'Fig1.pdf')
print('FH', round(FH, 1), 'CW', round(CW, 1), 'DW', round(XR - DX, 1))
