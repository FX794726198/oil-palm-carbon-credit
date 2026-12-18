"""Fig. 5: credit booked at clearing against carbon held by the landscapes. (a) share of the DeDuCE credit held at the end of 2023 by country;
(b) cumulative credit booked against carbon held, 2001-2050; (c) share held at the end of 2023 by clearing year;
(d) emission intensity of palm oil in 2019 under the ledgers."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'analysis'))
import json, numpy as np, pandas as pd
import palm_carbon as F
from style import *
from paths import RES, COUNTRIES
import matplotlib.gridspec as gs
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm
from matplotlib.patches import Polygon as Poly
from matplotlib.collections import PatchCollection
R = RES; C2 = 44 / 12 / 1e6
X = pd.read_parquet(R + 'ledger_rows.parquet'); ST = np.load(R + 'stocks_rows.npz')
m = (X.crop == 'palm').values; xp = X[m].reset_index(drop=True); real = ST['real'][m]
xp['held'] = np.median(real, 1) * xp.area * C2; xp['booked'] = xp.area * xp.S * C2
cs = xp.groupby('iso')[['held', 'booked', 'area']].sum(); cs['share'] = cs.held / cs.booked; cs = cs[cs.area >= 10000]
FW, FH = 180, 118
fig = plt.figure(figsize=(FW * MM, FH * MM))
ext = (-95, 158, -21, 23)
mw = 0.9; mh = mw * FW * (ext[3] - ext[2]) / (ext[1] - ext[0]) / FH
ax = fig.add_axes([0.085, 0.97 - mh, mw, mh])
land(ax, extent=ext, fc='#f2f2f2', ec='#b3b3b3', lw=0.25)
g = json.load(open(COUNTRIES))
bounds = [0, 0.4, 0.5, 0.6, 0.7, 1.0]
cmap = LinearSegmentedColormap.from_list('sh', ['#7a2a07', '#d9541a', '#f9a66c', '#fde0c5', '#fff5eb'], N=5); norm = BoundaryNorm(bounds, cmap.N)
pp, vv = [], []
for f in g['features']:
    iso = f['properties']['ISO_A3'] if f['properties']['ISO_A3'] not in ('-99', None) else f['properties']['ADM0_A3']
    if iso not in cs.index: continue
    geom = f['geometry']; polys = geom['coordinates'] if geom['type'] == 'MultiPolygon' else [geom['coordinates']]
    for p in polys: pp.append(Poly(np.asarray(p[0]), closed=True)); vv.append(cs.loc[iso, 'share'])
pc = PatchCollection(pp, cmap=cmap, norm=norm, edgecolor='#808080', linewidth=0.3, zorder=1); pc.set_array(np.array(vv)); ax.add_collection(pc)
ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3]); ax.set_aspect('equal')
xt = range(-90, 161, 30); yt = [-20, -10, 0, 10, 20]
ax.set_xticks(xt); ax.set_yticks(yt)
ax.set_xticklabels([f'{abs(v)}°{"W" if v < 0 else ("E" if v > 0 else "")}' for v in xt])
ax.set_yticklabels([f'{abs(v)}°{"S" if v < 0 else ("N" if v > 0 else "")}' for v in yt])
for s in ['top', 'right']: ax.spines[s].set_visible(True)
ax.grid(color='#bdbdbd', lw=0.3, ls=(0, (2, 2)), zorder=0.5)
cax = ax.inset_axes([0.585, 0.12, 0.16, 0.05])
for i in range(5): cax.add_patch(Rectangle((i, 0), 1, 1, color=cmap(i), ec='#808080', lw=0.3))
cax.set_xlim(0, 5); cax.set_ylim(0, 1); cax.set_yticks([]); cax.set_xticks([1, 2, 3, 4]); cax.set_xticklabels(['40', '50', '60', '70'], fontsize=7.8)
for s in cax.spines.values(): s.set_visible(False)
cax.tick_params(length=0, pad=1.5)
cax.set_title('Oil palm credit held,\nend of 2023 (%)', fontsize=7.8, pad=2.5, loc='left')
for iso, (lx, ly) in {'IDN': (117, -9.5), 'MYS': (104, 6.2), 'COL': (-73, 7.5), 'NGA': (8.3, 9.3), 'CIV': (-5.5, 10.5), 'PNG': (147, -11.5)}.items():
    if iso in cs.index: ax.text(lx, ly, f'{100 * cs.loc[iso, "share"]:.0f}%', fontsize=7.8, ha='center', va='center', color='white' if cs.loc[iso, 'share'] < 0.45 else '#191919')
letter(ax, 'a', x=-0.045)
# ---------- cumulative booked vs held (oil palm)
D = F.D; ages = F.ages; yrs = np.arange(2001, 2051)
x = D[D.grp2 == 'palm']
booked = np.array([(x[x.year <= t].area * x[x.year <= t].S).sum() * C2 for t in yrs])
booked41 = np.array([(x[x.year <= t].area * 41.0).sum() * C2 for t in yrs])
rep = np.zeros((len(yrs), F.N)); cohort = {}
for country, xc in x.groupby('country'):
    Cm = F.palm_curve(country, 'ens')
    Cext = np.vstack([Cm, np.repeat(Cm[-1:], 40, axis=0)]); aext = np.r_[ages, ages[-1] + 0.5 * np.arange(1, 41)]
    for y0, ar in xc.groupby('year').area.sum().items():
        age = yrs - y0 + 0.5; mm = age > 0
        agr = np.mod(age[mm], 25.0); idr = np.clip(np.searchsorted(aext, agr), 0, len(aext) - 1)
        rep[mm] += ar * Cext[idr] * C2
Gb = gs.GridSpec(1, 3, figure=fig, width_ratios=[1.15, 1.0, 0.95], wspace=0.45, left=0.1, right=0.985, top=0.97 - mh - 0.11, bottom=0.12)
ax = fig.add_subplot(Gb[0])
ax.axvspan(2021, 2050, color='#f2f2f2', lw=0, zorder=0)
ax.plot(yrs, booked, color='#191919', lw=1.5, label='Booked (DeDuCE)')
ax.plot(yrs, booked41, color='#191919', lw=1.0, ls=(0, (3, 1.5)), label='Booked (root-corrected)')
ax.plot(yrs, booked41 * 0.75, color='#4d4d4d', lw=1.0, ls=(0, (1, 1.2)), label='Booked (fixed 75%)')
ax.fill_between(yrs, np.percentile(rep, 5, 1), np.percentile(rep, 95, 1), color=COL['palm'], alpha=0.2, lw=0)
ax.plot(yrs, np.median(rep, 1), color=COL['palm'], lw=1.5, label='Held (25-year replanting)')
ax.plot([2020.5] * 2, [560, 2400], color='#191919', lw=0.6)
ax.text(2021.5, 2350, 'after the EUDR\ncut-off date', fontsize=7.8, va='top', color='#4d4d4d')
ax.set_xlim(2001, 2050); ax.set_ylim(0, 2400); ax.set_ylabel('Cumulative oil palm credit (Mt CO$_2$)')
ax.legend(loc='lower right', handlelength=1.6, fontsize=7.6, borderaxespad=0.2, labelspacing=0.25)
letter(ax, 'b', x=-0.27)
# ---------- cohort share held at end of 2023
ax = fig.add_subplot(Gb[1])
co = xp.groupby('year')[['held', 'booked']].sum(); co['share'] = co.held / co.booked
cl = [cmap(norm(v)) for v in co.share]
ax.bar(co.index, 100 * co.share, color=cl, width=0.8, lw=0.3, edgecolor='#808080')
ax.axhline(100, color='#191919', lw=0.9); ax.axhline(100 * 41.0 / 52.28, color='#191919', lw=0.8, ls=(0, (3, 1.5)))
ax.axhline(100 * 30.75 / 52.28, color='#4d4d4d', lw=0.8, ls=(0, (1, 1.2)))
ax.text(2001, 101.5, 'DeDuCE credit', fontsize=7.8, va='bottom'); ax.text(2001, 100 * 41 / 52.28 + 1.5, 'root-corrected', fontsize=7.8, va='bottom')
ax.text(2019.9, 100 * 30.75 / 52.28 + 1.5, 'fixed 75%', fontsize=7.8, va='bottom', ha='right', color='#4d4d4d')
ax.axvline(2020.5, color='#191919', lw=0.6)
ax.set_xlim(2000.3, 2023.7); ax.set_ylim(0, 112); ax.set_xticks([2001, 2008, 2015, 2022]); ax.set_xlabel('Clearing year')
ax.set_ylabel('Credit held at end of 2023 (%)')
letter(ax, 'c', x=-0.24)
# ---------- intensity
ax = fig.add_subplot(Gb[2])
I = pd.read_csv(R + 'intensity_v2.csv'); I = I[I.year == 2019]; FBJ = json.load(open(R + 'fixed_bias.json'))
rows = [('palm', 'IDN', 'Indonesia'), ('palm', 'MYS', 'Malaysia')]
for i, (crop, iso, lab) in enumerate(rows):
    r = I[(I.crop == crop) & (I.iso == iso)].iloc[0]; y = len(rows) - 1 - i
    ax.plot([r.I2_rot_lo, r.I2_rot_hi], [y - 0.27, y - 0.27], color=COL['palm'] if crop == 'palm' else COL['blue'], lw=3, alpha=0.3, solid_capstyle='butt')
    ax.scatter(r.I0, y + 0.27, marker='o', s=18, facecolor='white', edgecolor='#191919', lw=0.8, zorder=4, label='DeDuCE' if i == 0 else None)
    if crop == 'palm': ax.scatter(r.I1, y + 0.09, marker='s', s=14, color='#9a9a9a', lw=0, zorder=4, label='Root-corrected' if i == 0 else None)
    if crop == 'palm': ax.scatter(FBJ['I_fixed_' + iso], y - 0.09, marker='D', s=12, facecolor='white', edgecolor='#4d4d4d', lw=0.7, zorder=4, label='Fixed 75%' if i == 0 else None)
    ax.scatter(r.I2_rot, y - 0.27, marker='o', s=22, color=COL['palm'] if crop == 'palm' else COL['blue'], edgecolor='white', lw=0.5, zorder=5, label='Observed carbon' if i == 0 else None)
    ax.text(max(r.I2_rot_hi, r.I0) + 0.25, y - 0.27, f'+{r.d0_rot:.0f}%', fontsize=7.8, va='center')
ax.set_yticks(range(len(rows))[::-1]); ax.set_yticklabels([r[2] for r in rows])
ax.set_xlim(0, 5.6); ax.set_ylim(-0.6, 2.15); ax.set_xlabel('Palm oil emission intensity,\n2019 (t CO$_2$ t$^{-1}$)')
ax.legend(loc='upper left', handlelength=0.8, fontsize=7.6, borderaxespad=0.1, labelspacing=0.25, handletextpad=0.3)
letter(ax, 'd', x=-0.42)
fig.savefig(OUT + 'Fig5.png', dpi=400); fig.savefig(OUT + 'Fig5.pdf')
yy = list(yrs).index(2023); y30 = list(yrs).index(2030); y50 = len(yrs) - 1
print('booked2023', booked[yy], 'held2023', np.percentile(rep[yy], [5, 50, 95]), 'share', np.median(rep[yy]) / booked[yy], 'vs41', np.median(rep[yy]) / booked41[yy])
print('2040-2050 mean share', np.median(rep[-11:].mean(0)) / booked[-1], 'vs41', np.median(rep[-11:].mean(0)) / booked41[-1])
print(cs.sort_values('area', ascending=False).round(3).head(15))
print(co.share.round(3).to_dict())
pre = xp[xp.year <= 2020]; post = xp[xp.year >= 2016]
print('cohorts 2016-2020 share', (xp[(xp.year >= 2016) & (xp.year <= 2020)].held.sum() / xp[(xp.year >= 2016) & (xp.year <= 2020)].booked.sum()))
