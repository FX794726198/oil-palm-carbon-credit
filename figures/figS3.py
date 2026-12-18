"""Supplementary Fig. S3: converted plots. (a) carbon by years since clearing on Indonesian plots from the 2020 map and the 2005-2015 maps
against the growth model and the credits; (b) C(5) and rotation-mean carbon of the plots under alternative choices."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'analysis'))
import json, numpy as np, pandas as pd
from style import *
from paths import RES
from matplotlib.lines import Line2D
from scipy.optimize import curve_fit
R = RES; Gd = RES
fig, axs = plt.subplots(1, 2, figsize=(180 * MM, 72 * MM), gridspec_kw=dict(width_ratios=[1, 1.25], wspace=0.62, left=0.075, right=0.985, top=0.93, bottom=0.17))
ax = axs[0]
T = pd.read_csv(R + 'tm_carbon_by_age.csv'); T = T[T.a.between(1, 19) & (T.n >= 30)]
S = pd.read_csv(Gd + 'stock_curves.csv'); s = S[(S.crop == 'palm') & (S.route == 'ens')]
ax.plot(s.age, s.med, color='#191919', lw=1.0)
EC = {2005: '#d9d9d9', 2010: '#bdbdbd', 2015: '#969696'}
for y, c in EC.items():
    t = T[T.epoch == y]; ax.scatter(t.a, t.c, s=8, color=c, lw=0, zorder=3)
t = T[T.epoch == 2020]; ax.scatter(t.a, t.c, s=11, facecolor='white', edgecolor='#a63603', lw=0.8, zorder=4)
cr = lambda a, hm, k, q: hm * (1 - np.exp(-k * a)) ** q
p, _ = curve_fit(cr, t.a.values, t.c.values, p0=[30, 0.1, 1], sigma=1 / np.sqrt(t.n.values), maxfev=20000)
aa = np.linspace(0.5, 25, 100); ax.plot(aa, cr(aa, *p), color='#a63603', lw=1.2)
for v, ls in [(52.28, '-'), (41.0, (0, (3, 1.5))), (30.75, (0, (1, 1.3)))]: ax.axhline(v, color='#191919' if v > 31 else '#4d4d4d', lw=0.8, ls=ls)
ax.text(24.8, 53.0, 'DeDuCE', fontsize=7.8, ha='right', va='bottom'); ax.text(24.8, 41.7, 'root-corrected', fontsize=7.8, ha='right', va='bottom')
ax.text(24.8, 31.4, 'fixed 75%', fontsize=7.8, ha='right', va='bottom', color='#4d4d4d')
ax.set_xlim(0, 25); ax.set_ylim(0, 72); ax.set_xlabel('Years since clearing'); ax.set_ylabel('Biomass carbon (Mg C ha$^{-1}$)')
h = [Line2D([], [], color='#191919', lw=1.0, label='Growth model'), Line2D([], [], color='#a63603', lw=1.2, label='Fitted, plots 2020'),
     Line2D([], [], marker='o', ls='', mfc='white', mec='#a63603', mew=0.8, ms=3.5, label='Plots, 2020'),
     Line2D([], [], marker='o', ls='', color='#969696', ms=3, label='Plots, 2005–2015')]
ax.legend(handles=h, loc='upper left', handlelength=1.2, labelspacing=0.2, borderaxespad=0.1, fontsize=7.5)
letter(ax, 'a', x=-0.2)
# (b) sensitivity
ax = axs[1]
J2 = json.load(open(R + 'treemap_match2.json')); J3 = json.load(open(R + 'treemap_match3.json')); JL = json.load(open(R + 'treemap_lt3m.json'))
J1 = json.load(open(R + 'treemap_match.json')); CU = J1['curves'] if isinstance(J1['curves'], dict) else json.loads(J1['curves'])
NUM = json.load(open(R + 'numbers_v2.json'))
rows = [('Indonesian plots, 2020 map', J3['stocks']['all']['w5'], J3['stocks']['all']['rot']),
        ('Planted by 2020 only', J3['stocks']['planted']['w5'], J3['stocks']['planted']['rot']),
        ('Short vegetation at 1.5 m', [JL['h1.5']['w5']], [JL['h1.5']['rot']]),
        ('Rescaled to model heights', J2['stocks_ci']['cross2020_potequiv']['w5'], J2['stocks_ci']['cross2020_potequiv']['rot']),
        ('Pooled 2005–2020 maps', J2['stocks_ci']['pooled_epochs']['w5'], J2['stocks_ci']['pooled_epochs']['rot']),
        ('Sumatra plots', [CU['IDN_Sumatra']['w5']], [CU['IDN_Sumatra']['rot']]),
        ('Kalimantan plots', [CU['IDN_Kalimantan']['w5']], [CU['IDN_Kalimantan']['rot']]),
        ('Malaysian plots', [CU['MYS']['w5']], [CU['MYS']['rot']]),
        ('Growth model, Indonesia', NUM['palm_Indonesia']['w5'], NUM['palm_Indonesia']['rot'])]
for i, (lab, w5, rot) in enumerate(rows):
    y = len(rows) - 1 - i
    for v, cl, dy, lb in [(w5, '#f47230', 0.14, 'C(5)'), (rot, '#00b894', -0.14, 'Rotation mean')]:
        if len(v) == 3: ax.plot([v[1], v[2]], [y + dy, y + dy], color=cl, lw=1.2, solid_capstyle='butt')
        ax.scatter(v[0], y + dy, s=16, color=cl, edgecolor='white', lw=0.4, zorder=4, marker='s' if i == len(rows) - 1 else 'o', label=lb if i == 0 else None)
ax.axvline(30.75, color='#4d4d4d', lw=0.8, ls=(0, (1, 1.3))); ax.axvline(41.0, color='#191919', lw=0.8, ls=(0, (3, 1.5)))
ax.text(30.4, len(rows) - 0.45, 'fixed 75%', fontsize=7.6, ha='right', va='center', color='#4d4d4d')
ax.text(41.4, len(rows) - 0.45, 'root-corrected', fontsize=7.6, ha='left', va='center')
ax.axhline(0.5, color='#d9d9d9', lw=0.6)
ax.set_yticks(range(len(rows))[::-1]); ax.set_yticklabels([r[0] for r in rows], fontsize=7.8)
ax.set_xlim(0, 52); ax.set_ylim(-0.6, len(rows) - 0.1); ax.set_xlabel('Biomass carbon (Mg C ha$^{-1}$)')
ax.legend(loc='center right', handlelength=0.8, labelspacing=0.25, borderaxespad=0.1, fontsize=7.6)
letter(ax, 'b', x=-0.55)
fig.savefig(OUT + 'FigS3.png', dpi=400); fig.savefig(OUT + 'FigS3.pdf')
print('ok')
