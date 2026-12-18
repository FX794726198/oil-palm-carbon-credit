"""Shared Nature-style settings for the manuscript figures."""
import json, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from matplotlib.collections import PatchCollection
plt.rcParams.update({
    'font.family': 'Liberation Sans', 'font.size': 8.5, 'axes.labelsize': 9, 'axes.titlesize': 9,
    'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5, 'legend.fontsize': 8, 'axes.linewidth': 0.6,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
    'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False, 'savefig.dpi': 400,
    'pdf.fonttype': 42, 'svg.fonttype': 'none'})
MM = 1 / 25.4
COL = dict(palm='#f47230', blue='#257de0', green='#00b894', purple='#6a4ce2', forest='#008a17',
           A2='#257de0', B='#00b894', A='#9a9a9a', ens='#191919', credit='#191919', grey='#9a9a9a', light='#d9d9d9')
WINC = dict(default='#bdbdbd', w5='#f47230', w20='#257de0', rot='#00b894', real='#6a4ce2')
WINL = dict(default='DeDuCE (full stock at clearing)', w5='5-year window', w20='20-year window', rot='Rotation mean', real='Realised by 2023')
import os
from paths import FIG as OUT, LAND
os.makedirs(OUT, exist_ok=True)

def letter(ax, s, x=-0.02, y=1.0):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=11.5, fontweight='bold', va='bottom', ha='right')

def land(ax, path=LAND, fc='#ececec', ec='#a6a6a6', lw=0.3, extent=None):
    g = json.load(open(path)); patches = []
    for f in g['features']:
        geom = f['geometry']; polys = geom['coordinates'] if geom['type'] == 'MultiPolygon' else [geom['coordinates']]
        for p in polys:
            ring = np.asarray(p[0])
            if extent is not None:
                x0, x1, y0, y1 = extent
                if ring[:, 0].max() < x0 - 5 or ring[:, 0].min() > x1 + 5 or ring[:, 1].max() < y0 - 5 or ring[:, 1].min() > y1 + 5: continue
            patches.append(Polygon(ring, closed=True))
    ax.add_collection(PatchCollection(patches, facecolor=fc, edgecolor=ec, linewidth=lw, zorder=0))
