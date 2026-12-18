"""Planting-year sample, 0-10N, 100-120E (Peninsular Malaysia, northern Sumatra, Sarawak, Sabah, Brunei) -> data/plots/yop_points_north.parquet."""
import glob, numpy as np, pandas as pd, rasterio
import pathlib
ROOT = pathlib.Path(__file__).resolve().parents[1]
D = str(ROOT / 'data' / 'raw'); RES = 0.00025
TILES = {'10N_100E': (100.0, 10.0), '10N_110E': (110.0, 10.0)}
def h_of(v):
    v = v.astype(np.int16); h = np.full(v.shape, np.nan, np.float32)
    t = (v >= 25) & (v <= 48); h[t] = v[t] - 22.0; h[v == 48] = 27.0
    w = (v >= 125) & (v <= 148); h[w] = v[w] - 122.0; h[v == 148] = 27.0
    s = (v <= 24) | ((v >= 100) & (v <= 124)) | (v == 244); h[s] = 0.0
    return h
pts = []
for f in sorted(glob.glob(D + '/yop/*.tif')):
    with rasterio.open(f) as ds:
        b = ds.bounds
        if b.right < 100 or b.left > 120 or b.top < 0 or b.bottom > 10: continue
        a = ds.read(1); sub = a[::4, ::4]; r, c = np.nonzero(sub > 0)
        if len(r) == 0: continue
        xs, ys = rasterio.transform.xy(ds.transform, r * 4, c * 4)
        pts.append(pd.DataFrame({'lon': np.asarray(xs), 'lat': np.asarray(ys), 'yop': sub[r, c], 'op': 1}))
P = pd.concat(pts, ignore_index=True); P = P[(P.lat > 0) & (P.lat <= 10)]; print('points', len(P), flush=True)
out = []
for t, (left, top) in TILES.items():
    Q = P[(P.lon >= left) & (P.lon < left + 10)].copy()
    Q['row'] = ((top - Q.lat) / RES).astype(int); Q['col'] = ((Q.lon - left) / RES).astype(int)
    Q = Q.drop_duplicates(['row', 'col'])
    for y in (2000, 2005, 2010, 2015, 2020):
        with rasterio.open(f'{D}/glclu_{y}_{t}.tif') as ds: a = ds.read(1)
        v = a[Q.row.values, Q.col.values]; Q[f'c{y}'] = v; Q[f'h{y}'] = h_of(v); del a
    with rasterio.open(f'{D}/lossyear_{t}.tif') as ds: a = ds.read(1)
    Q['loss'] = a[Q.row.values, Q.col.values]; del a
    Q['tile'] = t; out.append(Q); print(t, len(Q), flush=True)
R = pd.concat(out, ignore_index=True); R.to_parquet(str(ROOT / 'data' / 'plots' / 'yop_points_north.parquet')); print(R.describe().T)
