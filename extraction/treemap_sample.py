"""Matched conversion plots: TreeMap global oil palm expansion 2001-2024 (10 m, ABFFYY codes: A 1 industrial / 2 smallholder, B 1 old-growth forest in 2000, FF first year as oil palm, YY planting year) sampled every 12th pixel (~120 m)
in 99-121E, 10S-10N; joined with Hansen GFC v1.12 loss year and GLCLU canopy height 2000-2020 (30 m) at the same points."""
import sys, zipfile, numpy as np, pandas as pd, rasterio, shapefile
from rasterio.windows import from_bounds
from multiprocessing import Pool
import pathlib
ROOT = pathlib.Path(__file__).resolve().parents[1]
D = str(ROOT / 'data' / 'raw'); Z = D + '/treemap/Global_OPExpansion_2001-2024.zip'; T = D + '/treemap/t/'
r = shapefile.Reader(D + '/treemap/grid/Grid_OPExpansion_2001-2024.shp')
IDS = [int(sr.record['ID']) for sr in r.iterShapeRecords() if sr.shape.bbox[0] >= 99 and sr.shape.bbox[2] <= 121 and sr.shape.bbox[1] >= -10 and sr.shape.bbox[3] <= 10]
HT = {'00N_100E': (100, 0, 110, -10), '00N_110E': (110, 0, 120, -10), '10N_100E': (100, 10, 110, 0), '10N_110E': (110, 10, 120, 0)}
LAY = ['lossyear'] + [f'glclu_{y}' for y in (2000, 2005, 2010, 2015, 2020)]
def h_of(v):
    v = v.astype(np.int16); h = np.full(v.shape, np.nan, np.float32)
    t = (v >= 25) & (v <= 48); h[t] = v[t] - 22.0; h[v == 48] = 27.0
    w = (v >= 125) & (v <= 148); h[w] = v[w] - 122.0; h[v == 148] = 27.0
    s = (v <= 24) | ((v >= 100) & (v <= 124)) | (v == 244); h[s] = 0.0
    return h
def one(i):
    fn = f'Global_OPExpansion_2001-2024_ID-{i}.tif'
    with zipfile.ZipFile(Z) as z: z.extract(fn, T)
    with rasterio.open(T + fn) as ds:
        a = ds.read(1)[6::12, 6::12]; tr = ds.transform
    import os; os.remove(T + fn)
    rr, cc = np.nonzero(a > 0)
    if len(rr) == 0: return None
    v = a[rr, cc]
    lon = tr.c + (cc * 12 + 6.5) * tr.a; lat = tr.f + (rr * 12 + 6.5) * tr.e
    P = pd.DataFrame({'tid': i, 'lon': lon, 'lat': lat, 'A': v // 100000, 'B': (v // 10000) % 10, 'FF': (v // 100) % 100, 'YY': v % 100})
    for L in LAY: P[L] = np.nan
    for t, (x0, y0, x1, y1) in HT.items():
        m = ((P.lon >= x0) & (P.lon < x1) & (P.lat <= y0) & (P.lat > y1)).values
        if not m.any(): continue
        q = P[m]; bx = (q.lon.min() - 0.001, q.lat.min() - 0.001, q.lon.max() + 0.001, q.lat.max() + 0.001)
        for L in LAY:
            with rasterio.open(f'{D}/{L}_{t}.tif') as ds:
                w = from_bounds(*bx, transform=ds.transform).round_offsets().round_lengths()
                arr = ds.read(1, window=w, boundless=True, fill_value=0); wt = ds.window_transform(w)
            col = np.floor((q.lon.values - wt.c) / wt.a).astype(int); row = np.floor((q.lat.values - wt.f) / wt.e).astype(int)
            col = col.clip(0, arr.shape[1] - 1); row = row.clip(0, arr.shape[0] - 1)
            val = arr[row, col]
            P.loc[m, L] = val if L == 'lossyear' else h_of(val)
    P = P.dropna(subset=['lossyear'])
    return P
if __name__ == '__main__':
    import os; os.makedirs(T, exist_ok=True)
    out = []
    with Pool(4) as pool:
        for k, P in enumerate(pool.imap_unordered(one, IDS)):
            if P is not None: out.append(P)
            if k % 20 == 0: print(k, len(IDS), sum(len(x) for x in out), flush=True)
    R = pd.concat(out, ignore_index=True)
    for c in ['A', 'B', 'FF', 'YY', 'lossyear']: R[c] = R[c].astype(np.int16)
    for c in [c for c in R.columns if c.startswith('glclu')]: R[c] = R[c].astype(np.float32)
    h = len(R) // 2; P = str(ROOT / 'data' / 'plots') + '/'
    R.iloc[:h].to_parquet(P + 'treemap_points_1.parquet', compression='zstd', compression_level=19)
    R.iloc[h:].to_parquet(P + 'treemap_points_2.parquet', compression='zstd', compression_level=19)
    print('points', len(R)); print(R.describe().T)
