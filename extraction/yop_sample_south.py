"""Planting-year sample, 0-10S, 100-120E: oil palm pixels of the OP-YoP map (every 4th pixel) and a background sample, with
GLCLU canopy height 2000-2020 and Hansen loss year at the same points -> data/plots/yop_points_south.parquet.
Data: GLAD GLCLU v2 (2000-2020, 5-yearly, tree height classes), Hansen GFC v1.12 lossyear, Descals et al. 2024 oil palm planting year.
"""
import sys, glob, numpy as np, pandas as pd, rasterio
from rasterio.warp import transform as wtransform
import pathlib
ROOT = pathlib.Path(__file__).resolve().parents[1]
D = str(ROOT / 'data' / 'raw'); RES = 0.00025
TILES={'00N_100E':(100.0,0.0),'00N_110E':(110.0,0.0)}
def h_of(v):
    v=v.astype(np.int16); h=np.full(v.shape,np.nan,np.float32)
    t=(v>=25)&(v<=48); h[t]=v[t]-22.0; h[v==48]=27.0
    w=(v>=125)&(v<=148); h[w]=v[w]-122.0; h[v==148]=27.0
    s=(v<=24)|((v>=100)&(v<=124))|(v==244); h[s]=0.0
    return h
rng=np.random.default_rng(1)
pts=[]
yop_files=sorted(glob.glob(D+'/yop/**/*.tif',recursive=True))
print(len(yop_files),'yop tiles')
for f in yop_files:
    with rasterio.open(f) as ds:
        b=ds.bounds
        lo,la=wtransform(ds.crs,'EPSG:4326',[b.left,b.right],[b.bottom,b.top])
        if max(lo)<100 or min(lo)>120 or min(la)>0 or max(la)<-10: continue
        a=ds.read(1)
        sub=a[::4,::4]; r,c=np.nonzero(sub>0)
        # background sample (non oil palm) for comparison pathways
        rb,cb=np.nonzero(sub==0)
        if len(rb)>0:
            k=rng.choice(len(rb),size=min(len(rb),2*len(r)+5000),replace=False); rb,cb=rb[k],cb[k]
        for rr,cc,isop in ((r,c,1),(rb,cb,0)):
            if len(rr)==0: continue
            xs,ys=rasterio.transform.xy(ds.transform,rr*4,cc*4)
            lon,lat=wtransform(ds.crs,'EPSG:4326',list(np.asarray(xs)),list(np.asarray(ys)))
            pts.append(pd.DataFrame({'lon':lon,'lat':lat,'yop':sub[rr,cc] if isop else 0,'op':isop}))
P=pd.concat(pts,ignore_index=True); print('points',len(P), P.op.value_counts().to_dict())
out=[]
for t,(left,top) in TILES.items():
    Q=P[(P.lon>=left)&(P.lon<left+10)&(P.lat<=top)&(P.lat>top-10)].copy()
    Q['row']=((top-Q.lat)/RES).astype(int); Q['col']=((Q.lon-left)/RES).astype(int)
    Q=Q.drop_duplicates(['row','col','op'])
    for y in (2000,2005,2010,2015,2020):
        with rasterio.open(f'{D}/glclu_{y}_{t}.tif') as ds: a=ds.read(1)
        v=a[Q.row.values,Q.col.values]; Q[f'c{y}']=v; Q[f'h{y}']=h_of(v); del a
    with rasterio.open(f'{D}/lossyear_{t}.tif') as ds: a=ds.read(1)
    Q['loss']=a[Q.row.values,Q.col.values]; del a
    Q['tile']=t; out.append(Q); print(t,len(Q))
R=pd.concat(out,ignore_index=True); R.to_parquet(str(ROOT / 'data' / 'plots' / 'yop_points_south.parquet')); print(R.describe().T)
