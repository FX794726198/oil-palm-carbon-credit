"""Converted-plot point sample: TreeMap oil palm expansion map sampled every 12th 10 m pixel in 99-121E, 10S-10N, joined with
Hansen GFC v1.12 loss year and GLCLU canopy height 2000-2020 (extraction/treemap_sample.py). Stored in two parts."""
import pandas as pd
from paths import PLOTS

def treemap_points():
    return pd.concat([pd.read_parquet(PLOTS + 'treemap_points_1.parquet'), pd.read_parquet(PLOTS + 'treemap_points_2.parquet')], ignore_index=True)
