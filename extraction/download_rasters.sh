#!/usr/bin/env bash
# Raw rasters for the converted-plot and planting-year samples (about 10 GB), downloaded to data/raw/ (not stored in the repository).
#   Hansen GFC v1.12 loss year and GLCLU 2000-2020 (v2) canopy height for the four 10x10 degree tiles 0-10N/S, 100-120E;
#   TreeMap global oil palm expansion 2001-2024 (Zenodo 20747717); oil palm planting year OP-YoP (Zenodo 13379129).
set -e
cd "$(dirname "$0")/.." && mkdir -p data/raw/treemap data/raw/yop && cd data/raw
B=https://storage.googleapis.com/earthenginepartners-hansen
for t in 00N_100E 00N_110E 10N_100E 10N_110E; do
  for y in 2000 2005 2010 2015 2020; do curl -s -o glclu_${y}_${t}.tif $B/GLCLU2000-2020/v2/$y/$t.tif & done
  curl -s -o lossyear_$t.tif $B/GFC-2024-v1.12/Hansen_GFC-2024-v1.12_lossyear_$t.tif &
  wait
done
curl -s -L -o treemap/Global_OPExpansion_2001-2024.zip "https://zenodo.org/api/records/20747717/files/Global_OPExpansion_2001-2024.zip/content"
curl -s -L -o treemap/Grid.zip "https://zenodo.org/api/records/20747717/files/Grid_OPExpansion_2001-2024.zip/content"
(cd treemap && unzip -o -q Grid.zip -d grid)
curl -s -L -o OP_YoP.zip "https://zenodo.org/records/13379129/files/GlobalOilPalm_OP-YoP.zip?download=1"
unzip -o -q -j OP_YoP.zip -d yop
echo done
