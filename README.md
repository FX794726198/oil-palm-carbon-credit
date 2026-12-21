# Oil palm carbon credits in deforestation accounts

Code and minimal data for the manuscript *Deforestation accounts credit oil palm with carbon it has yet to store*.

Commodity deforestation ledgers such as DeDuCE subtract a fixed stock of plantation carbon in the year a forest is cleared.
This repository measures the carbon that oil palm landscapes actually hold after clearing, from satellite canopy height, GEDI
biomass and plots of old-growth forest converted to oil palm, and recomputes the oil palm ledger with it.

Running `./run_all.sh` rebuilds every result, Supplementary Tables S1 to S5 and Figures 1 to 5 and S1 to S3 from the files in `data/`.
On the published inputs the results and tables are identical to those in the manuscript.

## Quick start

```bash
pip install -r requirements.txt      # Python 3.11 or later
./run_all.sh                         # about 15 minutes; the converted-plot steps need about 12 GB of memory
```

Results are written to `results/` and figures to `figures/out/`. Rendered figures are not stored in the repository.
To draw the figures without rerunning the analysis, run `python analysis/ledger.py` once (it writes `results/stocks_rows.npz`,
which is too large to store) and then any script in `figures/`.

## Layout

```
data/        inputs (described below)
analysis/    analysis scripts; paths.py holds every path
figures/     one script per figure; style.py holds the shared style
extraction/  Earth Engine and raster code that produced the inputs in data/
results/     analysis outputs read by the figure scripts
```

## Analysis steps

| Script | What it does | Main outputs | Paper |
|---|---|---|---|
| `growth_model.py`, `fit_growth_models.py` | Bayesian hierarchical growth model of canopy height against years since clearing (PyMC) | `data/model/posterior_*.npz` | Fig. 2c, Fig. S1, Table S2 |
| `gedi_biomass_curve.py` | GEDI L4A biomass against years since clearing, cluster bootstrap | `data/model/gedi_palm_boot.npy` | Fig. 3c |
| `palm_carbon.py` | Monte Carlo carbon of oil palm landscapes by route and accounting window | `stock_curves.csv` | Fig. 3c |
| `ledger.py` | L0 (DeDuCE), L1 (root-corrected) and L2 (observed carbon) ledgers by stratum | `ledger_rows.parquet`, `stocks_rows.npz`, `ledgers_v2.csv`, `strata_v2.csv` | Fig. 4, Table S3 |
| `key_numbers.py` | Carbon held in Indonesia and Malaysia by window and route | `numbers_v2.json` | Fig. 3 |
| `cells_carbon.py` | Rotation-mean carbon per 1-degree cell | `palm_cells_carbon.csv` | Fig. 3a, b |
| `coverage.py` | Sampled oil palm against the area DeDuCE attributes, by country and year | `coverage_country_year.csv` | Fig. 1a, Table S1 |
| `fixed_bias.py` | Fixed 75% credit and common bias in observed carbon | `fixed_bias.json` | Fig. 4, 5d |
| `intensity.py` | Emission intensity of palm oil | `intensity_v2.csv` | Fig. 5d, Table S5 |
| `loss_class_heights.py` | Height by kind of cleared land | `palm_h_by_lossclass.csv` | Fig. S2 |
| `treemap_match.py`, `treemap_match2.py`, `treemap_match3.py`, `treemap_lt3m.py`, `treemap_vs_pot.py`, `treemap_figdata.py` | Converted plots: area against the ledger, height and carbon curves, cohorts, industrial and smallholder plots, extrapolation, sensitivity | `treemap_*.json`, `tm_*.csv`, `plots_cell_cohort.csv` (Supplementary Data 1) | Figs. 1c, 3d, e, 4, S3 |
| `country_strata_and_plots.py` | Strata by producer group, 2020 plot carbon per 0.5-degree cell, plot cohorts through 2005 to 2020 | `strata_country.csv`, `plots_deficit_cells.csv`, `plots_cohort_traj.csv` | Figs. 1d, 2e, 4c |
| `tables.py` | Supplementary Tables S1 to S5 | `tableS1.csv` to `tableS5.csv` | Tables S1 to S5 |
| `prodsys.py` | Industrial and smallholder growth curves (needs the industrial and smallholder fits, see below) | `prodsys.json`, `prodsys_curves.csv` | Fig. 2c |
| `yop_validation.py` | Check against the oil palm planting-year map (needs the planting-year sample, see below) | `yop_*.csv`, `yop_validation.json`, `yop_forest_origin_sample.parquet` | Fig. 2a, b, d |

`run_all.sh` runs every step from `palm_carbon.py` to `tables.py`, then the figures. The last two steps and the model fits are not part of it;
their outputs are stored in `results/` and `data/model/`.

## Data

All carbon is total biomass carbon including roots (Mg C per ha) unless stated. Emissions are in Mt CO2.

**`data/cells/`**, 1-degree cell summaries extracted in Google Earth Engine (`extraction/gee_cell_extraction.js`)

- `tiles_sel.csv`: screened cells. `box` names the extraction box (its first three letters set the region, `analysis/regions.py`),
  `x`, `y` the lower-left corner, `palm_l` the mapped oil palm on land with forest loss in 2001 to 2019 (km2). Cells with
  `palm_l` of at least 20 km2 form the oil palm sample. The file also lists cells screened in the same pass for other tree crops;
  their oil palm area enters the weights that combine regional curves into country curves.
- `tiles_heights.csv`: per cell, plantation type (`mask`: `palm_ind` industrial, `palm_sh` smallholder; Descals et al. 2021 map)
  and land class `code`, the sums of Landsat-GEDI canopy height (`p`, m, over `pv` valid 30 m pixels) and of Meta 1 m mean canopy
  height (`m`, over `mv` valid pixels). `code`: 1 to 24 loss year 2001 to 2024 on primary humid tropical forest; 101 to 124 on other
  forest with at least 50% tree cover in 2000; 201 to 224 on sparser tree cover; 0 no loss in 2001 to 2024.
- `tiles_gedi.csv`: GEDI L4A footprints from April 2019 to March 2023 by cell, mask and code: `s1` sum of aboveground biomass
  density (Mg per ha), `s2` sum of its square, `n` footprints.

**`data/model/`**

- `posterior_palm_meta.npz`, `posterior_palm_pot.npz`: posterior canopy-height curves (`curves`, region x age x 8,000 draws;
  `ages` 0.5 to 30 years; `regions`, with `global` for the mean curve) of the growth model fitted to Meta and Landsat-GEDI heights.
- `posterior_summary.csv`: posterior summaries of all six fits, including the industrial and smallholder fits.
- `gedi_palm_boot.npy`: 1,000 bootstrap fits (`c0`, `cmax`, `k`) of the GEDI biomass curve.

**`data/deduce/deduce_v21_oilpalm.parquet`**: oil palm rows of DeDuCE v2.1 (Singh and Persson, Zenodo 18953516): country, year,
attributed area (`area`, ha), net land-use-change emission (`em`, Mt CO2), peat drainage (`peat`), attribution quality index (`q`).

**`data/plots/treemap_points_1.parquet`, `treemap_points_2.parquet`**: the converted-plot sample, split in two files
(`analysis/plots.py` joins them). Every 12th 10 m pixel of the TreeMap oil palm expansion map 2001 to 2024 (Zenodo 20747717)
in 99 to 121 E, 10 S to 10 N, with `A` (1 industrial, 2 smallholder), `B` (1 old-growth forest in 2000), `FF` (first year as
oil palm), `YY` (planting year), Hansen GFC v1.12 `lossyear`, and GLCLU canopy height in 2000, 2005, 2010, 2015 and 2020
(`glclu_*`, m; tree classes 3 to 25 m at their class value, above 25 m at 27 m, short vegetation and cropland 0, water, built-up
and no data missing). Produced by `extraction/treemap_sample.py`.

**`data/external/`**: Natural Earth 1:50m land and countries; FAOSTAT palm oil production (via Our World in Data).

## Not included

- Raw rasters (Hansen GFC, GLCLU, TreeMap, OP-YoP; about 10 GB): `extraction/download_rasters.sh`.
- The planting-year sample (about 12 million points) used by `analysis/yop_validation.py`: `extraction/yop_sample_south.py` and
  `extraction/yop_sample_north.py` write it to `data/plots/` from the raw rasters. Its outputs are in `results/`.
- Posterior curves of the industrial and smallholder fits, used by `analysis/prodsys.py`:
  `python analysis/fit_growth_models.py palmind_meta palmind_pot palmsh_meta palmsh_pot` (about one hour per fit).
  Refitted draws depend on the PyMC version. Their outputs are in `results/`.

## Licence

Code: MIT (`LICENSE`). Data derived in this work (`data/cells`, `data/model`, `results`): CC BY 4.0.
The converted-plot sample in `data/plots` is a subsample of the TreeMap oil palm expansion map and keeps its CC BY-NC 4.0 licence.
Third-party inputs keep the terms of their sources: DeDuCE, TreeMap, Global Forest Change, GLCLU, the global oil palm map, the
Meta and Landsat-GEDI canopy height maps, GEDI, Natural Earth and FAOSTAT.
