#!/usr/bin/env bash
# Rerun the analysis from data/ and redraw every figure (about 15 minutes on a laptop; 16 GB memory for the converted plots).
# Results are written to results/, figures to figures/out/.
set -e
cd "$(dirname "$0")/analysis"
for s in palm_carbon ledger key_numbers cells_carbon coverage fixed_bias intensity loss_class_heights \
         treemap_match treemap_match2 treemap_match3 treemap_lt3m treemap_vs_pot treemap_figdata country_strata_and_plots tables; do
  echo "== analysis/$s.py"; python $s.py > /dev/null
done
cd ../figures
for f in fig1 fig2 fig3 fig4 fig5 figS1 figS2 figS3; do echo "== figures/$f.py"; python $f.py; done
echo "figures written to figures/out/"
