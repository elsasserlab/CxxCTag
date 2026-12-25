#!/bin/bash
# Regenerates every figure panel and assembles the figures. Each script is
# independent except figS3C (needs the score bigWigs written by fig3GH).
set -euo pipefail
cd "$(dirname "$0")"
for s in fig1/*.R fig2/*.R fig3/*.R figS1/*.R figS2/*.R figS3/*.R; do
  echo "=== $s"
  Rscript "$s"
done
echo "all panels written to fig*/output/"
python3 assemble_figures.py
python3 make_source_data.py
