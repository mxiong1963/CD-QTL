#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
fetch(){ test -s "$2" || curl -fLsS --retry 3 "$1" -o "$2"; }
fetch https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116450/matrix/GSE116450_series_matrix.txt.gz top.gz
fetch https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL571/annot/GPL571.annot.gz annot.gz
fetch https://pmc-oa-opendata.s3.amazonaws.com/PMC2720206.1/PMC2720206.1.xml tp53.xml
sha256sum -c inputs.sha256
export OPENBLAS_NUM_THREADS=1
python panel.py
sha256sum -c results.sha256
