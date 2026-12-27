#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
if [ ! -s Gough.zip ];then
 curl -fLsS --retry 3 https://raw.githubusercontent.com/rqtl/qtl2data/main/Gough/gough.zip -o Gough.zip
fi
echo 'b3c8bfe58a9b9e4609a170f77692d37b00297dc314c5f209b0dc9cc92774dfcf  Gough.zip'|sha256sum -c -
python benchmark.py
python external.py
if [ ! -s ../real/r3/Single.npz ];then
 (cd ../real && bash reproduce3.sh)
fi
python human.py
python audit.py
python summary.py
python figures.py
