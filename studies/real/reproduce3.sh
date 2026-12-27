#!/bin/bash
set -eu
fetch(){ test -s "$2" || curl -fLsS --retry 3 "$1" -o "$2"; }
fetch 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/GSE122380/suppl/GSE122380_raw_counts.txt.gz' counts.gz
fetch 'https://zenodo.org/records/5826177/files/YRI.hg38.filtered.tsv?download=1' full
base=https://raw.githubusercontent.com/BennyStrobes/ipsc_eqtl_results/master
fetch "$base/linear_dynamic_eqtls_5_pc.txt.zip" pub.zip
fetch "$base/non_linear_dynamic_eqtls_5_pc.txt.zip" nonlinear.zip
python pairs.py
cd r3
for f in cell_counts.mtx cell_metadata.tsv gene_indices_counts.tsv cell_indices.tsv;do
 curl -fLsS --retry 3 https://ftp.ncbi.nlm.nih.gov/geo/series/GSE175nnn/GSE175634/suppl/GSE175634_$f.gz -o $f.gz
done
curl -fLsS https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeAttrsV47.txt.gz -o map.gz
sha256sum -c hashes
python group.py
g++ -O3 aggregate.cpp -o aggregate
zcat cell_counts.mtx.gz | ./aggregate > agg
python prepare.py
