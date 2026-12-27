#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
download(){ test -s "$2" || curl -fsSL --retry 3 "$1" -o "$2"; }
base=https://ftp.ncbi.nlm.nih.gov
download "$base/geo/series/GSE12nnn/GSE12626/matrix/GSE12626_series_matrix.txt.gz" matrix.gz
download "$base/geo/platforms/GPLnnn/GPL571/annot/GPL571.annot.gz" annot.gz
download "$base/hapmap/genotypes/2009-01_phaseIII/plink_format/relationships_w_pops_121708.txt" hap
download "$base/hapmap/genotypes/2009-01_phaseIII/hapmap_format/consensus/genotypes_chr17_CEU_phase3.2_consensus.b36_fwd.txt.gz" chr17.gz
download "$base/hapmap/genotypes/2010-08_phaseII+III/forward/genotypes_chr17_CEU_r28_nr.b36_fwd.txt.gz" r28.gz
sha256sum -c inputs.sha256
export OPENBLAS_NUM_THREADS=1
python analysis.py
sha256sum -c outputs.sha256
mkdir -p original
cp folds.csv forecasts.csv gse_tests.csv probes.csv robustness.csv original/
download "$base/hapmap/genotypes/2008-10_phaseII/fwd_strand/non-redundant/genotypes_chr17_CEU_r24_nr.b36_fwd.txt.gz" r24.gz
download "$base/hapmap/genotypes/2010-05_phaseIII/hapmap_format/consensus/genotypes_chr17_CEU_phase3.3_consensus.b36_fwd.txt.gz" r3.gz
download "$base/geo/series/GSE17nnn/GSE17123/suppl/GSE17123_Human_CytoSNP-12v2_88CEU_FinalReport.csv.gz" 17123.gz
download "$base/geo/series/GSE17nnn/GSE17197/suppl/GSE17197_HumanOmni1-Quad_v1_88CEU_FinalReport.csv.gz" 17197.gz
sha256sum -c additional.sha256
bash scan.sh
python audit.py
python expanded.py
sha256sum -c expanded.sha256
