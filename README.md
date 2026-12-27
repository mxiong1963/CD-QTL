# CD-QTL

CD-QTL compares two genetic groups using the cross-covariance between an initial pair of measurements and later residuals after adjustment for early response. The Python interface returns all seven test statistics and nominal permutation probabilities from the same assignments.

## Quick start

Use Python 3.10 or later. The reference environment uses Python 3.12 with NumPy 2.3.5. From the extracted source directory run

```sh
python -m pip install .
python example.py
python -m unittest discover -s tests -v
```

The example generates synthetic observations. With the reference environment, CDQTL returns 12.7304 and P = 0.003 for 999 permutations. This is a demonstration, separate from the empirical results.

```python
from cdqtl import compare
import numpy as np

x = np.random.default_rng(3).normal(size=(80, 3, 2))
g = np.arange(80) % 2
x[:, 2, 0] += g * x[:, 0, 1]
scores = compare(x, g, draws=999, seed=101)
statistic, p = scores["CDQTL"]
```

## Data and assumptions

Each row is an independent experimental unit. Supply a finite numeric array with dimensions (units, three ordered observations, two reporters), binary 0/1 labels and at least six units per group. The interface scales each reporter by its pooled baseline standard deviation. Supply optional stratum labels with the stratum argument to constrain whole-unit permutations. Use unique biological units and complete data. For family assignments use the dedicated CEPH analysis.

The method keys are LinearGxT (linear interaction), RandomIntercept (balanced random-intercept contrast), Profile (multivariate temporal contrasts), Slope (direct regression), Real9 (baseline-instrumented transfer), RawCov (unadjusted cross-covariance) and CDQTL (early-adjusted residual cross-covariance). The first three assess mean trajectories. The remaining statistics target different aspects of dependence. Each dictionary value is a (statistic, nominal P) tuple. Adjust for multiple testing across the appropriate family of comparisons.

In each genotype group form H and L from the early and late cross-covariances with baseline. The pooled reference uses their respective sums and a ridge of 0.04 times the squared largest singular value of pooled H. A zero pooled H is undefined. The two cross-products pair each adjusted late residual with the opposite baseline reporter. The score compares the vector of group means using the pseudoinverse of the estimated variance of the difference. Labels must be exchangeable under the null within strata. Permutation calibration cannot eliminate confounding or correlated measurement error. A positive test alone cannot establish causal regulation.

## Reproducing the paper

The results directory contains aggregate reference tables. The study pipelines are separate from the lightweight package. For full runs use a fresh Linux working copy, Bash, GNU core utilities, curl, g++, gzip and several GB of disk space. Run these commands from the repository root in a dedicated Python 3.12 environment.

```sh
python -m pip install -r studies/requirements.txt
bash studies/paper/run.sh
bash studies/ceph/run.sh
bash studies/nci60/run.sh
```

- paper covers the simulation benchmark, Gough Island mouse cross and differentiation panel. real supplies preprocessing for GEO GSE175634 and GSE122380, published eQTL lists and Zenodo record 5826177. The archived marker thresholds and prior comparison are in studies/real/r3.
- ceph links GSE12626 to HapMap and checks GSE17123 and GSE17197. It reproduces the original and expanded pedigree analyses. The original 19-line and expanded 22-line samples overlap.
- nci60 links GSE116450 with TP53 calls from Faur et al., Table 1, PMC2720206. The two doses share controls. This study examines a different variant from the CEPH study.

The input URLs and integrity checks appear in the scripts. Upstream metadata and floating-point library versions may affect exact file hashes. Study runs generate local intermediate files, including genotype-linked records. Keep them private. The MIT license covers this software. External datasets and dependencies retain their own terms.

## Citation

Xiong M, Xie T. CD-QTL. Version 1.0.0. Computer software. MIT license. See CITATION.cff for full creator metadata. Cite the original data sources separately. Report issues with synthetic reproductions only.
