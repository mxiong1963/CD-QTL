"""Compare seven two-group statistics using whole-unit label permutations."""

import numpy as np
from .scores import test, names


def compare(x, genotype, stratum=None, draws=9999, seed=101):
    """Finite complete array (unit, 3 time blocks, 2 reporters) and binary 0/1 labels.
    Units must be exchangeable under the strong null within each supplied stratum.
    Use the separate CEPH scripts for correlated family data.
    """
    x = np.asarray(x, dtype=float)
    g = np.asarray(genotype)
    if x.shape != (len(g), 3, 2) or g.shape != (len(x),) or not np.isfinite(x).all():
        raise ValueError("Expected complete n by 3 by 2 data and n labels")
    if set(g) != {0, 1} or min(np.sum(g == i) for i in (0, 1)) < 6:
        raise ValueError(
            "Example interface requires at least six units in each binary group"
        )
    sd = x[:, 0].std(0)
    if np.any(sd == 0) or draws < 1:
        raise ValueError("Check baseline variance and permutation count")
    x = x / sd
    strata = np.zeros(len(g)) if stratum is None else np.asarray(stratum)
    if strata.shape != g.shape:
        raise ValueError("One stratum per unit is required")
    indices = [np.flatnonzero(strata == i) for i in np.unique(strata)]
    if sum(map(len, indices)) != len(g) or not any(
        np.unique(g[i]).size == 2 for i in indices
    ):
        raise ValueError("Incomplete strata or no within-stratum variation")
    rng = np.random.default_rng(seed)

    def score(lab):
        return test(
            [
                list(x[np.where(k)[1]].reshape(len(k), -1, 3, 2).transpose(2, 0, 1, 3))
                for k in (lab, ~lab)
            ]
        )

    g = g.astype(bool)
    obs = score(g[None, :])[0]
    if not np.isfinite(obs).all():
        raise ArithmeticError("Degenerate scores")
    counts = np.ones(len(obs))
    for start in range(0, draws, 128):
        lab = np.tile(g, (min(draws - start, 128), 1))
        for i in indices:
            lab[:, i] = rng.permuted(lab[:, i], axis=1)
        s = score(lab)
        if not np.isfinite(s).all():
            raise ArithmeticError("Invalid permutation statistic")
        counts += (s >= obs).sum(0)
    return dict(zip(names, zip(obs.tolist(), (counts / (draws + 1)).tolist())))
