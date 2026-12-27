import hashlib, pandas as pd, numpy as np


def human():
    assert (
        hashlib.md5(open("full", "rb").read()).hexdigest()
        == "3775cb636cca499ed1d6aa7a32dc1b98"
    )
    a, b = [
        pd.read_csv(f, sep="\t", names=["rs", "gene", "p" + k, "fdr" + k], header=0)
        for f, k in [("pub.zip", "L"), ("nonlinear.zip", "Q")]
    ]
    pairs = a.merge(b, on=["rs", "gene"]).drop_duplicates(["gene", "rs"])
    print("published", len(a), len(b), len(pairs))
    keep = set(pairs.rs)
    X = {}
    dups = set()
    with open("full") as f:
        donors = f.readline().split()[9:]
        for line in f:
            cols = line.split("\t", 3)
            if cols[2] not in keep:
                continue
            rs = cols[2]
            if rs in X:
                dups.add(rs)
            if cols[0][3:].isdigit() and 1 <= int(cols[0][3:]) <= 22:
                X[rs] = (
                    int(cols[0][3:]),
                    np.fromstring(cols[3].split("\t", 6)[6], sep="\t"),
                )
    for r in dups:
        X.pop(r, None)
    print("matched", len(X), len(dups))
    X = {
        k: v
        for k, v in X.items()
        if v[1].size == 19 and 0.4 <= v[1].mean() <= 1.6 and v[1].std() > 0.35
    }
    raw = pd.read_csv("counts.gz", sep=r"\s+", index_col=0)
    days = np.array(
        [t for t in range(16) if all(f"{i}_{t}" in raw.columns for i in donors)]
    )
    pairs = (
        pairs[pairs.rs.isin(X) & pairs.gene.isin(raw.index)]
        .sort_values(["gene", "rs"])
        .reset_index(drop=True)
    )
    genes, c = np.unique(pairs.gene, return_counts=True)
    pairs["chr"] = [X[r][0] for r in pairs.rs]
    print(pairs.chr.value_counts().sort_index())
    G = np.stack([X[r][1] for r in pairs.rs])
    L = np.log2(0.5 + 1e6 * raw / raw.sum())
    y = L.loc[genes, [f"{i}_{t}" for i in donors for t in days]].values.reshape(
        len(genes), 19, -1
    )
    return y, G, days, pairs, np.r_[0, c.cumsum()]


human()[3][["rs", "gene"]].to_csv("human.csv.gz", index=False)
