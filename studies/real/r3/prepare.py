import numpy as np, pandas as pd, hashlib

a = pd.read_csv("../human.csv.gz", usecols=["gene", "rs"])
annot = pd.read_csv("map.gz", sep="\t", header=None, usecols=[0, 1], low_memory=False)
annot[0] = annot[0].str.split(".").str[0]
annot = annot.drop_duplicates()
annot = annot[~annot[0].duplicated(False) & ~annot[1].duplicated(False)]
sym = dict(annot.values)
raw = pd.read_csv("../counts.gz", sep=r"\s+", index_col=0)
don = open("../full").readline().split()[9:]
D = [0, 1, 3, 5, 6, 7, 8, 9, 10, 11, 12, 14, 15]
L = np.log2(0.5 + 1e6 * raw / raw.sum())
ref = pd.read_csv("gene_indices_counts.tsv.gz", sep="\t")
assert (ref.gene_index.values == np.arange(1, 38944)).all()
ix = dict(zip(ref.gene_name, ref.index))
A = np.fromfile("agg", dtype="int32").reshape(3, 19, 7, -1)
print("UMI", A[0].sum())
B = np.log2(0.5 + 1e6 * A / np.maximum(1, A.sum(-1, keepdims=True)))
assert np.isfinite(B).all()
cand = [
    v
    for v in a.gene.unique()
    if sym.get(v) in ix
    and np.median(B[0, :, 0, ix[sym[v]]]) >= 1
    and np.median(L.loc[v, [i + "_0" for i in don]]) >= 1
]
cand = sorted(cand, key=lambda s: hashlib.sha256(s.encode()).hexdigest())
print("eligible", len(cand))
a = a[a.gene.isin(cand[:300])].copy()
keep = set(a.rs)
dos = {}
with open("../full") as f:
    for line in f:
        s = line.split("\t", 3)[2]
        if s in keep:
            dos[s] = np.array(line.split()[9:], float)
a["var"] = a.rs.map({s: v.var() for s, v in dos.items()})
a = a.sort_values(["gene", "var", "rs"]).drop_duplicates("gene", keep="last")
a["symbol"] = a.gene.map(sym)
a.to_csv("Human_panel.csv", index=False)
g = np.stack([dos[r] for r in a.rs])
Y = L.loc[a.gene, [i + "_" + str(d) for i in don for d in D]].values.reshape(
    len(a), 19, -1
)
np.savez("Bulk.npz", y=Y, g=g, t=D)
d = np.loadtxt("groups", dtype=int)
for k, name in enumerate(["Single", "CM", "CF"]):
    ind = [0, 1, 2, 4, 5, 6] if not k else [4, 5, 6]
    n = np.bincount(d if k else d % 133, minlength=399).reshape(3, 19, 7)[k][:, ind]
    mask = n.min(1) >= 20
    yi = B[k][:, ind][:, :, a.symbol.map(ix).values].transpose(2, 0, 1)
    print(name, n[mask].sum(), mask.sum(), yi.shape)
    np.savez(
        name + ".npz",
        y=yi[:, mask],
        g=g[:, mask],
        t=np.array([0, 1, 3, 5, 7, 11, 15])[ind],
    )
