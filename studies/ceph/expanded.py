from prep import *
from benchmark import test, names
from scipy.stats import false_discovery_control
import itertools as it

pairs = [
    "TP53 MDM2",
    "TP53 CDKN1A",
    "TP53 BAX",
    "ATM CHEK2",
    "GADD45A CDKN1A",
    "BAX BCL2",
]
u = m[m["treatment time"] == "0hr"].set_index("IID").sort_index()
assert len(u) == 155 and all(m.groupby("IID").size() == 3)
hap = pd.read_table("hap", dtype=str).set_index("IID")
z = u.join(hap, how="inner")
assert (
    len(z) == 23
    and (z.FID == z.fam).all()
    and (z.sex == z.relationship.map({"mother": "2", "father": "1"})).all()
    and (z.population == "CEU").all()
)
with gzip.open("chr17.gz", "rt") as f:
    head = next(f).split()
    a = next(l.split() for l in f if l.startswith("rs1625895 "))
z = z.loc[z.index.isin(head)].copy()
z["call"] = [a[head.index(i)] for i in z.index]
assert set(z.call) == {"CT", "CC"} and len(z) == 19
prior = z.copy()
with gzip.open("r24.gz", "rt") as f:
    h24 = next(f).split()
    a24 = next(l.split() for l in f if l.startswith("rs1625895 "))
assert a24[:5] == a[:5]
z = (
    u.join(hap, how="inner")
    .loc[lambda t: t.index.isin(h24) | t.index.isin(prior.index)]
    .copy()
)
z["call"] = [a24[h24.index(i)] if i in h24 else prior.loc[i, "call"] for i in z.index]
assert (
    z.loc[prior.index, "call"] == prior.call
).all() and z.call.value_counts().to_dict() == {"CC": 15, "CT": 7}
idx = u.index.get_indexer(z.index)
g = (z.call == "CT").values
blocks = {}
for fam, vv in z.groupby("fam"):
    v = vv.sort_values("sex")
    blocks.setdefault(tuple(v.sex), []).append(z.index.get_indexer(v.index))
order = np.concatenate([np.ravel(t) for t in blocks.values()])


def unique_patterns(items):
    if not items:
        return [()]
    out = []
    for key in sorted(set(items)):
        sub = items.copy()
        sub.remove(key)
        out.extend((key,) + rest for rest in unique_patterns(sub))
    return out


def permutations(b):
    return unique_patterns([tuple(g[i]) for i in b])


labels = np.array(
    [
        np.concatenate([np.ravel(x) for x in v])
        for v in it.product(*[permutations(b) for b in blocks.values()])
    ]
)[:, np.argsort(order)]
obs = np.flatnonzero((labels == g).all(1))
assert len(obs) == 1
print("test", len(labels), len(z), g.sum(), z.fam.nunique())


def expressions(include_x):
    out = {}
    for gene in sorted(set(p.values())):
        keys = [
            k for k in rows if p[k] == gene and (include_x or not k.endswith("_x_at"))
        ]
        out[gene] = np.stack(
            [
                raw.loc[
                    m.set_index(["IID", "treatment time"])
                    .assign(row=m.index)
                    .xs(t, level=1)
                    .loc[u.index, "row"],
                    keys,
                ]
                .median(axis=1)
                .values
                for t in ["0hr", "2hr", "6hr"]
            ],
            axis=1,
        )
    return out


out = []
pred = []
folds = []
for incl in [False, True]:
    X = expressions(incl)
    for pair in pairs:
        A, B = pair.split()
        V = np.stack([X[A], X[B]], axis=-1)[idx]
        V /= V[:, 0].std(0)
        groups = [
            list(V[np.where(L)[1]].reshape(len(L), -1, 3, 2).transpose(2, 0, 1, 3))
            for L in [labels, ~labels]
        ]
        s = test(groups)
        assert np.isfinite(s).all()
        ps = np.mean(s >= s[obs], axis=0)
        out.extend(
            [[incl, pair, name, st, pp] for name, st, pp in zip(names, s[obs[0]], ps)]
        )
        if incl:
            continue
        for target, partner in [(A, B), (B, A)]:
            v = X[target]
            y = v[:, 2]
            base = np.column_stack([np.ones(len(v)), v[:, :2]])
            full = np.column_stack([base, X[partner][:, :2]])
            err = np.zeros((len(y), 2))
            for fam in sorted(u.fam.unique()):
                te = (u.fam == fam).values
                for k, d in enumerate([base, full]):
                    err[te, k] = (
                        y[te] - d[te] @ np.linalg.lstsq(d[~te], y[~te], rcond=None)[0]
                    ) ** 2
                folds.append([target, partner, fam, *err[te].mean(0)])
            pred.append(
                [
                    target,
                    partner,
                    *np.sqrt(err.mean(0)),
                    100 * (1 - err[:, 1].sum() / err[:, 0].sum()),
                ]
            )
d = pd.DataFrame(out, columns=["include_x", "pair", "method", "stat", "p"])
d["q6"] = d.groupby(["include_x", "method"]).p.transform(false_discovery_control)
d["q42"] = d.groupby("include_x").p.transform(false_discovery_control)
d.to_csv("gse_tests.csv", index=False)
print(
    d[~d.include_x]
    .pivot(index="pair", columns="method", values="p")
    .round(4)
    .to_string()
)
print(d.groupby("include_x")[["p", "q6", "q42"]].min())
b = pd.DataFrame(pred, columns="target partner own both gain".split())
print(b.round(4))
b.to_csv("forecasts.csv", index=False)
pd.DataFrame(folds, columns="target partner family mseSelf msePair".split()).to_csv(
    "folds.csv", index=False
)
pd.DataFrame(list(p.items()), columns=["probe", "symbol"]).to_csv(
    "probes.csv", index=False
)
with gzip.open("r28.gz", "rt") as f:
    head2 = next(f).split()
    a2 = next(l.split() for l in f if l.startswith("rs1625895 "))
assert all(a2[head2.index(i)] == prior.loc[i, "call"] for i in prior.index)
assert not any(
    a2[head2.index(i)] != "NN" for i in u.index if i in head2 and i not in prior.index
)


def run1(sub, x):
    gen = sub.call.eq("CT").values
    dict1 = {}
    for _, f1 in sub.groupby("fam"):
        r = f1.sort_values("sex")
        dict1.setdefault(tuple(r.sex), []).append(sub.index.get_indexer(r.index))
    o = np.concatenate([np.ravel(t) for t in dict1.values()])
    sets = [unique_patterns([tuple(gen[i]) for i in vals]) for vals in dict1.values()]
    lab = np.array(
        [np.concatenate([np.ravel(y) for y in item]) for item in it.product(*sets)]
    )[:, np.argsort(o)]
    j = np.flatnonzero((lab == gen).all(1))[0]
    q = x[u.index.get_indexer(sub.index)]
    q = q / q[:, 0].std(0)
    groups = [
        list(q[np.where(l)[1]].reshape(len(l), -1, 3, 2).transpose(2, 0, 1, 3))
        for l in [lab, ~lab]
    ]
    S = test(groups)
    return len(lab), *np.mean(S >= S[j], axis=0)


X = expressions(False)
x = np.stack([X["BAX"], X["BCL2"]], -1)
loo = pd.DataFrame(
    [[i, *run1(z[z.fam != f], x)] for i, f in enumerate(sorted(z.fam.unique()), 1)],
    columns=["excluded_index", "assignments"] + names,
)
loo.to_csv("robustness.csv", index=False)
print(loo.CDQTL.min(), loo.CDQTL.max(), (loo.CDQTL < 0.05).sum())
print(
    pd.read_csv("folds.csv")
    .query("target=='BAX' and partner=='TP53'")
    .eval("mseSelf > msePair")
    .sum()
)
effects = []
for frame in [prior, z]:
    q = x[u.index.get_indexer(frame.index)]
    q = q / q[:, 0].std(0)
    W = []
    for geno in ["CC", "CT"]:
        r = q[frame.call.eq(geno)]
        W.append((r - r.mean(0)).transpose(1, 0, 2))
    H = sum(y.T @ w / (len(w) - 1) for w, y, t in W)
    L = sum(t.T @ w / (len(w) - 1) for w, y, t in W)
    F = L @ H.T @ np.linalg.inv(H @ H.T + (0.2 * np.linalg.norm(H, 2)) ** 2 * np.eye(2))
    mm = [(t - y @ F.T) * w[:, ::-1] for w, y, t in W]
    delta = mm[0].mean(0) - mm[1].mean(0)
    V = sum(np.cov(r.T) / len(r) for r in mm)
    effects.append([len(frame), *delta, delta @ np.linalg.pinv(V) @ delta])
pd.DataFrame(
    effects, columns=["n", "BAX_residual_x_BCL2", "BCL2_residual_x_BAX", "stat"]
).to_csv("effects.csv", index=False)
