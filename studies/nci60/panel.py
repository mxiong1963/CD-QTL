from read import *
from benchmark import test, names
from scipy.stats import false_discovery_control
from itertools import combinations, product
import math

pairs = [
    "TP53 MDM2",
    "TP53 CDKN1A",
    "TP53 BAX",
    "ATM CHEK2",
    "GADD45A CDKN1A",
    "BAX BCL2",
]


def norm(x):
    return re.sub(
        "[^A-Z0-9]", "", x.upper().replace("/ATCC", "").replace("LOXIMVI", "LOX")
    )


calls = {norm(r[1]): r[3] for r in t[1:]}
assert len(calls) == len(t) - 1
a = pd.DataFrame(dict(line=ids, tissue=ts, title=titles))
a["dose"] = [int(x.split("_")[-2][:-2]) for x in titles]
a["hour"] = [int(x.split("_")[-1][:-1]) for x in titles]
assert all(x.startswith(i + "_") for x, i in zip(titles, ids))
a["call"] = a.line.map(lambda x: calls.get(norm(x)))
print("unmatched", a[a.call.isna()].line.unique(), set(calls) - set(map(norm, ids)))
assert a.groupby("line").tissue.nunique().max() == 1
print(a.groupby(["dose", "hour"]).size())
idx = a.reset_index().pivot(index="line", columns=["dose", "hour"], values="index")
meta = (
    a.drop_duplicates("line").set_index("line")[["tissue", "call"]].reindex(idx.index)
)
meta["status"] = [{norm(r[1]): r[2] for r in t[1:]}.get(norm(i)) for i in meta.index]
meta["keep"] = meta.call.notna() & ~meta.index.isin(
    ["MDA-MB-435", "NCI-ADR-RES", "SNB-19"]
)
for dose in [1000, 10]:
    meta[str(dose)] = (
        idx.loc[:, list(product([0, dose], [2, 6, 24]))].notna().all(axis=1)
    )
    print(
        meta[meta.keep & meta[str(dose)]]
        .groupby(["tissue", "call"])
        .size()
        .unstack(fill_value=0)
    )
meta.to_csv("eligibility.csv")
print(root.xpath("//article-id/text()")[-4:])
p = {}
with gzip.open("annot.gz", "rt") as f:
    for line in f:
        b = line.split("\t")
        if (
            len(b) > 2
            and b[2] in set(" ".join(pairs).split())
            and not b[0].endswith("_x_at")
        ):
            p[b[0]] = b[2]
with gzip.open("top.gz", "rt") as f:
    for l in f:
        if l.startswith("!series_matrix_table_begin"):
            break
    next(f)
    raw = {}
    for l in f:
        r = l.rstrip().split("\t")
        k = r[0].strip('"')
        if k in p:
            raw[k] = np.array(r[1:], float)
assert len(raw) == len(p) == 17
x = {
    gene: np.median([raw[k] for k in p if p[k] == gene], axis=0)
    for gene in sorted(set(p.values()))
}
out = []
B = 19999
for mode, dose in [
    ("primary", 1000),
    ("low", 10),
    ("centered", 1000),
    ("centered_low", 10),
    ("mutation", 1000),
]:
    m = meta.loc[meta.keep & meta[str(dose)]]
    g = m.call.ne("G/G").values
    strata = list(
        m.groupby(
            ["tissue", "status"] if mode == "mutation" else "tissue"
        ).indices.values()
    )
    rng = np.random.default_rng(126260 + dose)
    labs = np.tile(g, (B + 1, 1))
    for ix in strata:
        labs[1:, ix] = rng.permuted(labs[1:, ix], axis=1)
    assert all((labs[:, ix].sum(1) == g[ix].sum()).all() for ix in strata)
    print(
        mode,
        len(m),
        g.sum(),
        math.prod(math.comb(len(i), int(g[i].sum())) for i in strata),
        flush=True,
    )

    def val(d):
        return idx.loc[m.index, [(d, t) for t in [2, 6, 24]]].values.astype(int)

    for pair in pairs:
        v = np.stack([x[k][val(dose)] - x[k][val(0)] for k in pair.split()], -1)
        if mode.startswith("centered"):
            for ix in strata:
                v[ix] -= v[ix].mean(0)
        v /= v[:, 0].std(0)

        def calc(L):
            return test(
                [
                    list(
                        v[np.where(z)[1]]
                        .reshape(len(z), -1, 3, 2)
                        .transpose(2, 0, 1, 3)
                    )
                    for z in [L, ~L]
                ]
            )

        R = np.vstack([calc(L) for L in np.array_split(labs, 40)])
        assert np.isfinite(R).all()
        ps = (R >= R[0]).mean(0)
        for name, st, pp in zip(names, R[0], ps):
            out.append([mode, pair, name, st, pp])
    d = pd.DataFrame(out, columns=["mode", "pair", "method", "stat", "p"])
    d["q6"] = d.groupby(["mode", "method"]).p.transform(false_discovery_control)
    d["q42"] = d.groupby("mode").p.transform(false_discovery_control)
    d.to_csv("tests.csv", index=False)
    print(d[d["mode"] == mode].nsmallest(3, "p"), flush=True)
ix = d["mode"].isin(["primary", "low"])
d.loc[ix, "q84"] = false_discovery_control(d.loc[ix, "p"])
d.to_csv("tests.csv", index=False)
