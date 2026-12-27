from benchmark import *
from scipy.stats import false_discovery_control
import zipfile, os


def init():
    global X, G, C, pan
    z = zipfile.ZipFile("Gough.zip")

    def read(n, **kw):
        return pd.read_csv(
            z.open("gough_" + n + ".csv"),
            comment="#",
            index_col=0,
            na_values=["-"],
            **kw
        )

    M = read("gmap")
    pan = []
    for i in range(1, 20):
        s = M.loc[M.chr.astype(str) == str(i), "pos"]
        pan.append((s - (s.min() + s.max()) / 2).abs().idxmin())
    G = read("geno", usecols=["ID"] + pan)
    C = read("covar")
    X = read("pheno")


def runext(arg):
    i, shift = arg
    t = pan[i]
    x = X.iloc[:, np.array([0, 1, 5, 6, 10, 11]) + shift].dropna()
    g = G.loc[x.index, t]
    idx = g.index[g.isin(["GG", "WW"])]
    data = x.loc[idx].values
    gr = (g.loc[idx] == "GG").values
    blocks = list(C.loc[idx].groupby(["Mom", "Dad", "sex"]).indices.values())
    for b in blocks:
        data[b] -= data[b].mean(0)
    return perm(data, gr, blocks, 89500 + i, t, i + 1, shift)


def perm(data, gr, blocks, seed, t, chrom, shift):
    rng = np.random.default_rng(seed)
    data = data / np.tile(data[:, :2].std(0), 3)
    label = np.tile(gr, (10000 if len(gr) == 19 else 2000, 1))
    for b in blocks:
        label[1:, b] = rng.permuted(label[1:, b], axis=1)
    rr = []
    for L in np.array_split(label, 40):
        groups = []
        for m in [L, ~L]:
            x = data[np.where(m)[1]].reshape(len(m), -1, 6)
            groups.append(np.split(x, 3, axis=2))
        rr.append(test(groups))
    a = np.vstack(rr)
    return [
        chrom,
        t,
        shift,
        len(gr),
        gr.sum(),
        sum(len(b) for b in blocks if len(np.unique(gr[b])) > 1),
        *np.mean(a >= a[:1], 0),
    ]


def save(r, file):
    d = pd.DataFrame(
        r, columns=["index", "marker", "shift", "n", "group1", "permutable"] + names
    )
    for name in names:
        d[name + "_q"] = d.groupby("shift")[name].transform(
            lambda x: false_discovery_control(x)
        )
    d.to_csv(file, index=False)


if __name__ == "__main__":
    init()
    with Pool(4) as p:
        r = p.map(runext, [(i, j) for j in [0, 2] for i in range(19)])
    save(r, "external.csv")
