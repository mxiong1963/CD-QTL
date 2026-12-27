from external import *

folder = "../real/r3/"
Y = np.load(folder + "Single.npz")["y"]
G = np.load(folder + "Single.npz")["g"]
p = pd.read_csv(folder + "human8.csv")


def evaluate(i):
    g = G[i] >= p.loc[i, "cut"]
    x = np.stack([Y[i], (Y.sum(0) - Y[i]) / 299], -1)
    data = np.column_stack([x[:, 0], x[:, 2:4].mean(1), x[:, 4:].mean(1)])
    return perm(data, g, [np.arange(len(g))], 10777 + i, p.loc[i, "rs"], i, 0)


if __name__ == "__main__":
    with Pool(4) as pool:
        r = pool.map(evaluate, p.dropna(subset=["cut"]).index)
    save(r, "human.csv")
