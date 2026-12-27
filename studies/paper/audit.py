from benchmark import *
from scipy.stats import mannwhitneyu

if __name__ == "__main__":
    tasks = [
        (400, k, 572400 + j)
        for j, k in enumerate(
            "train clean mean edge joint rate rankNull rankEdge drift cross baseline scale".split()
        )
    ]
    old = pd.read_csv("benchmark.csv").query("N==400").set_index("case")
    rows = []
    with Pool(4) as pool:
        for (_, k, _), a in zip(tasks, pool.imap(run, tasks)):
            if k == "train":
                thr = np.quantile(a, 0.95, axis=0)
                continue
            assert np.allclose((a > thr).mean(0), old.loc[k, names])
            if k in ["clean", "rankNull"]:
                null = a
                continue
            if k not in ["edge", "rankEdge", "rate", "mean"]:
                continue
            for j, m in enumerate(names):
                rows.append(
                    [
                        k,
                        m,
                        np.mean(a[:, j] > np.quantile(null[:, j], 0.95)),
                        mannwhitneyu(a[:, j], null[:, j]).statistic / len(a) ** 2,
                    ]
                )
    d = pd.DataFrame(rows, columns=["case", "method", "at5", "AUC"])
    print(d.query("case=='edge'"))
    d.to_csv("audit.csv", index=False)
    human = pd.read_csv("human.csv")
    orig = pd.read_csv("../real/r3/human10.csv")
    assert np.allclose(human.CDQTL, orig.student)
    assert len(human) == 293 and len(pd.read_csv("external.csv")) == 38
