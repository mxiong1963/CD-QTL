import numpy as np, pandas as pd
from scipy.linalg import expm
from multiprocessing import Pool

tr = lambda a: a.swapaxes(-1, -2)


def quad(d, v):
    return (d[..., None, :] @ (np.linalg.pinv(v, rcond=1e-12) @ d[..., None]))[
        ..., 0, 0
    ]


names = ["LinearGxT", "RandomIntercept", "Profile", "Slope", "Real9", "RawCov", "CDQTL"]


def test(groups):
    means = []
    vs = []
    hs = []
    ls = []
    fs = []
    vf = []
    bs = []
    vb = []
    cent = []
    ns = []
    for W, Y, Z in groups:
        n = W.shape[1]
        ns.append(n)
        Q = np.concatenate([(Z - W) / np.sqrt(2), (W - 2 * Y + Z) / np.sqrt(6)], 2)
        means.append(Q.mean(1))
        R = Q - Q.mean(1, keepdims=True)
        vs.append(tr(R) @ R / (n - 1) / n)
        w, y, z = [a - a.mean(1, keepdims=True) for a in [W, Y, Z]]
        cent.append((w, y, z))
        h = tr(y) @ w
        l = tr(z) @ w
        hs.append(h / (n - 1))
        ls.append(l / (n - 1))
        for x, u, est, var in [(y, w, fs, vf), (y, y, bs, vb)]:
            S = np.linalg.pinv(tr(x) @ u, rcond=1e-12)
            F = tr(z) @ u @ S
            est.append(F)
            residual = z - x @ tr(F)
            fac = u @ S
            infl = (residual[:, :, :, None] * fac[:, :, None, :]).reshape(len(w), n, 4)
            var.append(tr(infl) @ infl)
    d = means[1] - means[0]
    v = sum(vs)
    linear = (d[:, :2] ** 2 / np.diagonal(v, axis1=1, axis2=2)[:, :2]).sum(1)
    scale = (
        sum(
            np.diagonal(x, axis1=1, axis2=2).reshape(len(x), 2, 2).mean(1) * n * (n - 1)
            for n, x in zip(ns, vs)
        )
        / (sum(ns) - 2)
        * sum(1 / n for n in ns)
    )
    ri = (d.reshape(len(d), 2, 2) ** 2 / scale[:, None, :]).sum((1, 2))
    H = sum(hs)
    L = sum(ls)
    lam = (0.2 * np.linalg.svd(H, compute_uv=False)[:, 0]) ** 2
    F = L @ tr(H) @ np.linalg.inv(H @ tr(H) + lam[:, None, None] * np.eye(2))
    ms = []
    vv = []
    mm = []
    uu = []
    for w, y, z in cent:
        n = w.shape[1]
        b = (z - y @ tr(F)) * w[:, :, ::-1]
        m = b.mean(1, keepdims=True)
        raw = z * w[:, :, ::-1]
        rm = raw.mean(1, keepdims=True)
        mm.append(rm[:, 0])
        uu.append(tr(raw - rm) @ (raw - rm) / (n * (n - 1)))
        ms.append(m[:, 0])
        vv.append(tr(b - m) @ (b - m) / (n * (n - 1)))

    def diff(a, b):
        return quad((a[1] - a[0]).reshape(len(d), 4), sum(b))

    return np.column_stack(
        [
            linear,
            ri,
            quad(d, v),
            diff(bs, vb),
            diff(fs, vf),
            quad(mm[1] - mm[0], sum(uu)),
            quad(ms[1] - ms[0], sum(vv)),
        ]
    )


def run(args):
    N, kind, seed = args
    rng = np.random.default_rng(seed)
    out = []
    for j in range(25):
        groups = []
        for sign in [-1, 1]:
            k = 0.7 + sign * 0.15 * (kind == "rate")
            c = 0.6 + sign * 0.3 * (kind in ["edge", "rankEdge", "joint"])
            J = np.array([[-k, c], [0, -1.2]])
            A = sum(expm(t * J) for t in 0.25 + 0.05 * np.arange(8)) / 8
            B = expm(1.6 * J) @ A
            x = (
                rng.normal(size=(200, N // 2, 2))
                @ np.linalg.cholesky([[1, 0.4], [0.4, 1]]).T
            )
            if kind.startswith("rank"):
                x[:, :, 1] = x[:, :, 0]
            if kind == "baseline":
                x[:, :, 0] += 0.5 * sign
            if kind == "scale" and sign == 1:
                x[:, :, 1] *= 1.7
            e = rng.normal(size=x.shape) * np.sqrt(0.85 / 6)
            w = x + e
            y = x @ A.T + rng.normal(size=x.shape) * np.sqrt(0.85 / 8)
            z = x @ B.T + rng.normal(size=x.shape) * np.sqrt(0.85 / 8)
            if kind in ["mean", "joint"]:
                z[:, :, 0] += 0.10 * sign
            if sign == 1 and kind in ["drift", "cross"]:
                z += 0.5 * (e if kind == "drift" else e[:, :, ::-1])
            groups.append((w, y, z))
        out.append(test(groups))
    return np.vstack(out)


if __name__ == "__main__":
    rows = []
    pairs = []
    tasks = [
        (N, k, 572200 + i * 100 + j)
        for i, N in enumerate([60, 130, 400])
        for j, k in enumerate(
            "train clean mean edge joint rate rankNull rankEdge drift cross baseline scale".split()
        )
    ]
    with Pool(5) as pool:
        for (N, k, _), a in zip(tasks, pool.imap(run, tasks)):
            if k == "train":
                thr = np.quantile(a, 0.95, axis=0)
                continue
            r = (a > thr).astype(float)
            rows.append([N, k, *r.mean(0)])
            for j, name in enumerate(names[:-1]):
                d = r[:, -1] - r[:, j]
                pairs.append([N, k, name, d.mean(), 1.96 * d.std() / np.sqrt(len(d))])
    pd.DataFrame(rows, columns=["N", "case"] + names).to_csv(
        "benchmark.csv", index=False
    )
    pd.DataFrame(pairs, columns=["N", "case", "reference", "gain", "margin"]).to_csv(
        "paired.csv", index=False
    )
