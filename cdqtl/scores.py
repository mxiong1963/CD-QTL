import numpy as np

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
