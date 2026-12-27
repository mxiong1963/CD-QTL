import unittest
import numpy as np
from cdqtl import compare


class TestMethods(unittest.TestCase):
    def setUp(self):
        self.x = np.random.default_rng(3).normal(size=(80, 3, 2))
        self.g = np.arange(80) % 2
        self.x[:, 2, 0] += self.g * self.x[:, 0, 1]

    def test_reference(self):
        d = compare(self.x, self.g, draws=999)
        self.assertEqual(len(d), 7)
        np.testing.assert_allclose(
            [v[1] for v in d.values()], [0.709, 0.46, 0.468, 0.427, 0.081, 0.001, 0.003]
        )

    def test_adjusted(self):
        groups = []
        for i in [1, 0]:
            x = self.x[self.g == i] / self.x[:, 0].std(0)
            groups.append((x - x.mean(0)).transpose(1, 0, 2))
        H = sum(y.T @ w / (len(w) - 1) for w, y, z in groups)
        L = sum(z.T @ w / (len(w) - 1) for w, y, z in groups)
        F = np.linalg.solve(
            H @ H.T + 0.04 * np.linalg.norm(H, 2) ** 2 * np.eye(2), H @ L.T
        ).T
        b = [(z - y @ F.T) * w[:, ::-1] for w, y, z in groups]
        delta = b[1].mean(0) - b[0].mean(0)
        V = sum(np.cov(q.T) / len(q) for q in b)
        self.assertAlmostEqual(
            delta @ np.linalg.solve(V, delta),
            compare(self.x, self.g, draws=9)["CDQTL"][0],
        )

    def test_strata(self):
        a = np.arange(80) // 10
        self.assertEqual(
            compare(self.x, self.g, a, 130, 42), compare(self.x, self.g, a, 130, 42)
        )
        with self.assertRaises(ValueError):
            compare(self.x, self.g, self.g)

    def test_invalid(self):
        for x in [self.x[:, :2], self.x * np.nan, self.x * 0]:
            with self.assertRaises(ValueError):
                compare(x, self.g)

    def test_swap(self):
        a = compare(self.x, self.g, draws=50)
        b = compare(self.x, 1 - self.g, draws=50)
        np.testing.assert_allclose(list(a.values()), list(b.values()))
