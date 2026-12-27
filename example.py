from cdqtl import compare
import numpy as np

if __name__ == "__main__":
    x = np.random.default_rng(3).normal(size=(80, 3, 2))
    g = np.arange(80) % 2
    x[:, 2, 0] += g * x[:, 0, 1]
    for name, (stat, p) in compare(x, g, draws=999).items():
        print(name, round(stat, 4), p)
