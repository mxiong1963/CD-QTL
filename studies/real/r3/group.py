import pandas as pd, numpy as np

d = pd.read_csv("cell_metadata.tsv.gz", sep="\t")
assert (d.cell == pd.read_csv("cell_indices.tsv.gz", sep="\t").cell_name).all()
don = list(map(int, open("../full").readline().split()[9:]))
days = [0, 1, 3, 5, 7, 11, 15]
j = d.individual.map(don.index) * 7 + d.diffday.str[3:].astype(int).map(days.index)
np.savetxt("groups", j + 133 * d.type.map({"CM": 1, "CF": 2}).fillna(0), fmt="%d")
for typ in ["CM", "CF"]:
    tab = pd.crosstab(d[d.type == typ].individual, d[d.type == typ].diffday)
    print(
        typ,
        tab[["day7", "day11", "day15"]].min(),
        (tab[["day7", "day11", "day15"]].min(axis=1) >= 20).sum(),
    )
