from benchmark import *

for file in ["external", "human"]:
    for s, d in pd.read_csv(file + ".csv").groupby("shift"):
        print(file, s, d.n.min(), d.n.max(), d.permutable.min())
        for name in names:
            print(
                name,
                (d[name] < 0.05).sum(),
                (d[name + "_q"] < 0.05).sum(),
                d[name].min(),
                d[name + "_q"].min(),
            )
