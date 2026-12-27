import numpy as np, pandas as pd, gzip, csv

meta = {}
with gzip.open("matrix.gz", "rt") as f:
    for r in csv.reader(f, delimiter="\t"):
        if not r:
            continue
        if r[0] == "!Sample_characteristics_ch1":
            meta[r[1].split(":")[0]] = [s.split(": ")[-1] for s in r[1:]]
        if r[0] == "!Sample_title":
            meta["title"] = r[1:]
        if r[0] == "!series_matrix_table_begin":
            break
    m = pd.DataFrame(meta)
    print(m.columns)
    m["fam"] = m["ceph id"].str.split(".").str[0]
    print(m.groupby(["fam", "relationship"]).size().unstack().to_string())
    print(m.nunique())
    print((m["title"].str.split("-").str[0] != m["coriell cell line"]).sum())
with gzip.open("annot.gz", "rt") as f:
    for line in f:
        if line.startswith("ID\t"):
            break
    p = {}
    for r in f:
        b = r.split("\t")
        if len(b) > 2 and b[2] in "TP53 MDM2 CDKN1A BAX ATM CHEK2 GADD45A BCL2".split():
            p[b[0]] = b[2]
print(p)
with gzip.open("matrix.gz", "rt") as f:
    for line in f:
        if line.startswith("!series_matrix_table_begin"):
            break
    header = next(f)
    rows = {}
    for line in f:
        probe, _, vals = line.partition("\t")
        probe = probe.strip('"')
        if probe in p:
            rows[probe] = np.fromstring(vals, sep="\t")
assert set(rows) == set(p)
assert all(len(a) == 465 and np.isfinite(a).all() for a in rows.values())
raw = pd.DataFrame(rows)
assert all(m["title"] == m["coriell cell line"] + "-" + m["treatment time"])
m["IID"] = m["coriell cell line"].str.replace("GM", "NA")
print(
    m.groupby("IID")
    .agg({"fam": "nunique", "relationship": "nunique", "treatment time": "nunique"})
    .value_counts()
)
print(raw.min().min(), raw.max().max())
print(m.groupby(["treatment time", "treatment"]).size())
