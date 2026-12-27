from prep import m, gzip, pd

u = m[m["treatment time"] == "0hr"].set_index("IID")
h = pd.read_table("hap", dtype=str).set_index("IID")
v = u.join(h, how="inner")
assert (
    len(v) == 23
    and (v.fam == v.FID).all()
    and (v.sex == v.relationship.map({"mother": "2", "father": "1"})).all()
)
w = pd.DataFrame()
for name in ["chr17", "r24", "r3", "r28"]:
    with gzip.open(name + ".gz", "rt") as f:
        head = next(f).split()
        a = next(l.split() for l in f if l.startswith("rs1625895 "))
        assert a[1:5] == ["C/T", "chr17", "7518840", "+"]
        t = pd.Series(dict(zip(head[11:], a[11:])))
        assert t.index.is_unique and len(t) == len(head) - 11
        w = w.join(t.rename(name), how="outer")
s = pd.read_csv("17197.snps", header=None, index_col=1)
assert s.index.is_unique and len(s) == 88 and set(s[0]) == {"rs1625895"}
s["omni"] = (
    (s[2] + s[3])
    .str.translate(str.maketrans("GA", "CT"))
    .map(lambda x: "".join(sorted(x)))
)
w = w.join(s.omni, how="outer").replace({"NN": None, "--": None})
v = w.reindex(v.index)
add = v[v.chr17.isna() & v.r24.notna()]
print(w.count(), v.count(), add, s.loc[add.index, 4])
for z in [w, v]:
    for c in ["chr17", "r24", "r3", "r28"]:
        q = z[[c, "omni"]].dropna()
        print(c, len(q), (q[c] == q.omni).sum())
print("other", len(u.index.intersection(s.index.difference(v.index))))
assert (
    len(add) == 3
    and add.r28.isna().all()
    and (add.r24 == add.omni).all()
    and (s.loc[add.index, 4] > 0.7).all()
)
assert (v.nunique(axis=1) <= 1).all()
cy = pd.read_csv("17123.rows")
assert (
    len(cy) == 88
    and cy["Sample ID"].nunique() == 88
    and "rs1625895" not in cy["SNP Name"].values
)
