from lxml import etree
import pandas as pd, numpy as np, gzip, csv, re

root = etree.parse("tp53.xml")
t = [
    ["".join(x.itertext()).strip() for x in row]
    for row in root.xpath("//table")[0].xpath(".//tr")
]
with gzip.open("top.gz", "rt") as f:
    for r in csv.reader(f, delimiter="\t"):
        if not r:
            continue
        if r[0] == "!Sample_title":
            titles = r[1:]
        if r[0] == "!Sample_source_name_ch1":
            ids = [x.split("line ")[-1] for x in r[1:]]
        if r[0] == "!Sample_characteristics_ch1" and r[1].startswith("tissue"):
            ts = [x[8:] for x in r[1:]]
        if r[0] == "!Sample_data_processing":
            proc = r[1]
        if r[0] == "!series_matrix_table_begin":
            break
if __name__ == "__main__":
    print(t[:4], t[-2:])
    print(" ".join(r[-4] for r in t if len(r) >= 4))
    print(len(ids), list(dict.fromkeys(ids)))
    print(titles[:13])
    print(proc[-540:])
