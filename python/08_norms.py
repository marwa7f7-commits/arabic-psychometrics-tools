"""Empirical score conversions per subscale. From the project root, Python 3.9+."""
import csv
from collections import Counter
from pathlib import Path
import statistics
import subprocess
import sys

CUTS = (4, 11, 23, 40, 60, 77, 89, 96)
FIELDS = ["raw", "frequency", "below", "z", "t_score", "percentile_rank", "stanine", "support"]


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f"Invalid headers: {path}")
        rows = list(reader)
    if not rows or any(None in r or None in r.values() for r in rows):
        raise ValueError(f"Check row lengths: {path}")
    return [{k:v.strip(" \t") for k,v in r.items()} for r in rows]


def write(out, name, header, rows):
    with (out/(name+".csv")).open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(rows)


def strata(rows, src, mode):
    ids = [r["id"] for r in rows]
    if len(set(ids)) != len(ids) or any(i in ("","NA") for i in ids):
        raise ValueError("Check missing or repeated reference IDs")
    if mode == "pooled":
        return ["ALL"]*len(rows)
    if mode == "group":
        labels = [r.get("group","") for r in rows]
    elif mode == "strata":
        meta = read(src/"strata.csv")
        mapping = {r["id"]:r["stratum"] for r in meta}
        if len(mapping)!=len(meta) or set(mapping)!=set(ids):
            raise ValueError("strata.csv must match the reference IDs one-to-one")
        labels = [mapping[i] for i in ids]
    else:
        raise ValueError("Expected pooled, group or strata")
    if any(label in ("","NA") for label in labels):
        raise ValueError("Missing stratum")
    return labels


def convert(data, low, high, minimum):
    counts = Counter(data)
    n = len(data)
    mean = statistics.mean(data) if n else None
    sd = statistics.stdev(data) if n>1 else None
    status = "insufficient_n" if n<minimum else "constant" if not sd else "ok"
    table = {}
    if status=="ok":
        below = 0
        for raw in range(low,high+1):
            freq = counts[raw]
            if below==n or below+freq==0:
                table[raw] = [raw, freq, below, None, None, None, None, "outside_observed"]
            else:
                z = (raw-mean)/sd
                # Compare integers so that exact boundaries enter the higher band.
                rank_numerator = 50*(2*below+freq)
                stanine = 1+sum(rank_numerator>=cut*n for cut in CUTS)
                table[raw] = [raw,freq,below,z,50+10*z,rank_numerator/n,stanine,
                              "observed" if freq else "gap"]
            below += freq
    return [n,mean,sd,min(data,default=None),max(data,default=None),status], table


def main():
    args = ["psychometrics-demo","pooled","30"]
    args[:len(sys.argv)-1] = sys.argv[1:]
    folder,mode,minimum = args
    minimum = int(minimum)
    if minimum<2:
        raise ValueError("Minimum must be at least 2")
    src = Path(folder)
    log = subprocess.check_output([sys.executable,"python/01_data_preparation.py",folder],text=True)
    print(log.strip())
    dest = Path(log.strip().split("flags. ",1)[1])
    rows = read(dest/"scored.csv")
    labels = strata(rows,src,mode)
    bounds = {}
    for item in read(src/"demo_codebook.csv"):
        if item["factor"]:
            levels = list(map(int,item["values"].split("|")))
            lo,hi = bounds.get(item["factor"],(0,0))
            bounds[item["factor"]] = lo+min(levels),hi+max(levels)
    summary,lookup,people = [],[],[]
    for label in dict.fromkeys(labels):
        block = [row for row,g in zip(rows,labels) if g==label]
        for factor,(low,high) in bounds.items():
            values = [int(r["sum_"+factor]) if r["sum_"+factor] else None for r in block]
            valid = [v for v in values if v is not None]
            info,table = convert(valid,low,high,minimum)
            base = [mode,label,factor]
            summary.append(base+[len(block),len(block)-len(valid),minimum,low,high]+info)
            lookup.extend(base+[len(valid)]+v for v in table.values())
            for r,v in zip(block,values):
                status = "missing" if v is None else info[-1]
                transformed = table[v][3:7] if status=="ok" else [None]*4
                people.append([r["id"],*base,v,*transformed,status])
    prefix = ["mode","stratum","factor"]
    write(dest,"reference",prefix+"total missing min_n possible_min possible_max n mean sd observed_min observed_max status".split(),summary)
    write(dest,"conversion",prefix+["n"]+FIELDS,lookup)
    write(dest,"individual",["id"]+prefix+"raw z t_score percentile_rank stanine status".split(),people)
    print("NORMS_OUTPUT="+str(dest))


if __name__=="__main__":
    main()
