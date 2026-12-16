"""Descriptives and item diagnostics. Run from repository root, Python 3.9+."""
import csv
from math import sqrt
from pathlib import Path
from statistics import mean, stdev, variance
import subprocess
import sys


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(folder, name, header, rows):
    with (folder / (name+".csv")).open("x", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(header.split())
        w.writerows(rows)


def describe(x, size, lo, hi):
    n = len(x)
    if not n:
        return [0, size] + [None]*8
    m = mean(x)
    sd = stdev(x) if n > 1 else None
    skew = kurt = None
    if sd and n > 2:
        z = [(v-m)/sd for v in x]
        skew = n*sum(t**3 for t in z)/((n-1)*(n-2))
        if n > 3:
            kurt = (n*(n+1)*sum(t**4 for t in z)/((n-1)*(n-2)*(n-3))
                    - 3*(n-1)**2/((n-2)*(n-3)))
    return [n, size-n, m, sd, min(x), max(x), skew, kurt,
            100*x.count(lo)/n, 100*x.count(hi)/n]


def pearson(x, y):
    if len(x) < 2 or not variance(x) or not variance(y):
        return None
    a, b = mean(x), mean(y)
    return sum((u-a)*(v-b) for u, v in zip(x, y))/((len(x)-1)*stdev(x)*stdev(y))


def total(columns):
    return [sum(row) for row in zip(*columns)]


def alpha(columns):
    k = len(columns)
    if k < 2 or len(columns[0]) < 2:
        return None
    v = variance(total(columns))
    return k/(k-1)*(1-sum(map(variance, columns))/v) if v else None


def analyze(folder, dest):
    book = [r for r in read(folder/"demo_codebook.csv") if r["factor"].strip()]
    rows = read(dest/"scored.csv")
    groups, bounds = {}, {}
    for r in book:
        key = r["variable"].strip()
        groups.setdefault(r["factor"].strip(), []).append(key)
        levels = list(map(int, r["values"].split("|")))
        bounds[key] = min(levels), max(levels)
    data = {k: [int(r[k]) if r[k] else None for r in rows] for k in bounds}
    items, scales = [], []
    for factor, keys in groups.items():
        # Hold the same respondents fixed for all deletions in this factor.
        ix = [i for i in range(len(rows)) if all(data[k][i] is not None for k in keys)]
        cols = [[data[k][i] for i in ix] for k in keys]
        limits = [sum(bounds[k][j] for k in keys) for j in (0, 1)]
        scales.append([factor, len(keys), *describe(total(cols), len(rows), *limits), alpha(cols)])
        for j, key in enumerate(keys):
            rest = cols[:j]+cols[j+1:]
            x = [v for v in data[key] if v is not None]
            items.append([factor, key, *describe(x, len(rows), *bounds[key]), len(ix),
                          pearson(cols[j], total(rest)) if rest else None, alpha(rest)])
    matrix, counts = [], []
    for a in data:
        line, ns = [a], [a]
        for b in data:
            pairs = [(x,y) for x,y in zip(data[a], data[b]) if x is not None and y is not None]
            ns.append(len(pairs))
            line.append(pearson(*zip(*pairs)) if pairs else None)
        matrix.append(line)
        counts.append(ns)
    stats = "n missing mean sd min max skew excess_kurtosis floor_pct ceiling_pct"
    write(dest, "items", "factor item "+stats+" n_complete item_rest alpha_deleted", items)
    write(dest, "subscales", "factor k "+stats+" alpha_raw", scales)
    for name, table in [("correlations", matrix), ("pair_n", counts)]:
        with (dest/(name+".csv")).open("x", newline="", encoding="utf-8") as f:
            csv.writer(f).writerows([["variable", *data], *table])


if __name__ == "__main__":
    source = Path(sys.argv[1] if len(sys.argv)>1 else "psychometrics-demo")
    # Step 01 prints its newly created directory after "flags. ".
    run = subprocess.run([sys.executable, "python/01_data_preparation.py", str(source), "--require-ids"],
                         check=True, stdout=subprocess.PIPE, text=True)
    print(run.stdout.strip())
    output = Path(run.stdout.strip().split("flags. ", 1)[1])
    analyze(source, output)
    print("Reports:", output)
