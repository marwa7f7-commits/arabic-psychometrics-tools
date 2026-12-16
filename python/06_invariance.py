"""Run semTools/lavaan from Python, then audit the nested comparisons."""
import csv
from math import isclose, isfinite
import os
from pathlib import Path
import subprocess
import sys


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def audit(out):
    groups = read(out/"group_sizes.csv")
    if len(groups)<2 or any(int(g["included"])+int(g["excluded"])!=int(g["total"]) for g in groups):
        raise ValueError("Review group sizes")
    fits = {r["model"]:r for r in read(out/"fit.csv")}
    comparisons = read(out/"comparisons.csv")
    required = ["configural","metric","scalar","strict"]
    if fits["configural"]["estimator"]=="WLSMV":
        required.insert(1,"thresholds")
    edges = {(r["from"],r["to"]) for r in comparisons}
    if not set(zip(required,required[1:])).issubset(edges):
        raise ValueError("Incomplete sequence")
    for row in comparisons:
        a,b = fits[row["from"]],fits[row["to"]]
        if float(b["df"])-float(a["df"]) != float(row["df_diff"]):
            raise ValueError("Check difference degrees of freedom")
        for key in ("cfi","rmsea","srmr"):
            d = float(b[key])-float(a[key])
            if not isfinite(d) or not isclose(d,float(row["delta_"+key]),abs_tol=1e-10):
                raise ValueError("Unexpected delta for "+key)
        if row["p_diff"] and not 0<=float(row["p_diff"])<=1:
            raise ValueError("Invalid p-value")
        print(row["from"],"->",row["to"],"p =",row["p_diff"] or "unavailable")
    return comparisons


if __name__=="__main__":
    if len(sys.argv)>4:
        raise SystemExit("Usage: python python/06_invariance.py [folder] [WLSMV|MLR|ML] [stage:item]")
    try:
        run = subprocess.run([os.environ.get("RSCRIPT","Rscript"),"R/06_invariance.R",*sys.argv[1:]],
                             stdout=subprocess.PIPE,text=True,check=True)
    except FileNotFoundError:
        raise SystemExit("Install R, lavaan and semTools. Set RSCRIPT to the path of Rscript if needed.")
    except subprocess.CalledProcessError as error:
        print(error.stdout or "")
        raise SystemExit(error.returncode)
    print(run.stdout.strip())
    out = Path(run.stdout.split("MI_OUTPUT=")[-1].strip())
    audit(out)
    print((out/"warnings.txt").read_text(encoding="utf-8",errors="replace").strip())
