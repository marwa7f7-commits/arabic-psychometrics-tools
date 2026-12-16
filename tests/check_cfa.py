"""Test both entry points in a temporary project using only synthetic rows."""
import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


with tempfile.TemporaryDirectory() as temp:
    base = Path(temp)
    for rel in ["R/01_data_preparation.R","R/05_cfa.R","python/05_cfa.py",
                "psychometrics-demo/demo_codebook.csv","psychometrics-demo/demo_responses.csv"]:
        (base/rel).parent.mkdir(exist_ok=True)
        shutil.copy(ROOT/rel,base/rel)
    raw = base/"psychometrics-demo/demo_responses.csv"
    original = raw.read_bytes()

    def run(method, python=True):
        cmd = ([sys.executable,"python/05_cfa.py"] if python else
               [os.environ.get("RSCRIPT","Rscript"),"R/05_cfa.R"])
        result = subprocess.check_output(cmd+["psychometrics-demo","B",method],cwd=base,text=True)
        return Path(result.split("CFA_OUTPUT=")[1].splitlines()[0].strip())

    for method in ("WLSMV","ML","MLR"):
        out = run(method)
        fit = read(out/"fit.csv")
        assert [r["model"] for r in fit]==["target","single"]
        assert [r["df"] for r in fit]==["87","90"]
        assert all(r["n"]=="300" and r["group"]=="B" and r["estimator"]==method for r in fit)
        assert float(fit[0]["cfi"])>float(fit[1]["cfi"])
        assert float(fit[0]["lower90"])<=float(fit[0]["rmsea"])<=float(fit[0]["upper90"])
        ld = read(out/"loadings.csv")
        assert len(ld)==15 and all(0<float(r["std"])<1 for r in ld)
        assert len(read(out/"factor_correlations.csv"))==3
        assert read(out/"modification_indices.csv")
        assert (out/"cfa.png").stat().st_size>500
        if method=="ML":
            assert len(read(out/"ml_check.csv"))==2
        if method=="WLSMV":
            assert len(read(out/"thresholds.csv"))==60
            assert abs(float(fit[0]["chisq"])-74.05815)<.05
            direct = run(method,False)
            assert read(direct/"fit.csv")==fit
            assert read(direct/"loadings.csv")==ld
    assert raw.read_bytes()==original
    rows = read(raw)
    for row in rows:
        if row["group"]=="A":
            row["item_02"]="1"
    with raw.open("w",encoding="utf-8",newline="") as f:
        w = csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    assert read(run("WLSMV")/"fit.csv")==read(direct/"fit.csv")
    next(r for r in rows if r["group"]=="B")["item_01"]=""
    with raw.open("w",encoding="utf-8",newline="") as f:
        w = csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    changed = read(run("WLSMV")/"fit.csv")[0]
    assert changed["n"]=="299" and changed["excluded"]=="1"
print("CFA checks passed")
