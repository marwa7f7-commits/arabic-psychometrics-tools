"""Cross-language integration checks on temporary synthetic data."""
import csv
import math
import os
from pathlib import Path
import shutil
from statistics import mean,stdev
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def write(file,rows):
    with file.open("w",newline="",encoding="utf-8-sig") as f:
        csv.writer(f).writerows(rows)


def read(file):
    with file.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.reader(f))


def compare(a,b):
    assert a[0]==b[0] and len(a)==len(b)
    for u,v in zip(a,b):
        assert len(u)==len(v)
        for x,y in zip(u,v):
            if x!=y:
                assert x and y and math.isclose(float(x),float(y),abs_tol=1e-10,rel_tol=1e-10),(x,y)


with tempfile.TemporaryDirectory() as tmp:
    base = Path(tmp)
    demo = base/"psychometrics-demo"
    demo.mkdir()
    for lang,ext in [("R","R"),("python","py")]:
        (base/lang).mkdir()
        for name in ["01_data_preparation","08_norms"]:
            shutil.copy(ROOT/lang/(name+"."+ext),base/lang)
    for name in ["demo_responses.csv","demo_codebook.csv"]:
        shutil.copy(ROOT/demo.name/name,demo)
    raw = demo/"demo_responses.csv"
    meta = demo/"strata.csv"
    rows = read(raw)

    def run(mode,minimum=30,reject=False):
        before = raw.read_bytes()
        dirs = []
        for cmd in ([sys.executable,"python/08_norms.py"],[os.environ.get("RSCRIPT","Rscript"),"R/08_norms.R"]):
            proc = subprocess.run(cmd+[demo.name,mode,str(minimum)],cwd=base,text=True,capture_output=True)
            if reject:
                assert proc.returncode!=0
            else:
                assert proc.returncode==0,proc.stderr
                dirs.append(Path(proc.stdout.split("NORMS_OUTPUT=")[1].strip()))
        assert raw.read_bytes()==before
        if reject:
            return
        result = []
        for name in ["reference","conversion","individual"]:
            a,b = [read(path/(name+".csv")) for path in dirs]
            compare(a,b)
            result.append([dict(zip(a[0],r)) for r in a[1:]])
        return result

    ref,look,ind = run("pooled")
    assert (len(ref),len(look),len(ind))==(3,63,1800)
    for f in ("F1","F2","F3"):
        z = [float(r["z"]) for r in ind if r["factor"]==f]
        assert abs(mean(z))<1e-10 and abs(stdev(z)-1)<1e-10
    assert ind[0]["raw"]=="18" and float(ind[0]["percentile_rank"])==71.5
    assert int(ind[0]["stanine"])==6
    ref,look,_ = run("group")
    assert len(ref)==6 and all(r["n"]=="300" for r in ref)
    assert any(r["support"]=="outside_observed" and not r["z"] for r in look)
    meta_rows = [[r[0],"فئة أولى" if i<200 else "فئة ثانية"] for i,r in enumerate(rows[1:])]
    write(meta,[["id","stratum"],*reversed(meta_rows)])
    ref,_,_ = run("strata")
    assert [int(r["n"]) for r in ref]==[200]*3+[400]*3
    write(meta,[["id","stratum"],*meta_rows,meta_rows[0]])
    run("strata",reject=True)
    # 2 tied minima in 25 cases -> exact 4th percentile, stanine 2.
    sample = [rows[0]]
    for i,r in enumerate(rows[1:26]):
        sample.append(r[:2]+[("1" if i<2 else "3"),"1","1","1","5"]+["3"]*5+[""]*5)
    write(raw,sample)
    ref,look,ind = run("pooled",2)
    assert [r["status"] for r in ref]==["ok","constant","insufficient_n"]
    assert look[0]["stanine"]=="2" and float(look[0]["percentile_rank"])==4
    assert look[1]["support"]=="gap" and float(look[1]["percentile_rank"])==8
    assert ind[-1]["status"]=="missing" and not ind[-1]["z"]
    assert not run("pooled",30)[1]
    write(raw,sample+[sample[-1]])
    run("pooled",reject=True)
print("Norms checks passed")
