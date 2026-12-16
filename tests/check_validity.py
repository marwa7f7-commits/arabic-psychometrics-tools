"""Integration tests for the synthetic CFA example. No real scores required."""
import csv
import math
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]
R = os.environ.get("RSCRIPT","Rscript")


def read(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.reader(f))


def save(path,rows):
    with path.open("w",encoding="utf-8",newline="") as f:
        csv.writer(f).writerows(rows)


def compare(x,y):
    assert len(x)==len(y) and x[0]==y[0]
    for a,b in zip(x[1:],y[1:]):
        assert len(a)==len(b)
        for s,t in zip(a,b):
            if s!=t:
                assert s and t
                assert math.isclose(float(s),float(t),rel_tol=1e-6,abs_tol=1e-7), (s,t)


with tempfile.TemporaryDirectory() as folder:
    base = Path(folder)
    for rel in ["R/01_data_preparation.R","R/05_cfa.R","R/07_validity.R",
                "python/03_reliability.py","python/07_validity.py",
                "psychometrics-demo/demo_responses.csv","psychometrics-demo/demo_codebook.csv"]:
        (base/rel).parent.mkdir(exist_ok=True)
        shutil.copy(ROOT/rel,base/rel)
    log = subprocess.check_output([R,"R/05_cfa.R"],cwd=base,text=True)
    src = Path(log.split("CFA_OUTPUT=")[-1].strip())
    before = (src/"scored.csv").read_bytes()
    # Deliberately shuffled input with one B ID absent and one variable missing.
    rng = random.Random(20261217)
    ext = [[f"S{i:03}",rng.randint(1,30),rng.gauss(0,1)] for i in range(3,601)]
    ext[1][1] = ""
    rng.shuffle(ext)
    header = ["id","first","second"]
    save(base/"external.csv",[header,*ext])
    save(base/"hypotheses.csv",[["factor","variable","direction","method"],
        ["F1","first","positive","spearman"],["F2","second","negative","pearson"]])
    commands = [[R,"R/07_validity.R"],[sys.executable,"python/07_validity.py"]]

    def run(cmd):
        return subprocess.run(cmd+[str(src),"200",str(base)],cwd=base,capture_output=True,text=True)

    results = []
    for cmd in commands:
        proc = run(cmd)
        assert proc.returncode==0,proc.stderr
        results.append(Path(proc.stdout.split("VALIDITY_OUTPUT=")[-1].strip()))
        # Reverse the external table between implementations.
        save(base/"external.csv",[header,*reversed(ext)])
    for name in ["constructs","pairs","fornell_larcker","external_tests"]:
        compare(*(read(path/(name+".csv")) for path in results))
    assert [r[4] for r in read(results[0]/"external_tests.csv")[1:]]==["298","299"]
    for row,ave,cr in zip(read(results[0]/"constructs.csv")[1:],[.454,.520,.492],[.804,.843,.827]):
        assert abs(float(row[3])-ave)<.0006 and abs(float(row[5])-cr)<.0006
    for row,ref in zip(read(results[0]/"pairs.csv")[1:],[.382,.325,.228]):
        assert row[4]=="1" and abs(float(row[-1])-ref)<.0006
        assert float(row[6])<float(row[5])<float(row[7])
    save(base/"external.csv",[header,*ext,ext[0]])
    for cmd in commands:
        proc = run(cmd)
        assert proc.returncode!=0 and ("duplicated" in proc.stderr.lower() or "anyduplicated" in proc.stderr.lower()),proc.stderr
    assert (src/"scored.csv").read_bytes()==before
print("Validity checks passed")
