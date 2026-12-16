"""Integration tests. Run from the root with Python, scipy, numpy and Rscript."""
import csv
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def check(challenge):
    with tempfile.TemporaryDirectory() as temp:
        cwd = Path(temp)
        for lang, ext in [("R","R"),("python","py")]:
            (cwd/lang).mkdir()
            for name in ("01_data_preparation","03_reliability"):
                shutil.copy(ROOT/lang/(name+"."+ext),cwd/lang)
        demo = cwd/"psychometrics-demo"
        demo.mkdir()
        for name in ("demo_codebook.csv","demo_responses.csv"):
            shutil.copy(ROOT/demo.name/name,demo)
        raw = demo/"demo_responses.csv"
        if challenge:
            rows = read(raw)
            rows[0]["item_01"] = ""
            for r in rows:
                r["item_06"] = "2"
                r["item_11"] = ""
            with raw.open("w",encoding="utf-8",newline="") as f:
                w = csv.DictWriter(f,fieldnames=rows[0].keys())
                w.writeheader()
                w.writerows(rows)
        before = raw.read_bytes()
        # Unit-variance orthogonal factors. Four unit-variance items.
        model = cwd/"fixture.csv"
        model.write_text("item,general,residual,S1,S2\na,.5,.66,.3,0\nb,.5,.66,.3,0\nc,.5,.66,0,.3\nd,.5,.66,0,.3\n")
        count = "10" if challenge else "200"
        for exe,script in [(sys.executable,"python/03_reliability.py"),("Rscript","R/03_reliability.R")]:
            subprocess.run([exe,script,demo.name,count,model.name],cwd=cwd,check=True)
        assert before == raw.read_bytes()
        a,b = sorted((cwd/"outputs").iterdir())
        for path in (a,b):
            h, = read(path/"bifactor.csv")
            assert math.isclose(float(h["omega_h"]),4/7.36)
            assert math.isclose(float(h["omega_total"]),4.72/7.36)
        u,v = [read(path/"reliability.csv") for path in (a,b)]
        assert len(u)==len(v)==15
        for x,y in zip(u,v):
            for k in x:
                if x[k]!=y[k]:
                    assert math.isclose(float(x[k]),float(y[k]),abs_tol=1e-6), (k,x,y)
        if challenge:
            assert u[0]["n"]=="599" and not u[0]["lower95"]
            assert not u[5]["estimate"] and u[10]["n"]=="0"
        else:
            for row,ref in zip(u[::5],[.798858825,.818491862,.796093926]):
                assert abs(float(row["estimate"])-ref)<1e-8
                assert float(row["lower95"])<ref<float(row["upper95"])
            assert abs(float(u[4]["estimate"])-.8214567)<1e-6


check(False)
check(True)
print("Reliability checks passed")
