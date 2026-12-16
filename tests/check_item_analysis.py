"""Integration checks for both languages, using temporary synthetic inputs."""
import csv
from math import isclose
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]


def load(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.reader(f))


def check(case):
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        for lang, suffix in [("R","R"), ("python","py")]:
            (root/lang).mkdir()
            for stem in ("01_data_preparation", "02_item_analysis"):
                shutil.copy(ROOT/lang/(stem+"."+suffix), root/lang)
        demo = root/"psychometrics-demo"
        demo.mkdir()
        for name in ("demo_codebook.csv", "demo_responses.csv"):
            shutil.copy(ROOT/demo.name/name, demo)
        raw = demo/"demo_responses.csv"
        rows = load(raw)
        if case == "missing":
            rows[1][2] = ""
            rows[2][3] = "99"
            for row in rows[1:]:
                row[7] = "3"
                row[12] = ""
        elif case == "tiny":
            rows = rows[:3]
        with raw.open("w", encoding="utf-8", newline="") as f:
            csv.writer(f).writerows(rows)
        for cmd in ([sys.executable, "python/02_item_analysis.py"], ["Rscript","R/02_item_analysis.R"]):
            subprocess.run(cmd, cwd=root, check=True)
        a,b = sorted((root/"outputs").iterdir())
        for file in ("items.csv","subscales.csv","correlations.csv","pair_n.csv"):
            x,y = load(a/file),load(b/file)
            assert len(x)==len(y) and x[0]==y[0]
            for i,(u,v) in enumerate(zip(x,y)):
                assert len(u)==len(v)
                for j,(s,t) in enumerate(zip(u,v)):
                    if s != t:
                        assert isclose(float(s),float(t),abs_tol=1e-10,rel_tol=1e-10), (file,i,j,s,t)
        items = load(a/"items.csv")
        scales = load(a/"subscales.csv")
        assert len(items)==16 and len(scales)==4
        if case=="demo":
            for row, ref in zip(scales[1:], [0.798858825,0.818491862,0.796093926]):
                assert abs(float(row[-1])-ref)<1e-8
            assert abs(float(items[1][-2])-.498898528)<1e-8
        elif case=="missing":
            assert items[1][2:4]==["599","1"] and items[1][-3]=="598"
            assert items[6][-2]=="" and items[11][2]=="0"
            assert load(a/"pair_n.csv")[1][2]=="598"
            assert scales[3][2]=="0" and scales[3][-1]==""
        else:
            assert items[1][8:10]==["",""]
        assert rows==load(raw)


for case in ("demo","missing","tiny"):
    check(case)
print("All checks passed.")
