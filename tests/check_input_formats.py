"""Regression tests: alternate item numerals, exact fractions, duplicate and missing IDs."""
from pathlib import Path
import csv
import os
import shutil
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parents[1]


def read(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.reader(f))


def write(rows):
    with data.open("w",encoding="utf-8",newline="") as f:
        csv.writer(f).writerows(rows)


def run(language,step,fail=False):
    cmd = [os.environ.get("RSCRIPT","Rscript"),"R/"+step+".R"] if language=="R" else [sys.executable,"python/"+step+".py"]
    proc = subprocess.run(cmd,cwd=work,capture_output=True,text=True)
    if fail:
        assert proc.returncode!=0 and "missing or duplicate IDs" in proc.stderr,proc.stderr
        return
    assert proc.returncode==0,proc.stderr
    dest = work/Path(proc.stdout.split("flags. ")[1].splitlines()[0].strip())
    return read(dest/"scored.csv"),read(dest/"issues.csv")


with tempfile.TemporaryDirectory() as tmp:
    work = Path(tmp)
    for lang in ("R","python"):
        shutil.copytree(root/lang,work/lang)
    demo = work/"psychometrics-demo"
    demo.mkdir()
    data = demo/"demo_responses.csv"
    for name in ["demo_codebook.csv",data.name]:
        shutil.copy(root/demo.name/name,demo)
    rows = read(data)
    rows[1][0] = "٠٠١"
    write(rows)
    reference,_ = run("python","01_data_preparation")
    for r in rows[1:]:
        r[2] = r[2].translate(str.maketrans("12345","١٢٣٤٥"))
        r[6] = r[6].translate(str.maketrans("12345","۱۲۳۴۵"))+"٫۰"
        r[7] += ".00"
    write(rows)
    for lang in ["R","python"]:
        scored,issues = run(lang,"01_data_preparation")
        assert scored==reference and len(issues)==1
        assert scored[1][0]=="٠٠١"
    rows[1][2]="٣٫٥"
    write(rows)
    for lang in ["R","python"]:
        scored,issues = run(lang,"01_data_preparation")
        assert scored[1][2]=="" and issues[1]==["1","item_01","invalid"]
    for ident in ["",rows[2][0]]:
        rows[1][0]=ident
        write(rows)
        for lang in ["R","python"]:
            for step in ["02_item_analysis","03_reliability","04_efa"]:
                run(lang,step,fail=True)
print("Input format checks passed")
