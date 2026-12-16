"""Check the demo and a deliberately perturbed item, without changing project data."""
import csv
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def check(method, changed=False):
    with TemporaryDirectory() as temp:
        work = Path(temp)
        for name in ["R/01_data_preparation.R","R/06_invariance.R","python/06_invariance.py",
                     "psychometrics-demo/demo_codebook.csv","psychometrics-demo/demo_responses.csv"]:
            (work/name).parent.mkdir(exist_ok=True)
            shutil.copy(ROOT/name,work/name)
        raw = work/"psychometrics-demo/demo_responses.csv"
        release = "none"
        if changed:
            records = read(raw)
            block = [r for r in records if r["group"]=="B"][:225]
            values = [r["item_01"] for r in block]
            for i,r in enumerate(block):
                r["item_01"] = values[(i+17)%len(values)]
            with raw.open("w",encoding="utf-8",newline="") as f:
                writer = csv.DictWriter(f,fieldnames=records[0].keys())
                writer.writeheader()
                writer.writerows(records)
            release = "metric:item_01"
        before = raw.read_bytes()
        subprocess.run([sys.executable,"python/06_invariance.py","psychometrics-demo",method,release],
                       cwd=work,check=True)
        assert before==raw.read_bytes()
        out, = (work/"outputs").iterdir()
        groups = read(out/"group_sizes.csv")
        assert [r["included"] for r in groups]==["300","300"]
        fit = read(out/"fit.csv")
        tests = {(r["from"],r["to"]):r for r in read(out/"comparisons.csv")}
        if method=="WLSMV":
            assert [int(float(r["df"])) for r in fit[:5]]==[174,204,216,228,243]
            assert all(r["difference_test"]=="satorra.2000" for r in tests.values())
            full = tests["thresholds","metric"]
            if changed:
                assert float(full["p_diff"])<.001
                partial = tests["thresholds","partial_metric"]
                assert float(partial["p_diff"])>.05
                assert float(tests["partial_metric","metric"]["df_diff"])==1
            else:
                assert len(tests)==4 and abs(float(full["p_diff"])-.5817)<.01
        else:
            assert len(fit)==4 and len(tests)==3
            expected = "standard" if method=="ML" else "satorra.bentler.2001"
            assert all(r["difference_test"]==expected for r in tests.values())


if __name__=="__main__":
    for name in ["ML","MLR","WLSMV"]:
        check(name)
    check("WLSMV",True)
    print("Invariance checks passed")
