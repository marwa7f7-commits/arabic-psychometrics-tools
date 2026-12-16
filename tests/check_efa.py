"""Run with python tests/check_efa.py. Optional --full uses 100 permutations."""
import csv
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import numpy as np
from scipy.optimize import linear_sum_assignment

ROOT = Path(__file__).resolve().parents[1]


def table(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def numeric(folder, file):
    return np.loadtxt(folder/(file+".csv"),delimiter=",",skiprows=1,
                      usecols=range(1,len(table(folder/(file+".csv"))[0])),ndmin=2)


def compare(a,b):
    for folder in (a,b):
        d, = table(folder/"diagnostics.csv")
        assert d["n"]=="300" and d["suggested"]=="3" and d["df"]=="105"
        assert (folder/"scree.png").stat().st_size>500
        z = numeric(folder,"pattern")
        phi = numeric(folder,"phi")
        np.testing.assert_allclose(z@phi,numeric(folder,"structure"),atol=1e-7)
        np.testing.assert_allclose(phi.diagonal(),1,atol=1e-7)
        h = numeric(folder,"items_efa")[:,0]
        np.testing.assert_allclose((z@phi@z.T).diagonal(),h,atol=1e-7)
        np.testing.assert_allclose(h.sum(),numeric(folder,"variance")[:,0].sum(),atol=1e-7)
        assert np.all((h>0)&(h<1))
    for name in ("parallel","matrix","msa","items_efa","variance"):
        np.testing.assert_allclose(numeric(a,name),numeric(b,name),atol=1e-5)
    for k in ("kmo","bartlett_pearson"):
        assert abs(float(table(a/"diagnostics.csv")[0][k])-float(table(b/"diagnostics.csv")[0][k]))<1e-6
    # Align by absolute Tucker congruence, then orient each matched column.
    x,y = (numeric(folder,"pattern") for folder in (a,b))
    c = (x/np.linalg.norm(x,axis=0)).T@(y/np.linalg.norm(y,axis=0))
    i,j = linear_sum_assignment(-abs(c))
    sign = np.sign(c[i,j])
    for key in ("pattern","structure"):
        np.testing.assert_allclose(numeric(a,key),numeric(b,key)[:,j]*sign,atol=1e-5)
    np.testing.assert_allclose(numeric(a,"phi"),numeric(b,"phi")[np.ix_(j,j)]*np.outer(sign,sign),atol=1e-5)


def run(method,est,rot):
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        for lang,suffix in (("R","R"),("python","py")):
            (root/lang).mkdir()
            for stem in ("01_data_preparation","03_reliability","04_efa"):
                shutil.copy(ROOT/lang/(stem+"."+suffix),root/lang)
        demo = root/"psychometrics-demo"
        demo.mkdir()
        for name in ("demo_codebook.csv","demo_responses.csv"):
            shutil.copy(ROOT/demo.name/name,demo)
        reps = "100" if "--full" in sys.argv else "20"
        for cmd in ([sys.executable,"python/04_efa.py"],["Rscript","R/04_efa.R"]):
            subprocess.run(cmd+[demo.name,"A",method,est,rot,reps],cwd=root,check=True)
        compare(*sorted((root/"outputs").iterdir()))


if __name__=="__main__":
    run("pearson","paf","promax")
    run("polychoric","minres","oblimin")
    print("EFA checks passed")
