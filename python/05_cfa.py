"""CFA frontend to lavaan. ML also receives an independent SciPy check."""
import csv
import os
from pathlib import Path
import subprocess
import sys


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def ml_check(out, group):
    import numpy as np
    from scipy.optimize import minimize

    load = read(out/"loadings.csv")
    keys = [r["item"] for r in load]
    membership = [r["factor"] for r in load]
    rows = [r for r in read(out/"scored.csv") if (group=="ALL" or r.get("group")==group)
            and all(r[k] for k in keys)]
    x = np.array([[float(r[k]) for k in keys] for r in rows])
    n,p = x.shape
    sample = np.corrcoef(x.T)
    logdet = np.linalg.slogdet(sample)[1]
    checks = []
    for row in read(out/"fit.csv"):
        groups = membership if row["model"]=="target" else ["single"]*p
        factors = list(dict.fromkeys(groups))
        ix = [factors.index(f) for f in groups]
        m = len(factors)
        lower = np.tril_indices(m,-1)

        def unpack(v):
            # Unit-length Cholesky rows ensure a positive definite factor correlation.
            t = np.eye(m)
            t[lower] = v[2*p:]
            t /= np.linalg.norm(t,axis=1,keepdims=True)
            pattern = np.eye(m)[ix]*v[:p,None]
            cov = pattern@t@t.T@pattern.T + np.diag(np.exp(v[p:2*p]))
            return cov, v[:p]/np.sqrt(cov.diagonal())

        def discrepancy(v):
            cov,_ = unpack(v)
            return np.linalg.slogdet(cov)[1]+np.trace(np.linalg.solve(cov,sample))-logdet-p

        start = np.r_[np.full(p,.65),np.full(p,np.log(.58)),np.full(len(lower[0]),.25)]
        res = minimize(discrepancy,start,method="L-BFGS-B",
                       bounds=[(-4,4)]*p+[(-14,4)]*p+[(-20,20)]*len(lower[0]),
                       options={"ftol":1e-14,"gtol":1e-7,"maxiter":1000})
        if not res.success:
            raise RuntimeError("Independent ML check did not converge")
        gap = abs(n*res.fun-float(row["chisq"]))
        loading_gap = ""
        if row["model"]=="target":
            _,z = unpack(res.x)
            expected = np.array([float(a["std"]) for a in load])
            for j in range(m):
                mask = np.array(ix)==j
                if z[mask]@expected[mask]<0:
                    z[mask] *= -1
            loading_gap = max(abs(z-expected))
        checks.append([row["model"],n*res.fun,gap,loading_gap])
    with (out/"ml_check.csv").open("w",encoding="utf-8",newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["model","scipy_chisq","chisq_gap","max_loading_gap"])
        writer.writerows(checks)
    if any(d>1e-4 or (s!="" and s>1e-4) for _,_,d,s in checks):
        raise RuntimeError("ML discrepancy: inspect ml_check.csv before interpretation")


def main():
    args = ["psychometrics-demo","B","WLSMV"]
    if len(sys.argv)>4:
        raise SystemExit("Usage: python python/05_cfa.py [folder] [group] [WLSMV|MLR|ML]")
    args[:len(sys.argv)-1] = sys.argv[1:]
    try:
        result = subprocess.run([os.environ.get("RSCRIPT","Rscript"),"R/05_cfa.R",*args],
                                stdout=subprocess.PIPE,text=True,check=True)
    except FileNotFoundError:
        raise SystemExit("Install R and lavaan. Add Rscript to PATH or set RSCRIPT to its full path.")
    print(result.stdout.strip())
    if args[2].upper()=="ML":
        out = Path(result.stdout.split("CFA_OUTPUT=")[-1].strip())
        ml_check(out,args[1])
        print("Independent SciPy ML check passed")


if __name__=="__main__":
    main()
