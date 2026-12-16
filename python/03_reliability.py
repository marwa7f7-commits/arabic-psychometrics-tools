"""Run from the repository root. Requires numpy and scipy."""
import csv
from pathlib import Path
import subprocess
import sys
import numpy as np
from scipy.optimize import minimize_scalar, least_squares
from scipy.special import ndtri

NODES, WEIGHTS = np.polynomial.legendre.leggauss(48)
METRICS = ["alpha_raw", "alpha_standardized", "omega_total", "sem_alpha", "alpha_ordinal"]


def alpha(s):
    k = len(s)
    if k < 2 or s.sum() <= 1e-10:
        return np.nan
    return k/(k-1)*(1-np.trace(s)/s.sum())


def polychor(x, y):
    """Two-stage likelihood. Integrate the bivariate density over correlation."""
    _, a = np.unique(x, return_inverse=True)
    _, b = np.unique(y, return_inverse=True)
    counts = np.zeros((a.max()+1, b.max()+1))
    np.add.at(counts, (a,b), 1)
    if min(counts.shape) < 2 or max(counts.shape) > 10:
        return np.nan
    p = counts.sum(1).cumsum()[:-1]/len(x)
    q = counts.sum(0).cumsum()[:-1]/len(x)
    h, k = np.meshgrid(ndtri(p), ndtri(q), indexing="ij")
    d, e = (h*h+k*k).reshape(-1,1), (h*k).reshape(-1,1)

    def loss(rho):
        t = rho*(NODES+1)/2
        u = 1-t*t
        cdf = np.outer(np.r_[0,p,1], np.r_[0,q,1])
        integral = np.exp((t*e-d/2)/u) @ (WEIGHTS/np.sqrt(u))
        cdf[1:-1,1:-1] += rho/(4*np.pi)*integral.reshape(h.shape)
        cells = np.diff(np.diff(cdf, axis=0), axis=1)
        return -(counts*np.log(np.maximum(cells,1e-300))).sum()

    opt = minimize_scalar(loss, bounds=(-.995,.995), method="bounded", options={"xatol":1e-8})
    return opt.x if opt.success and abs(opt.x)<.99499 else np.nan


def ordinal(x):
    r = np.eye(x.shape[1])
    for i in range(len(r)):
        for j in range(i):
            r[i,j] = r[j,i] = polychor(x[:,i], x[:,j])
    if np.isfinite(r).all() and np.linalg.eigvalsh(r)[0] > 1e-8:
        return alpha(r)
    return np.nan


def coefficients(x, ordered=True):
    values = np.full(5,np.nan)
    n,k = x.shape
    if n<2 or k<2:
        return values, "insufficient", np.nan
    s = np.cov(x, rowvar=False)
    sd = np.sqrt(s.diagonal())
    if not sd.all():
        return values, "constant_item", np.nan
    r = s/np.outer(sd,sd)
    values[:2] = alpha(s), alpha(r)
    if 0 <= values[0] <= 1:
        values[3] = np.sqrt(s.sum()*(1-values[0]))
    if ordered:
        values[4] = ordinal(x)
    if k<3 or n<=k or np.linalg.eigvalsh(r)[0]<=1e-8:
        return values, "insufficient_or_singular", np.nan
    i,j = np.triu_indices(k,1)
    fit = least_squares(lambda l: l[i]*l[j]-r[i,j], np.full(k,.6),
                        ftol=1e-11, xtol=1e-11, gtol=1e-11, max_nfev=200)
    l = fit.x
    rms = np.sqrt(np.mean(fit.fun**2))
    if not fit.success or np.any(l<=0) or np.any(l>=1) or np.linalg.matrix_rank(fit.jac)<k:
        return values, "inadmissible", rms
    common = (l@sd)**2
    values[2] = common/(common+np.sum(sd**2*(1-l**2)))
    return values, "review_fit", rms


def resamples(x, count):
    # Identical Park-Miller stream in R and Python.
    state = 20261217
    for _ in range(count):
        idx = []
        for _ in range(len(x)):
            state = (16807*state)%2147483647
            idx.append(state*len(x)//2147483647)
        yield x[idx]


def hierarchy(path):
    """Optional externally validated orthogonal bifactor model, unit factor variances."""
    with path.open(encoding="utf-8-sig") as f:
        reader = csv.reader(f)
        names, *rows = reader
    if (names[:3]!=["item","general","residual"] or len(names)<4 or len(rows)<3 or
            len(set(r[0] for r in rows))!=len(rows) or any(len(r)!=len(names) for r in rows)):
        raise ValueError("Invalid bifactor file")
    z = np.array([r[1:] for r in rows],float)
    if not np.isfinite(z).all() or np.any(z[:,1]<=0):
        raise ValueError("Check bifactor input")
    g = z[:,0].sum()**2
    c = g+(z[:,2:].sum(0)**2).sum()
    return g/(c+z[:,1].sum()), c/(c+z[:,1].sum())


def main():
    src = Path(sys.argv[1] if len(sys.argv)>1 else "psychometrics-demo")
    b = int(sys.argv[2]) if len(sys.argv)>2 else 1000
    if b<1:
        raise ValueError("Bootstrap count must be positive")
    run = subprocess.check_output([sys.executable,"python/01_data_preparation.py",str(src), "--require-ids"],text=True)
    print(run.strip())
    out = Path(run.strip().split("flags. ",1)[1])
    groups = {}
    with (src/"demo_codebook.csv").open(encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            if row["factor"].strip():
                groups.setdefault(row["factor"].strip(),[]).append(row["variable"].strip())
    with (out/"scored.csv").open(encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    with (out/"reliability.csv").open("x",newline="",encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow("factor k n excluded metric estimate lower95 upper95 valid_B requested_B status omega_rms".split())
        for factor, keys in groups.items():
            x = np.array([[float(r[k]) for k in keys] for r in rows if all(r[k] for k in keys)]).reshape(-1,len(keys))
            est,status,rms = coefficients(x)
            boot = np.array([coefficients(y,False)[0] for y in resamples(x,b)]) if len(x)>1 else np.full((b,5),np.nan)
            for i,m in enumerate(METRICS):
                valid = boot[np.isfinite(boot[:,i]),i]
                flag = status if i==2 else "ok"
                if not np.isfinite(est[i]):
                    flag = status if i==2 else "undefined"
                elif i==4:
                    flag = "latent_point_only"
                elif i<2 and est[i]<0:
                    flag = "negative_alpha"
                ci = ["",""]
                if i!=4 and np.isfinite(est[i]):
                    if b>=200 and len(valid)>=.95*b:
                        ci = np.quantile(valid,[.025,.975])
                    else:
                        flag += "_ci_unavailable"
                w.writerow([factor,len(keys),len(x),len(rows)-len(x),m,
                            est[i] if np.isfinite(est[i]) else "",*ci,len(valid),b if i!=4 else 0,
                            flag,rms if i==2 and np.isfinite(rms) else ""])
    if len(sys.argv)>3:
        h,t = hierarchy(Path(sys.argv[3]))
        (out/"bifactor.csv").write_text(f"omega_h,omega_total\n{h},{t}\n", encoding="utf-8")


if __name__=="__main__":
    main()
