"""Common-factor EFA. Run from repository root. See docs/ar/04_efa.md."""
from pathlib import Path
import csv
import runpy
import sys
import subprocess
import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2
from scipy.linalg import eigh

polychor = runpy.run_path("python/03_reliability.py")["polychor"]


def matrix(x, method):
    if method == "pearson":
        return np.corrcoef(x.T)
    a = np.eye(x.shape[1])
    for i in range(len(a)):
        for j in range(i):
            a[i,j] = a[j,i] = polychor(x[:,i], x[:,j])
    return a


def reduced(a):
    if not np.isfinite(a).all() or eigh(a,eigvals_only=True)[0] <= 1e-7:
        raise ValueError("Undefined or non-positive-definite matrix. Review sparse categories and redundant items.")
    return a-np.diag(1/np.diag(np.linalg.inv(a)))


def spectrum(a):
    return eigh(reduced(a),eigvals_only=True)[::-1]


def parallel(x, method, reps):
    # Independent Fisher-Yates permutations preserve each item's observed margins.
    state = 20261217
    n,p = x.shape
    null = []
    for _ in range(reps):
        y = x.copy()
        for j in range(p):
            for i in range(n-1,0,-1):
                state = state*16807 % 2147483647
                k = state*(i+1)//2147483647
                y[i,j],y[k,j] = y[k,j],y[i,j]
        null.append(spectrum(matrix(y,method)))
    return np.quantile(null,.95,axis=0)


def extract(a,m,method):
    h = reduced(a).diagonal()
    def load(u):
        v,q = eigh(a-np.diag(u))
        return q[:,::-1][:,:m]*np.sqrt(np.maximum(v[::-1][:m],0))
    if method=="paf":
        for _ in range(1000):
            l = load(1-h)
            new = (l*l).sum(1)
            if max(abs(new-h))<1e-8:
                return l
            h = new
        raise ValueError("PAF failed to converge")
    def objective(u):
        l = load(u)
        d = a-np.diag(u)-l@l.T
        return (d*d).sum()/2, -np.diag(d)
    fit = minimize(objective,1-h,jac=True,method="BFGS",options={"gtol":1e-7})
    if not fit.success and max(abs(fit.jac))>1e-6:
        raise ValueError("MINRES failed to converge")
    return load(fit.x)


def rotate(l,method):
    p,m = l.shape
    t = np.eye(m)
    if m==1:
        return l,t
    # Unnormalized varimax start.
    old = 0
    for _ in range(1000):
        z = l@t
        u,s,v = np.linalg.svd(l.T@(z**3-z*(z*z).mean(0)))
        t = u@v
        if abs(sum(s)-old)<1e-12:
            break
        old = sum(s)
    else:
        raise ValueError("Varimax did not converge")
    if method=="promax":
        z = l@t
        b = np.linalg.lstsq(z,z*abs(z)**3,rcond=None)[0]
        t = t@np.linalg.inv(b).T
        t /= np.linalg.norm(t,axis=0)
    else:
        # Direct oblimin gamma=0 (quartimin), unit-length columns of T.
        def step(t):
            inv = np.linalg.inv(t)
            z = l@inv.T
            w = (z*z).sum(1,keepdims=True)-z*z
            g = -inv.T@(z*w).T@z
            return (z*z*w).sum()/4, g-t*(t*g).sum(0)
        rate = 1.
        for _ in range(2000):
            f,g = step(t)
            if np.linalg.norm(g)<1e-7:
                break
            rate *= 2
            for _ in range(40):
                trial = t-rate*g
                trial /= np.linalg.norm(trial,axis=0)
                if np.linalg.cond(trial)<1e7 and step(trial)[0]<=f-.25*rate*(g*g).sum():
                    t = trial
                    break
                rate /= 2
            else:
                raise ValueError("Oblimin step failed")
        else:
            raise ValueError("Oblimin failed to converge")
    return l@np.linalg.inv(t).T,t.T@t


def plot(out,obs,cut):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax = plt.subplots(figsize=(8,4.5))
    ranks = np.arange(1,len(obs)+1)
    ax.plot(ranks,obs,"o-",color="#006e69",label="Observed")
    ax.plot(ranks,cut,"--",color="#bc521c",label="Permutation 95th percentile")
    ax.axhline(0,color="grey",lw=.6)
    ax.set(title="Parallel analysis | Reduced correlation matrix",xlabel="Rank",ylabel="Eigenvalue")
    ax.legend()
    fig.tight_layout()
    fig.savefig(out/"scree.png",dpi=160)
    plt.close(fig)


def main():
    opts = ["psychometrics-demo","A","polychoric","minres","oblimin","100","auto"]
    opts[:len(sys.argv)-1] = sys.argv[1:]
    src,group,method,est,rot,count,choice = opts
    reps = int(count)
    if (method not in ("pearson","polychoric") or est not in ("minres","paf")
            or rot not in ("oblimin","promax") or reps<20):
        raise ValueError("Check options in the Arabic guide")
    msg = subprocess.check_output([sys.executable,"python/01_data_preparation.py",src, "--require-ids"],text=True)
    out = Path(msg.strip().split("flags. ",1)[1])
    print(msg.strip(),flush=True)
    def read(path):
        with open(path,encoding="utf-8-sig",newline="") as f:
            return list(csv.DictReader(f))
    def save(file,labels,rows):
        with (out/(file+".csv")).open("x",newline="",encoding="utf-8") as f:
            csv.writer(f).writerows([labels,*rows])
    keys = [r["variable"].strip() for r in read(Path(src)/"demo_codebook.csv") if r["factor"].strip()]
    rows = [r for r in read(out/"scored.csv") if group=="ALL" or r.get("group")==group]
    x = np.array([[float(r[k]) for k in keys] for r in rows if all(r[k] for k in keys)]).reshape(-1,len(keys))
    n,p = x.shape
    if p<3 or n<=p or np.any(x.std(0)==0):
        raise ValueError("Check group, sample size and constant items")
    a = matrix(x,method)
    obs = spectrum(a)
    inv = np.linalg.inv(a)
    partial = -inv/np.sqrt(np.outer(inv.diagonal(),inv.diagonal()))
    r2 = (a*a).sum(0)-1
    s2 = (partial*partial).sum(0)-1
    msa = np.divide(r2,r2+s2,out=np.full(p,np.nan),where=r2+s2>1e-12)
    kmo = r2.sum()/(r2+s2).sum() if (r2+s2).sum()>1e-12 else np.nan
    pearson = np.corrcoef(x.T)
    reduced(pearson)
    stat = -(n-1-(2*p+5)/6)*np.linalg.slogdet(pearson)[1]
    df = p*(p-1)//2
    save("matrix",["item",*keys],[[k,*v] for k,v in zip(keys,a)])
    save("msa",["item","msa"],zip(keys,msa))
    cut = parallel(x,method,reps)
    keep = int(np.cumprod(obs>np.maximum(cut,0)).sum())
    m = keep if choice=="auto" else int(choice)
    save("diagnostics","group n excluded method extraction rotation reps kmo bartlett_pearson df p_value suggested requested".split(),
         [[group,n,len(rows)-n,method,est,rot,reps,kmo,stat,df,chi2.sf(stat,df),keep,m]])
    save("parallel",["rank","observed","null95"],zip(range(1,p+1),obs,cut))
    plot(out,obs,cut)
    if m==0 and choice=="auto":
        print("No factors retained")
        return
    if m<1 or (p-m)**2<p+m or m>=p:
        raise ValueError("Review factor count and model degrees of freedom")
    l = extract(a,m,est)
    h = (l*l).sum(1)
    if np.any(h>=1) or np.linalg.matrix_rank(l)<m:
        raise ValueError("Heywood or rank-deficient solution; review model")
    z,phi = rotate(l,rot)
    # Orient and sort by the first salient item for readable reports.
    zsign = np.where(z[np.argmax(abs(z),axis=0),np.arange(m)]<0,-1,1)
    order = sorted(range(m),key=lambda j: next((i for i in range(p) if abs(z[i,j])>=.30),p))
    z = (z*zsign)[:,order]
    phi = (phi*np.outer(zsign,zsign))[np.ix_(order,order)]
    names = ["E"+str(i+1) for i in range(m)]
    for file,ids,v in [("pattern",keys,z),("structure",keys,z@phi),("phi",names,phi)]:
        save(file,["label",*names],[[k,*r] for k,r in zip(ids,v)])
    save("items_efa",["item","h2","u2","salient_count","cross_loading"],
         [[k,v,1-v,int((abs(r)>=.30).sum()),int((abs(r)>=.30).sum()>=2)] for k,v,r in zip(keys,h,z)])
    save("variance",["unrotated","ss","pct_total"],[[j+1,s,100*s/p] for j,s in enumerate((l*l).sum(0))])
    print("Suggested:",keep,"Extracted:",m,"Common variance %:",100*h.mean())


if __name__=="__main__":
    main()
