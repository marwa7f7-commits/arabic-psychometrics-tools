"""Validity diagnostics from unedited step 05 reports. Run from the repository root."""
import csv
from pathlib import Path
import os
import runpy
import subprocess
import sys
import tempfile
import warnings

import numpy as np
from scipy.stats import pearsonr, spearmanr, rankdata


def read(folder, name):
    with (folder/(name+".csv")).open(encoding="utf-8-sig",newline="") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames or len(set(reader.fieldnames))!=len(reader.fieldnames):
            raise ValueError("Invalid headers in "+name)
        return list(reader)


def interval(x, reps, fun):
    state = 20261217
    samples = []
    for _ in range(reps):
        idx = []
        for _ in range(len(x)):
            state = 16807*state % 2147483647
            idx.append(state*len(x)//2147483647)
        with np.errstate(invalid="ignore",divide="ignore"):
            samples.append(fun(x[idx]))
    result = []
    for col in np.array(samples).T:
        usable = col[np.isfinite(col)]
        bounds = np.quantile(usable,[.025,.975]) if len(usable)>=.95*reps else ["",""]
        result.append([*bounds,len(usable),reps])
    return result


def external(folder, ids, totals, reps):
    raw = read(folder,"external")
    ext = {r["id"]:r for r in raw}
    hyp = read(folder,"hypotheses")
    if not hyp or not ext or "" in ext or len(ext)!=len(raw):
        raise ValueError("Missing or duplicated external IDs or empty hypotheses")
    rows = []
    for h in hyp:
        f,v,d,m = [h[k] for k in ("factor","variable","direction","method")]
        if d not in ("positive","negative") or m not in ("pearson","spearman") or v=="id":
            raise ValueError("Check direction, method or variable")
        y = [ext[i][v] if i in ext else "" for i in ids]
        a = np.array([(s,float(t)) for s,t in zip(totals[f],y) if t not in ("","NA")])
        if len(a)<4 or not np.isfinite(a).all() or np.any(a.std(0)==0):
            raise ValueError("Insufficient pairs or invalid/constant scores")
        r,p = (pearsonr if m=="pearson" else spearmanr)(a[:,0],a[:,1])
        def corr(z):
            if m=="spearman":
                z = rankdata(z,axis=0)
            return [np.corrcoef(z.T)[0,1]]
        ci, = interval(a,reps,corr)
        rows.append([f,v,d,m,len(a),len(ids)-len(a),r,*ci,p])
    order = np.argsort([row[-1] for row in rows])
    adjusted = 0
    for i,j in enumerate(order):
        row = rows[j]
        adjusted = max(adjusted,min(1,(len(rows)-i)*row[-1]))
        row.extend([adjusted,int(row[6]>0 if row[2]=="positive" else row[6]<0)])
    return rows


def run(src, reps=1000, folder=None):
    if reps<200:
        raise ValueError("Use at least 200 bootstrap resamples")
    fit = read(src,"fit")[0]
    ld = read(src,"loadings")
    phi_rows = read(src,"factor_correlations")
    keys = [r["item"] for r in ld]
    names = list(dict.fromkeys(r["factor"] for r in ld))
    groups = [[j for j,r in enumerate(ld) if r["factor"]==f] for f in names]
    if (fit["model"]!="target" or len(names)<2 or min(map(len,groups))<3 or
            len(keys)!=len(set(keys)) or [r["factor"] for r in phi_rows]!=names):
        raise ValueError("Expected a step 05 simple-structure model with at least two factors")
    phi = np.array([[float(r[f]) for f in names] for r in phi_rows])
    if not np.allclose(phi,phi.T) or not np.allclose(phi.diagonal(),1):
        raise ValueError("Invalid latent correlation matrix")
    rows = [r for r in read(src,"scored") if (fit["group"]=="ALL" or r["group"]==fit["group"])
            and all(r[k] for k in keys)]
    ids = [r["id"] for r in rows]
    x = np.array([[float(r[k]) for k in keys] for r in rows])
    if len(x)!=int(fit["n"]) or "" in ids or len(set(ids))!=len(ids) or not np.isfinite(x).all():
        raise ValueError("Review input data, identifiers and group")
    constructs = []
    for name,g in zip(names,groups):
        l = np.array([float(ld[j]["std"]) for j in g])
        if not np.all(abs(l)<1):
            raise ValueError("Invalid loading")
        ave = np.mean(l*l)
        cr = l.sum()**2/(l.sum()**2+sum(1-l*l))
        constructs.append([name,len(x),fit["estimator"],ave,np.sqrt(ave),cr,
                           str(bool(l.min()<0<l.max())).upper()])
    pairs = list(zip(*np.triu_indices(len(names),1)))
    within = [tuple(np.array(g)[i] for i in np.triu_indices(len(g),1)) for g in groups]
    cross = [np.ix_(groups[i],groups[j]) for i,j in pairs]
    def htmt(r):
        r = abs(r)
        w = [r[k].mean() for k in within]
        den = [np.sqrt(w[i]*w[j]) for i,j in pairs]
        return [r[k].mean()/d if d>1e-12 else np.nan for k,d in zip(cross,den)]
    point = htmt(np.corrcoef(x.T))
    ci = interval(x,reps,lambda z: htmt(np.corrcoef(z.T)))
    ordinal = [""]*len(pairs)
    if fit["estimator"]=="WLSMV":
        polychor = runpy.run_path("python/03_reliability.py")["polychor"]
        mat = np.eye(len(keys))
        for i,j in zip(*np.triu_indices(len(keys),1)):
            mat[i,j] = mat[j,i] = polychor(x[:,i],x[:,j])
        if np.isfinite(mat).all() and np.linalg.eigvalsh(mat).min()>1e-8:
            ordinal = htmt(mat)
        else:
            warnings.warn("Ordinal HTMT unavailable. Check categories and correlations.")
    comparisons = []
    for k,(i,j) in enumerate(pairs):
        shared = phi[i,j]**2
        passed = int(min(constructs[i][3],constructs[j][3])>shared)
        if not np.isfinite(point[k]):
            ci[k][:2] = ["",""]
        comparisons.append([names[i],names[j],phi[i,j],shared,passed,point[k],*ci[k],ordinal[k]])
    fl = phi.copy()
    np.fill_diagonal(fl,[c[4] for c in constructs])
    totals = {f:x[:,g].sum(1) for f,g in zip(names,groups)}
    tests = external(folder,ids,totals,reps) if folder else []
    Path("outputs").mkdir(exist_ok=True)
    out = Path(tempfile.mkdtemp(prefix="validity_python_",dir="outputs"))
    def save(name,columns,values):
        with (out/(name+".csv")).open("x",newline="",encoding="utf-8") as f:
            writer = csv.writer(f)
            writer.writerow(columns)
            for row in values:
                writer.writerow(["" if isinstance(v,float) and not np.isfinite(v) else v for v in row])
    save("constructs","factor n estimator ave sqrt_ave cr_std mixed_sign".split(),constructs)
    save("pairs","first second latent_r shared fl_both htmt_pearson lower95 upper95 valid_B requested_B htmt_polychoric".split(),comparisons)
    save("fornell_larcker",["factor",*names],[[k,*r] for k,r in zip(names,fl)])
    if tests:
        save("external_tests","factor variable direction method n unmatched_or_missing r lower95 upper95 valid_B requested_B p_two p_holm direction_match".split(),tests)
    notes = (src/"warnings.txt").read_text(encoding="utf-8",errors="replace")
    (out/"source.txt").write_text(f"CFA {src}\nGroup {fit['group']}\nSeed 20261217\n{notes}",encoding="utf-8")
    print("VALIDITY_OUTPUT="+str(out))


if __name__=="__main__":
    if len(sys.argv)>4:
        raise SystemExit("Usage: python python/07_validity.py [CFA folder] [resamples] [external folder]")
    if len(sys.argv)==1:
        log = subprocess.check_output([os.environ.get("RSCRIPT","Rscript"),"R/05_cfa.R"],text=True)
        src = Path(log.split("CFA_OUTPUT=")[-1].strip())
    else:
        src = Path(sys.argv[1])
    run(src,int(sys.argv[2]) if len(sys.argv)>2 else 1000,Path(sys.argv[3]) if len(sys.argv)>3 else None)
