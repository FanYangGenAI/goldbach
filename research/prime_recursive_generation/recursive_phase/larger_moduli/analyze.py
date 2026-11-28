"""Reproduce first-layer scatter plots and audit the original mod-2310 matrices."""
import argparse
import hashlib
from pathlib import Path
from math import isqrt
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MODULI = (30, 210, 2310, 30030, 510510)
P = 2310
K = P // 2

def reference(upper):
    assert upper >= 4 and upper % 2 == 0
    prime = np.ones(upper + 1, dtype=bool)
    prime[:2] = False
    for r in range(2, isqrt(upper) + 1):
        if prime[r]:
            prime[r*r::r] = False
    m = np.arange(2, upper//2+1, dtype=np.int64)
    d = np.full(m.shape, -1, dtype=np.int64)
    d[prime[m]] = 0
    for parity in (0, 1):
        idx = np.flatnonzero((m%2 == 1-parity)&(d<0))
        h = 2 if parity == 0 else 1
        while idx.size:
            c = m[idx]
            assert np.all(c-h>=3), "unresolved"
            hit = prime[c-h] & prime[c+h]
            d[idx[hit]] = h
            idx = idx[~hit]
            h += 2
    assert np.all(d>=0) and np.all(prime[m-d]&prime[m+d])
    keep = d>0
    return 2*m[keep], m[keep]-d[keep]+1, d[keep]

def matrix(n, child, modulus):
    k = modulus//2
    return np.bincount((n%modulus//2)*k + child%modulus//2,
                       minlength=k*k).reshape(k,k)

def read(path, k):
    return np.fromfile(path, "<u8").reshape(k,k)

def scatter(upper, out):
    n, child, d = reference(upper)
    print("nonterminal", len(n), "max d", d.max())
    for modulus in MODULI:
        a,x = np.divmod(n,modulus)
        y = child%modulus
        np.testing.assert_array_equal(y,(x//2+1-d+(a%2)*(modulus//2))%modulus)
        print(modulus, "distinct cells", len(np.unique(x*(modulus//2)+y//2)))
        fig,ax=plt.subplots(figsize=(7.2,6.2))
        ax.scatter(x,y,s=.25,alpha=.45,linewidths=0,rasterized=True)
        ax.set(xlabel=f"x = N mod {modulus}",ylabel=f"y = M1 mod {modulus}",
               title=f"First-step phase map | modulus {modulus:,}\nAll nonterminal even N from 4 to {upper:,}",
               xlim=(0,modulus),ylim=(0,modulus))
        ax.grid(alpha=.18)
        fig.tight_layout()
        fig.savefig(out/f"first_phase_mod{modulus}_{upper}.png",dpi=200)
        plt.close(fig)

def audit(full, old, out, test=None, old_test=None):
    c=read(full,K)
    np.testing.assert_array_equal(c.reshape(11,105,11,105).sum(axis=(0,2)),read(old,105))
    if test:
        n, child, _ = reference(1000000)
        t=read(test,K)
        np.testing.assert_array_equal(t,matrix(n,child,P))
        if old_test:
            np.testing.assert_array_equal(t.reshape(11,105,11,105).sum(axis=(0,2)),read(old_test,105))
        print("independent 1e6 reference: exact match")
    x=np.arange(0,P,2)[:,None]
    y=x.T
    f=np.ones(c.shape,bool)
    for r in (3,5,7,11):
        f &= ((y-1)%r!=0)&((x-y+1)%r!=0)
    missing=np.column_stack(np.where(f&(c==0)))*2
    extra=[(2*i,2*j,int(c[i,j])) for i,j in zip(*np.where((~f)&(c>0)))]
    den=c.sum(axis=1,keepdims=True)
    prob=np.divide(100.*c,den,out=np.zeros(c.shape),where=den!=0)
    print("sha256",hashlib.sha256(Path(full).read_bytes()).hexdigest())
    print("total",int(c.sum()),"allowed",int(f.sum()),"support",np.count_nonzero(c),
          "missing",len(missing),"extra",len(extra),"max percent",prob.max())
    print("exceptions",extra)
    np.savetxt(out/"missing_cells.csv",missing,fmt="%d",delimiter=",",header="x,y",comments="")
    for limit, name in ((K,"full"),(105,"zoom")):
        fig,ax=plt.subplots(figsize=(12,10) if limit==K else (9,8))
        im=ax.imshow(prob[:limit,:limit].T,origin="lower",interpolation="nearest",
                     extent=(-1,2*limit-1,-1,2*limit-1),aspect="equal",vmin=0,vmax=prob.max())
        ax.set(xlabel="M0 mod 2310",ylabel="M1 mod 2310",
               title=f"First transition mod 2310 | {name} | nonterminal roots")
        fig.colorbar(im,ax=ax,label="Conditional frequency (%)")
        fig.tight_layout()
        fig.savefig(out/f"mod2310_{name}.png",dpi=250)
        plt.close(fig)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    sub=p.add_subparsers(dest="cmd",required=True)
    a=sub.add_parser("scatter")
    a.add_argument("--upper",type=int,default=1000000)
    a.add_argument("--out",type=Path,default=Path("."))
    a=sub.add_parser("audit")
    a.add_argument("full",type=Path)
    a.add_argument("old",type=Path)
    a.add_argument("--test",type=Path)
    a.add_argument("--old-test",type=Path)
    a.add_argument("--out",type=Path,default=Path("."))
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    if a.cmd=="scatter":
        scatter(a.upper,a.out)
    else:
        audit(a.full,a.old,a.out,a.test,a.old_test)
