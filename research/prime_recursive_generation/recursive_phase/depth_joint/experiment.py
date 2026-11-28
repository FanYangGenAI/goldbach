"""Exact finite enumeration; NumPy and Matplotlib. Run: python experiment.py --out results."""
import argparse
import csv
import json
from math import isqrt
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

UPPER = 1_000_000
P = 2310
SEED = 20261128

def operator(upper):
    assert upper >= 4 and upper % 2 == 0
    prime = np.ones(upper+1, dtype=bool)
    prime[:2] = False
    for r in range(2, isqrt(upper)+1):
        if prime[r]:
            prime[r*r::r] = False
    m = np.arange(2, upper//2+1, dtype=np.int64)
    d = np.full(len(m), -1, dtype=np.int64)
    d[prime[m]] = 0
    for parity in (0, 1):
        idx = np.flatnonzero((m%2 == 1-parity)&(d<0))
        h = 2 if parity == 0 else 1
        while idx.size:
            c = m[idx]
            assert np.all(c-h>=3), "unresolved"
            hit = prime[c-h]&prime[c+h]
            d[idx[hit]] = h
            idx = idx[~hit]
            h += 2
    assert np.all(d>=0) and np.all(prime[m-d]&prime[m+d])
    T = np.zeros(upper//2+1, dtype=np.int64)
    T[m] = np.where(d==0,0,m-d+1)
    assert np.all((T[m]==0)|((T[m]%2==0)&(T[m]<=m)))
    return T

def phase(x,y,P):
    k=P//2
    C=np.bincount((x%P//2)*k+y%P//2,minlength=k*k).reshape(k,k)
    den=C.sum(axis=1,keepdims=True)
    H=np.divide(100.*C,den,out=np.zeros(C.shape),where=den!=0)
    return C,H

def plot(H,P,cap,title,xlabel,ylabel,out):
    fig,ax=plt.subplots(figsize=(8,7))
    im=ax.imshow(H.T,origin="lower",interpolation="nearest",
                 extent=(-1,P-1,-1,P-1),aspect="equal",vmin=0,vmax=cap)
    ax.set(title=title,xlabel=xlabel,ylabel=ylabel)
    fig.colorbar(im,ax=ax,label="Conditional frequency (%)",extend="max")
    fig.tight_layout();fig.savefig(out,dpi=220);plt.close(fig)

def joint(tails):
    states,counts=np.unique(tails[:,12:15],axis=0,return_counts=True)
    rng=np.random.default_rng(SEED)
    ids=rng.permutation(len(tails))
    cut=int(.8*len(ids))
    train,test=tails[ids[:cut]],tails[ids[cut:]]
    def freq(a):
        return np.array([np.all(a[:,12:15]==s,axis=1).sum() for s in states])
    tr,te=freq(train),freq(test)
    pr,pt=tr/len(train),te/len(test)
    a,b=tails[tails[:,0]<=750000],tails[tails[:,0]>750000]
    def coverage(train,test,cols):
        known={tuple(v) for v in train[:,cols]}
        return float(np.mean([tuple(v) in known for v in test[:,cols]]))
    xy=np.unique(tails[:,13:15],axis=0)
    x,y=xy.T
    coef=np.polyfit(x,y,1)
    loo=[float(np.polyval(np.polyfit(np.delete(x,i),np.delete(y,i),1),x[i]))
         for i in range(len(x))]
    return dict(paths=states.tolist(),counts=counts.tolist(),
                root_min=int(tails[:,0].min()),root_max=int(tails[:,0].max()),
                seed=SEED,train_size=len(train),test_size=len(test),
                train_counts=tr.tolist(),test_counts=te.tolist(),
                train_prob=pr.tolist(),test_prob=pt.tolist(),
                total_variation=float(np.abs(pr-pt).sum()/2),
                ordered_train_counts=freq(a).tolist(),ordered_test_counts=freq(b).tolist(),
                random_lookup_coverage=[coverage(train,test,c) for c in ([13],[12,13])],
                ordered_lookup_coverage=[coverage(a,b,c) for c in ([13],[12,13])],
                linear_coef=coef.tolist(),leave_one_state_out_predictions=loo)

def run(out):
    out.mkdir(parents=True,exist_ok=True)
    T=operator(UPPER)
    cur=np.arange(4,UPPER+1,2,dtype=np.int64)
    hist=[cur]
    counts=[]; heat=[]; matrices=[]
    while True:
        nxt=T[cur//2]
        ok=nxt>0
        if not ok.any(): break
        x,y=cur[ok],nxt[ok]
        C,H=phase(x,y,P)
        counts.append([len(counts),int(ok.sum()),int(np.count_nonzero(C)),
                       int(np.count_nonzero(C.sum(axis=1))),int(x.max()),int(y.max())])
        heat.append(H);matrices.append(C)
        hist.append(nxt);cur=nxt
    assert len(counts)==14
    cap=float(np.quantile(np.concatenate([h[h>0] for h in heat]),.98))
    for k,H in enumerate(heat):
        plot(H,P,cap,f"M{k} to M{k+1} | {counts[k][1]:,} transitions",
             f"M{k} mod {P}",f"M{k+1} mod {P}",out/f"transition_{k:02}.png")
    cap2=float(np.quantile(np.concatenate([h[h>0] for h in heat[:2]]),.98))
    for k in (0,1):
        plot(heat[k],P,cap2,f"Layer {k+1} | common early-layer scale",
             f"M{k} mod {P}",f"M{k+1} mod {P}",out/f"compare_{k}.png")
    M=np.array(hist).T
    assert np.all(T[M[:,-1]//2]==0)
    tails=M[M[:,-1]>0]
    assert len(tails)==27780
    np.save(out/"longest_chains.npy",tails)
    np.savez_compressed(out/"phase_counts.npz",counts=np.array(matrices))
    with (out/"layers.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["k","transitions","occupied_cells","occupied_x","max_current","max_next"]);w.writerows(counts)
    result=joint(tails)
    result.update(upper=UPPER,modulus=P,common_color_cap=cap,early_color_cap=cap2,
                  layer_counts=counts)
    # Earlier second-step moduli: exact 210 and 2310, binned density at 30030.
    ok=M[:,2]>0
    x,y=M[ok,1],M[ok,2]
    for p in (210,2310):
        _,H=phase(x,y,p)
        plot(H,p,float(np.quantile(H[H>0],.98)),f"Second step | P={p}",
             f"M1 mod {p}",f"M2 mod {p}",out/f"second_{p}.png")
    H,_,_=np.histogram2d(x%30030,y%30030,bins=900,range=[[0,30030],[0,30030]])
    fig,ax=plt.subplots(figsize=(8,7))
    im=ax.imshow(H.T,origin="lower",extent=(0,30030,0,30030),interpolation="nearest")
    ax.set(xlabel="M1 mod 30030",ylabel="M2 mod 30030",title="Second step | binned density")
    fig.colorbar(im,ax=ax,label="Count per bin");fig.tight_layout()
    fig.savefig(out/"second_30030.png",dpi=220);plt.close(fig)
    (out/"joint.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--out",type=Path,default=Path("results"))
    run(parser.parse_args().out)
