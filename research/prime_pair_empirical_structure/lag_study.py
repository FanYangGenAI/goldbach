import math, json, statistics
from collections import defaultdict
import numpy as np

def prime_flags(L):
    p=np.ones(L+1,dtype=bool); p[:2]=False
    for q in range(2,math.isqrt(L)+1):
        if p[q]: p[q*q::q]=False
    return p

def bits(a):
    return int.from_bytes(np.packbits(a,bitorder='little').tobytes(),'little')

def run(L=100000):
    p=prime_flags(L); P=bits(p); Q=bits(p[::-1]); lags=(2,4,6,12,30,60,210,420)
    ring={}; groups=defaultdict(list); near=defaultdict(list); maxnear=(0,0)
    for N in range(4,L+1,2):
        S=P & (Q>>(L-N)); R=S.bit_count(); M=N//2
        left=S & ((1<<(M+1))-1); d=M-(left.bit_length()-1) if left else None
        count=left.bit_count(); assert 2*count-int(p[M])==R
        if N<=200:
            assert [j for j in range(2,N-1) if p[j] and p[N-j]]==[j for j in range(2,N-1) if (S>>j)&1]
        if d is not None and d>maxnear[0]: maxnear=(d,N)
        band=0 if N<=20000 else 1
        near[band].append((d,count))
        for h in lags:
            n=N-h
            if n<6: continue
            T=ring[n]; r=T.bit_count(); shared=(T&S).bit_count(); offset=((T<<(h//2))&S).bit_count()
            if h==2 and n%6==2:
                assert shared==int(p[n-3])+int(p[n-3] and p[n-1])
            if h//2%2: assert offset==0
            key=(band,h,n%6 if h==2 else -1)
            groups[key].append((shared,offset,r,R,n))
        ring[N]=S
        ring.pop(N-max(lags),None)
    out={'L':L,'max_nearest':maxnear,'bands':{},'lag_groups':[]}
    for b,v in near.items():
        out['bands'][b]={'n':len(v),'empty':sum(d is None for d,c in v),'median_nearest':statistics.median(d for d,c in v if d is not None),'mean_pairs':statistics.mean(c for d,c in v),'max_nearest':max(d for d,c in v if d is not None)}
    for (b,h,r),v in sorted(groups.items()):
        a=np.array(v,dtype=float); s,o,c,d,n=a.T
        out['lag_groups'].append(dict(band=b,lag=h,old_mod6=r,n=len(v),zero_endpoint=int(sum(s==0)),zero_offset=int(sum(o==0)),mean_endpoint=float(s.mean()),mean_offset=float(o.mean()),mean_endpoint_retention=float(np.mean(s/c)),mean_offset_retention=float(np.mean(o/c)),count_corr=float(np.corrcoef(c,d)[0,1])))
    return out
if __name__=='__main__': print(json.dumps(run(),indent=2))
