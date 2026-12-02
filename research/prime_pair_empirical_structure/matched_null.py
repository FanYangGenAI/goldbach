import numpy as np
import json

def run():
    L=300420
    p=np.ones(L+1,dtype=bool);p[:2]=False
    for q in range(2,int(L**.5)+1):
        if p[q]:p[q*q::q]=False
    out=[]
    for W in (210,2310):
        for h in (12,60,420):
            for lo,hi in ((20000,100000),(200000,300000)):
                obs=exp=0.; zeros=0; ratios=[]
                for N in range(lo,hi,202):
                    M=N//2;t=h//2;d=np.arange(M%2==0,M-1,2,dtype=np.int64)
                    a=p[M-d]&p[M+d];b=p[M+t-d]&p[M+t+d]
                    k=(d*10//M)*W+d%W
                    c=np.bincount(k,minlength=10*W)
                    x=np.bincount(k,weights=a,minlength=10*W)
                    y=np.bincount(k,weights=b,minlength=10*W)
                    e=np.sum(x*y/np.maximum(c,1));o=np.count_nonzero(a&b)
                    obs+=o;exp+=e;zeros+=o==0;ratios.append(o/e if e else 0)
                out.append(dict(W=W,h=h,lo=lo,hi=hi,n=len(ratios),observed=obs,expected=exp,ratio=obs/exp,zero=int(zeros)))
    return out
if __name__=='__main__':print(json.dumps(run(),indent=2))
