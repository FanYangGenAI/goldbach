def run(limit=20000, keep_sets=False):
    import math, statistics as st
    from collections import Counter
    p=bytearray([1])*(limit+1)
    p[0:2]=b'\0\0'
    for k in range(2,math.isqrt(limit)+1):
        if p[k]:
            p[k*k::k]=b'\0'*((limit-k*k)//k+1)
    def trial(n):
        return n>=2 and all(n%i for i in range(2,math.isqrt(n)+1))
    prev=None
    records=[]
    moves=[]
    supports={}
    for N in range(4,limit+1,2):
        M=N//2
        D={M-a for a in range(2,M+1) if p[a] and p[N-a]}
        if N<=200:
            assert D=={M-a for a in range(2,M+1) if trial(a) and trial(N-a)}
        L={M-d for d in D}; R={M+d for d in D}
        ds=sorted(D)
        if keep_sets: supports[N]=ds
        records.append((N,len(D),min(D,default=None),max(D,default=None),max((b-a for a,b in zip(ds,ds[1:])),default=0)))
        if prev is not None:
            oldD,oldL,oldR=prev
            assert N==6 or not (oldD&D)
            l=len(oldL&L); r=len(oldR&R)
            assert l==sum((d+1 in D) for d in oldD)
            assert r==sum((d-1 in D) for d in oldD)
            if N>=10 and N%6==4:
                assert len((oldL|oldR)&(L|R))==int(p[N-5])+int(p[N-5] and p[N-3])
            moves.append((N,len(D)-len(oldD),len(oldD&D),l,r,len((oldL|oldR)&(L|R))))
        prev=D,L,R
    return records,moves,supports
if __name__=='__main__':
    import json
    import sys
    records,moves,supports=run(keep_sets='--full' in sys.argv)
    print(json.dumps({'records':records,'moves':moves,'supports':supports}))
