"""Exploratory checks; exact sieve oracle plus floating-point oscillator tests."""
import math
import numpy as np

def primes(n):
    return [r for r in range(2,n+1) if all(r%d for d in range(2,math.isqrt(r)+1))]

def reject(N,j,r):
    return ((j%r==0)&(j!=r))|(((N-j)%r==0)&(N-j!=r))

def D(m,t):
    t=(np.asarray(t)+m/2)%m-m/2
    return (np.sinc(t)/np.sinc(t/m))**2

def phi(t):
    t=np.asarray(t); out=np.zeros_like(t,dtype=float); ok=np.abs(t)<.5
    out[ok]=np.exp(1-1/(1-4*t[ok]**2)); return out

def waves(N,r,x):
    allowed=[a for a in range(r) if a not in {0,N%r}]
    V=sum((D(r,x-a) for a in allowed),np.zeros_like(x,dtype=float))
    B=sum((phi((x-a+r/2)%r-r/2) for a in allowed),np.zeros_like(x,dtype=float))
    return [V,-np.expm1(-V)/(-np.expm1(-1)),2*V/(1+V),V,B]

def check():
    cases=0; wave_cases=0; phase_cases=0; min_count=10**9
    for N in range(4,1001,2):
        j=np.arange(2,N-1); live=np.ones(len(j),dtype=bool)
        ps=primes(math.isqrt(N-2)); H=np.zeros(len(j),dtype=int)
        for k,r in enumerate(ps,1):
            live &= ~reject(N,j,r); H+=reject(N,j,r)
            z=np.abs(np.mean(np.exp(2j*np.pi*np.arange(k+1)[:,None]*H/(k+1)),axis=0))**2
            assert np.max(np.abs(z-live))<1e-12; phase_cases+=1
            # Test scalar periodic rule without self-prime exceptions.
            if N<=100:
                x=np.linspace(0,r,121); a=np.arange(r); target=(a!=0)&(a!=N%r)
                for f,g,s,t in zip(waves(N,r,x),waves(N,r,N-x),waves(N,r,x+r),waves(N,r,a)):
                    assert np.min(f)>=-1e-12 and np.max(f)<=1+1e-12
                    assert np.max(np.abs(f-g))<1e-10 and np.max(np.abs(f-s))<1e-10
                    assert np.max(np.abs(t-target))<1e-10; wave_cases+=1
        P=set(primes(N)); truth=np.array([i in P and N-i in P for i in j]); assert np.array_equal(live,truth)
        min_count=min(min_count,int(live.sum())); cases+=1
    print(f'exact sieve: {cases} even N, minimum ordered count={min_count}; C1-C5 scalar checks={wave_cases}; C6 phase checks={phase_cases}')
    matrix_cases=0; gaussian_drift=0.; graph_min=1.; max_resid=0.
    for N in [10,20,30,50,100]:
        j=np.arange(2,N-1); n=len(j); live=np.ones(n,dtype=bool)
        W=np.eye(n,k=1)+np.eye(n,k=-1); L=np.diag(W.sum(axis=1))-W; Q=np.eye(n)+L
        for label,P0 in [('Gaussian',np.exp(-((j[:,None]-j[None,:])**2)/2)),('graph',np.linalg.inv(Q))]:
            c=np.ones(n); P=P0.copy(); live[:]=True
            for r in primes(math.isqrt(N-2)):
                B=np.flatnonzero(live&reject(N,j,r)); live[B]=False; U=np.flatnonzero(live)
                if len(B):
                    K=np.linalg.solve(P[np.ix_(B,B)],P[B,:]).T
                    c-=K@c[B]; P-=K@P[B,:]; P=(P+P.T)/2
                    P[B,:]=0; P[:,B]=0; c[B]=0
                assert np.linalg.matrix_rank(P,tol=1e-9)==len(U)
                assert np.linalg.eigvalsh(P).min()>-1e-9
                if label=='Gaussian':
                    gaussian_drift=max(gaussian_drift,float(np.max(np.abs(c[U]-1))))
                else:
                    target=np.linalg.solve(Q[np.ix_(U,U)],np.ones(len(U)))
                    max_resid=max(max_resid,float(np.max(np.abs(c[U]-target))))
                    assert np.all(c[U]>=1/3-1e-10) and np.all(c[U]<=1+1e-10)
                    graph_min=min(graph_min,float(c[U].min()))
                matrix_cases+=1
    print(f'C7/C8 stages={matrix_cases}; max Gaussian mean drift={gaussian_drift:.9f}; min graph survivor mean={graph_min:.9f}; max graph formula error={max_resid:.3g}')
if __name__=='__main__': check()
