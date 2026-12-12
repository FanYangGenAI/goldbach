"""Outward integer bounds for the staged sieve. Python 3.10+, no dependencies.
Run python staged_sieve_bounds.py [mesh] [delay_grid_per_unit].
The default mesh and delay grid certify the constants used in the note.
"""
import sys
from array import array
from fractions import Fraction as Q

P = 10**15

def ceildiv(a, b):
    assert a >= 0 and b > 0
    return (a + b - 1) // b

def delays(m):
    # Four arrays enclose s*exp(-gamma)*f(s), s*exp(-gamma)*F(s).
    # On each unit interval they use only previously enclosed values.
    l0 = array('q', [0])*(2*m+1)
    l1 = l0[:]
    u0 = array('q', [2*P])*(3*m+1)
    u1 = u0[:]
    for j in range(2*m, 7*m):
        k = j-m
        l0.append(l0[-1] + u0[k]//(k+1))
        l1.append(l1[-1] + ceildiv(u1[k+1], k))
        if j >= 3*m:
            u0.append(u0[-1] + l0[k]//(k+1))
            u1.append(u1[-1] + ceildiv(l1[k+1], k))
    return l0, l1, u0, u1

def certify(n=4096,m=300_000):
    l0, l1, u0, u1 = delays(m)
    # K is an exact common denominator for all exponent endpoints.
    K = 38_000*2520*n
    c = K*77//1000
    b = K*5//38
    D = K*597//1000
    V = K*499//1000
    step = (b-c)//n
    assert n*step == b-c and b+6*c <= D and 7*c <= D and 4*b < D
    def low(a0,a1,w1):
        return l0[(m*a0)//w1]*K//a1
    def high(a0,a1,w0):
        return ceildiv(u1[ceildiv(m*a1,w0)]*K,a0)
    a = 8*D//9
    start_lo = low(a,a,c)
    a = 7*D//8
    start_hi = high(a,a,c)
    remove_lo = remove_hi = add_lo = add_hi = 0
    for i in range(n):
        t = c+i*step
        T = t+step
        # The first integral is subtracted, so use its opposite endpoint.
        remove_hi += ceildiv(step*high(7*(D-T)//8,7*(D-t)//8,c),t)
        remove_lo += step*low(6*(D-T)//7,6*(D-t)//7,c)//T
        for j in range(i+1):
            v = c+j*step
            W = v+step
            d0, d1 = D-T-W, D-t-v
            h0 = V-T-W
            assert h0 > W
            z0,z1 = min(v,d0//3), min(W,d1//3)
            lower = low(4*d0//5,4*d1//5,z1)
            # The extra BV integral only occurs if v>d/3 somewhere.
            if 3*W>d0:
                delta = W-d0//3
                cost = ceildiv(P*delta*K,v*(h0-W))
                cost += ceildiv(P*delta*K,z0*(h0-z1))
                lower = max(0,lower-cost)
            upper = high(5*d0//6,5*d1//6,min(v,d0//4))
            half = 2 if i==j else 1
            add_lo += lower*step**2//(T*W*half)
            add_hi += ceildiv(upper*step**2,t*v*half)
    lower = Q(start_lo-remove_hi+add_lo,P)
    upper = Q(start_hi-remove_lo+add_hi,P)
    # Independently enclose b = u*omega(u)-1 from W(s)=s*omega(s).
    assert m%5==0
    vlo = array('q',[P])*(2*m+1)
    vhi = vlo[:]
    for j in range(2*m,38*m//5):
        k = j-m
        vlo.append(vlo[-1]+vlo[k]//(k+1))
        vhi.append(vhi[-1]+ceildiv(vhi[k+1],k))
    blo,bhi = Q(vlo[-1]-P,P),Q(vhi[-1]-P,P)
    assert blo>0 and upper>lower>0
    for name,row in [('positive initial',(start_lo,start_hi)),
                     ('subtracted',(remove_lo,remove_hi)),('added',(add_lo,add_hi))]:
        print(name,*(str(Q(a,P)) for a in row))
    print('T/D bounds',lower,upper)
    print('b bounds',blo,bhi)
    print('ratios (display only)',float(lower/bhi),float(upper/blo))
    assert Q(32670868,10**7) < blo <= bhi < Q(32670974,10**7)
    assert lower > Q(1275099,10**6)*bhi
    assert upper < Q(1332880,10**6)*blo
    return lower,upper,blo,bhi

def check_support():
    # Each later j has a smaller (j+2)/(j+1). Check only up to the
    # first j where the second inequality alone suffices forever.
    D, c, b = Q(597,1000), Q(77,1000), Q(5,38)
    assert 4*b < D
    for room, cutoff, fraction, first in (
        (D, c, Q(8,9), 1), (D, c, Q(7,8), 2),
        (D-b, c, Q(6,7), 1), (D-b, c, Q(7,8), 2),
        (1, Q(1,3), Q(4,5), 1), (1, Q(1,4), Q(5,6), 2)
    ):
        j = first
        while fraction*Q(j+2,j+1) > 1:
            assert (j+2)*cutoff <= room
            j += 2
    assert Q(499,1000)>3*b
    assert D + 3*Q(1,10000) < Q(153,256)-Q(1,10000)


if __name__=='__main__':
    check_support()
    certify(*map(int,sys.argv[1:]))
