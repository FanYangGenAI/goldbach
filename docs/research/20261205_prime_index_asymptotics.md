# Prime-index coordinates and asymptotic level curves

Use standard 1-based indexing f(1)=2, f(2)=3, f(3)=5, ... . For a prime pair p=f(m), q=f(n), n>=m, N=f(m)+f(n). The coordinate transformation to (m,n) makes the prime lattice unit-spaced, while constant-sum contours generally cease to be straight.

Compare h0(t)=t ln(t) and h1(t)=t(ln(t)+ln(ln(t))-1), for t>=2 in the experiments. Both are asymptotic approximations, not exact prime generators. Each continuous curve h(m)+h(n)=N is obtained by monotone numerical inversion for n>=m. Exact scatter points are obtained by enumerating all unordered prime pairs summing to N, with 1-based indices.

## Results
MAE is mean absolute error in the sum at exact pair indices, not Euclidean distance to the curve.

| N | exact pairs | MAE h0 | MAE h1 | min signed residual h1 | max signed residual h1 |
|---:|---:|---:|---:|---:|---:|
|100|6|16.441992|15.765309|13.318057|18.541832|
|200|8|28.909723|18.333608|14.893043|21.959853|
|400|14|57.753067|26.274088|19.224022|32.589838|
|600|32|84.963335|31.580706|18.934898|39.207580|
|800|21|108.796648|32.116880|20.787853|45.672860|
|1000|28|137.157503|37.760404|20.562158|54.183091|

Signed residual is N-h(m)-h(n). In all six selected even integers h1 improves MAE; all h1 residuals are positive. These are finite observations, not universal inequalities. h1 is undefined at t=1, which is excluded here because the selected even N exceed 4 and hence both summands are odd primes. The next Cipolla term t*(ln ln t-2)/ln t may improve asymptotics at larger t, but is negative throughout the index range in this experiment (t<=168<exp(exp(2))). Consequently adding it makes the positive sum residuals larger in this sample. A further experiment should cover much larger indices and compare against inverse logarithmic integral or exact certified bounds.

Reproduce:
```python
from math import log
P=[i for i in range(2,1001) if all(i%j for j in range(2,int(i**.5)+1))]
rank={p:i+1 for i,p in enumerate(P)}
h0=lambda t:t*log(t)
h1=lambda t:t*(log(t)+log(log(t))-1)
for N in [100,200,400,600,800,1000]:
    xy=[(rank[p],rank[N-p]) for p in P if 2*p<=N and N-p in rank]
    errs=[[N-h(m)-h(n) for m,n in xy] for h in [h0,h1]]
    print(N,len(xy),*[sum(map(abs,e))/len(e) for e in errs],min(errs[1]),max(errs[1]))
```

Asymptotic approximation does not establish that a given exact even sum has a lattice point. No background task or main branch modification.
