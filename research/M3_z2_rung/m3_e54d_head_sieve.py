"""探索性核对（非预注册）：第 72.4 节的代数。相邻互素、q | a_j 为素数时，
头部约化条件 R_{j−1}（gcd(c_j + ε_{j−1}, a_j) = 1）在素数 q 处等价于 c_{j+1} ≢ ε_{j−1}a_{j+1} − ε_j (mod q)。"""
import random, json
from m3_e49_coprime import gen_seq, strings, prime_factors
rng = random.Random(5457); checks = viol = 0
for _ in range(200):
    t = rng.randint(3, 8); a = gen_seq(rng, t)
    S = strings(a, True)
    for j in range(1, t):
        for q in prime_factors(a[j]):
            for (M, eps, c) in S:
                lhs = ((c[j] + eps[j - 1]) % q != 0)
                rhs = ((c[j + 1] - (eps[j - 1] * a[j + 1] - eps[j])) % q != 0)
                checks += 1; viol += (lhs != rhs)
print(json.dumps(dict(checks=checks, viol=viol)))
