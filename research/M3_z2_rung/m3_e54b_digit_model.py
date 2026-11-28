"""探索性（非预注册）：实际脊柱的数字模型核对。对 1024 位 N 的实际脊柱，取末深度 t，
M_t = ⌊P_tθ⌋ 的混合进制数字 c_i（基 a_0..a_t），ε_i = (−a_{i+1}c_i − c_{i+1}) mod a_i，K_i = (a_{i+1}c_i + c_{i+1} + ε_i)/a_i。
核对：ε_i ∈ {0,1}；c_i ∈ [1, a_i − 2]（松弛″）；约化条件 gcd(K_i, a_{i+1}) = 1；并统计慢下降步 (a_{i+1} > a_i/2)。"""
import sys, json, math, random
import gmpy2
from gmpy2 import mpz
from m3_e47_large_N import thue_cf
rr = random.Random(20261128)
N = gmpy2.next_prime(mpz(rr.getrandbits(1024)) | (mpz(1) << 1023))
out = {}
for p in map(int, sys.argv[1].split(",")):
    rng = random.Random(p + 7); lo = (N + p - 1) // p; S = int(sys.argv[2])
    st = dict(spines=0, positions=0, eps_bad=0, relaxed2_bad=0, red_bad=0, red_bad_coprime=0, slow=0, c0_bad=0)
    for _ in range(S):
        n = mpz(rng.randrange(lo, N)); a, x = p, n; seq = [p]
        while a > 1 and a * x >= N:
            v = thue_cf(a, x, N); a, x = v, (a * x) % N
            if a >= 2: seq.append(a)
        t = len(seq) - 1
        if t < 2: continue
        st['spines'] += 1
        P = math.prod(seq); M = int((P * n) // N)
        c = [0] * (t + 1); m = M
        for i in range(t, 0, -1): c[i] = m % seq[i]; m //= seq[i]
        c[0] = m
        if c[0] >= seq[0]: st['c0_bad'] += 1
        for i in range(t):
            st['positions'] += 1
            e = (-seq[i + 1] * c[i] - c[i + 1]) % seq[i]
            if e not in (0, 1): st['eps_bad'] += 1; continue
            K = (seq[i + 1] * c[i] + c[i + 1] + e) // seq[i]
            if math.gcd(K, seq[i + 1]) != 1:
                st['red_bad'] += 1
                if math.gcd(seq[i], seq[i + 1]) == 1: st['red_bad_coprime'] += 1
            if 2 * seq[i + 1] > seq[i]: st['slow'] += 1
        st['relaxed2_bad'] += sum(1 for i in range(1, t + 1) if not (1 <= c[i] <= seq[i] - 2))
    out[p] = st
    print(json.dumps({p: st}), flush=True)
