"""探索性（非预注册）：引理 H 在实际测度下的条件 (ii)：a_j 的分布在尺度 q 上光滑，即 q·P(q | a_j) ≈ 1。
同时看给定 a_{j+1} 所在的范围（a_{j+1} 与 q 的相对大小）后，这一比值是否仍接近 1（给定未来时的不集中性的粗略检验）。"""
import sys, json, math, random
import gmpy2
from gmpy2 import mpz
from m3_e47_large_N import thue_cf, primes_upto

def main():
    rr = random.Random(20261128)
    N = gmpy2.next_prime(mpz(rr.getrandbits(1024)) | (mpz(1) << 1023))
    p = 4093; rng = random.Random(p + 37); lo = (N + p - 1) // p
    pairs = []
    for _ in range(8000):
        n = mpz(rng.randrange(lo, N)); a, x = p, n; seq = [p]
        while a > 1 and a * x >= N:
            v = thue_cf(a, x, N); a, x = v, (a * x) % N
            if a >= 2: seq.append(a)
        pairs += [(seq[i], seq[i + 1]) for i in range(1, len(seq) - 1)]
    out = {}
    for lo_q, hi_q in ((5, 20), (20, 60), (60, 200)):
        qs = [q for q in primes_upto(hi_q) if q >= lo_q]
        for tag, cond in (('all', lambda A, q: True), ('a_{j+1}>q', lambda A, q: A > q), ('a_{j+1}>10q', lambda A, q: A > 10 * q)):
            num = den = 0.0
            for q in qs:
                sel = [(aj, A) for aj, A in pairs if cond(A, q) and aj > q and A % q]
                if len(sel) < 200: continue
                num += sum(1 for aj, _ in sel if aj % q == 0) * q; den += len(sel)
            if den: out[f"q in [{lo_q},{hi_q}) | {tag}"] = round(num / den, 3)
    print(json.dumps(dict(pairs=len(pairs), q_times_P=out)))

if __name__ == '__main__':
    main()
