"""探索性（非预注册）：E56e 的规模对照。用更大的乘数（p ∈ [2000, 4000]，t = 4），看慢步极小性带来的
对 (A, b) 联合平均后的偏差 |Δ|·a_t 是否比小规模（0.43）明显减小。"""
import random, json, math, sys
from m3_e49_coprime import prime_factors, is_prime
from m3_e56e_full_families import delta_full

def gen_big(rng, t):
    while True:
        p = rng.choice([x for x in range(2000, 4000) if is_prime(x)]); a = [p]; ok = True
        for _ in range(t):
            c = [b for b in range(max(3, a[-1] // 4), a[-1]) if math.gcd(b, a[-1]) == 1]
            if not c: ok = False; break
            a.append(rng.choice(c))
        if ok: return a

def main():
    rng = random.Random(5666); rows = []; tries = 0; NF = int(sys.argv[1])
    while len(rows) < NF and tries < 2000:
        tries += 1
        t = 4; ell = rng.randint(1, 2); j = t - 2 - ell
        a = gen_big(rng, t)
        qs = [q for q in prime_factors(a[j]) if q >= 5 and all(a[i] % q for i in range(j + 1, t + 1))]
        if not qs: continue
        q = rng.choice(qs); m = a[j + 3]
        As = [A for A in range(m + 2, a[j]) if math.gcd(A, a[j]) == 1 and A % q and A != a[j + 1]]
        As = [a[j + 1]] + rng.sample(As, min(3, len(As)))
        allv = []
        for A in As:
            bs = [b for b in range(m + 1, A) if math.gcd(b, A * m * q) == 1]
            for b in rng.sample(bs, min(4, len(bs))):
                s = list(a); s[j + 1] = A; s[j + 2] = b
                if j >= 1 and math.gcd(s[j - 1], s[j]) != 1: continue
                d = delta_full(s, q)
                if d is not None: allv.append(d)
        if len(allv) < 6: continue
        rows.append(dict(at=a[t], q=q, Dj=abs(sum(allv) / len(allv)) * a[t], n=len(allv)))
        print(json.dumps(rows[-1]), flush=True)
    print(json.dumps(dict(families=len(rows), mean_Djoint_x_at=round(sum(r['Dj'] for r in rows) / len(rows), 3),
                          mean_at=round(sum(r['at'] for r in rows) / len(rows), 1))), flush=True)

if __name__ == '__main__':
    main()
