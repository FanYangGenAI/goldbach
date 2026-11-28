"""探索性（非预注册）：E56g 的带符号版本（同一种子，额外输出带符号均值）。E56f 的修正版。只取小素数段 5 ≤ q ≤ √a_{j+1}、t = 5、ℓ ∈ {1, 2}，
在小规模（gen_seq，p ≤ 1021）与大规模（p ∈ [2000, 4000]）下比较对 (A, b) 联合平均后的 |Δ|·a_t（完整实际模型）。"""
import random, json, math, sys
from m3_e49_coprime import prime_factors, gen_seq
from m3_e56e_full_families import delta_full
from m3_e56f_scale import gen_big

def run(scale, NF, seed):
    rng = random.Random(seed); rows = []; tries = 0
    while len(rows) < NF and tries < 5000:
        tries += 1
        t = 5; ell = rng.randint(1, 2); j = t - 2 - ell
        a = gen_seq(rng, t) if scale == 'small' else gen_big(rng, t)
        qs = [q for q in prime_factors(a[j]) if 5 <= q and q * q <= a[j + 1] and all(a[i] % q for i in range(j + 1, t + 1))]
        if not qs or a[t] < 8: continue
        q = rng.choice(qs); m = a[j + 3]
        As = [A for A in range(m + 2, a[j]) if math.gcd(A, a[j]) == 1 and A % q and A != a[j + 1]]
        As = [a[j + 1]] + rng.sample(As, min(3, len(As)))
        allv = []
        for A in As:
            bs = [b for b in range(m + 1, A) if math.gcd(b, A * m * q) == 1]
            for b in rng.sample(bs, min(4, len(bs))):
                s = list(a); s[j + 1] = A; s[j + 2] = b
                if math.gcd(s[j - 1], s[j]) != 1: continue
                d = delta_full(s, q)
                if d is not None: allv.append(d)
        if len(allv) < 6: continue
        rows.append(dict(at=a[t], q=q, Dj=abs(sum(allv) / len(allv)) * a[t], Ds=sum(allv) / len(allv) * a[t]))
    return dict(scale=scale, families=len(rows), mean_Djoint_x_at=round(sum(r['Dj'] for r in rows) / len(rows), 3),
                median=round(sorted(r['Dj'] for r in rows)[len(rows) // 2], 3), mean_at=round(sum(r['at'] for r in rows) / len(rows), 1),
                mean_q=round(sum(r['q'] for r in rows) / len(rows), 1), signed_mean=round(sum(r['Ds'] for r in rows) / len(rows), 3), frac_negative=round(sum(1 for r in rows if r['Ds'] < 0) / len(rows), 3))

if __name__ == '__main__':
    print(json.dumps(run('small', 15, 5667)), flush=True)
    print(json.dumps(run('big', int(sys.argv[1]), 5668)), flush=True)
