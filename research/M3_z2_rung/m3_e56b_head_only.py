"""探索性（非预注册）：E56 的分解。基线改为"松弛″ × 尾部约化条件（i ≥ j+1）"，
于是 Δ′ = P_全部约化 − P_尾部约化 只反映头部约化条件（i ≤ j）的影响。比较 b 平均与 (A, b) 联合平均。"""
import random, json, math
from m3_e49_coprime import gen_seq, prime_factors, strings

def stats2(a, q, j):
    S = strings(a, True); t = len(a) - 1
    nt = ht = na = ha = 0
    for (M, eps, c) in S:
        hit = (M * (M + 1)) % q == 0
        red = [math.gcd((a[i + 1] * c[i] + c[i + 1] + eps[i]) // a[i], a[i + 1]) == 1 for i in range(t)]
        if all(red[j + 1:]):
            nt += 1; ht += hit
            if all(red[:j + 1]): na += 1; ha += hit
    if nt == 0 or na == 0: return None
    return ha / na - ht / nt

def main():
    rng = random.Random(5662); rows = []; tries = 0
    while len(rows) < 40 and tries < 20000:
        tries += 1
        t = rng.randint(4, 6); ell = rng.randint(1, t - 2); j = t - 2 - ell
        a = gen_seq(rng, t)
        if a[t] < 8: continue
        qs = [q for q in prime_factors(a[j]) if q >= 5 and all(a[i] % q for i in range(j + 1, t + 1))]
        if not qs: continue
        q = rng.choice(qs); m = a[j + 3]
        if a[j + 1] % q in (1, q - 1): continue
        As = [A for A in range(m + 2, a[j]) if math.gcd(A, a[j]) == 1 and A % q and A != a[j + 1]]
        As = [a[j + 1]] + rng.sample(As, min(9, len(As)))
        grid = {}; bad = False
        for A in As:
            bs = [b for b in range(m + 1, A) if math.gcd(b, A * m * q) == 1]
            if A == a[j + 1] and len(bs) < 6: bad = True; break
            for b in rng.sample(bs, min(10, len(bs))):
                s = list(a); s[j + 1] = A; s[j + 2] = b
                if j >= 1 and math.gcd(s[j - 1], s[j]) != 1: continue
                d = stats2(s, q, j)
                if d is not None: grid.setdefault(A, []).append(d)
        if bad or a[j + 1] not in grid or len(grid[a[j + 1]]) < 4: continue
        Db = sum(grid[a[j + 1]]) / len(grid[a[j + 1]]); allv = [d for v in grid.values() for d in v]
        rows.append(dict(a_t=a[t], Db=abs(Db) * a[t], Dj=abs(sum(allv) / len(allv)) * a[t], n=len(allv), nb=len(grid[a[j + 1]])))
    mb = sum(r['Db'] for r in rows) / len(rows); mj = sum(r['Dj'] for r in rows) / len(rows)
    noise = sum(math.sqrt(r['nb'] / r['n']) for r in rows) / len(rows)
    print(json.dumps(dict(families=len(rows), mean_Db_x_at=round(mb, 4), mean_Djoint_x_at=round(mj, 4), ratio=round(mj / mb, 3),
                          pure_noise_ratio_estimate=round(noise, 3))))

if __name__ == '__main__':
    main()
