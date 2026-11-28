"""探索性（非预注册）：完整实际模型（约化 × 慢步极小性）相对松弛″的偏差，分别对 b 平均与对 (A, b) 联合平均。"""
import random, json, math
from m3_e49_coprime import gen_seq, prime_factors, strings
from m3_e56d_slow_step import us, minimal_fast

def delta_full(a, q):
    S = strings(a, True); t = len(a) - 1; n0 = h0 = n1 = h1 = 0
    for (M, eps, c) in S:
        hit = (M * (M + 1)) % q == 0; n0 += 1; h0 += hit
        if minimal_fast(a, us(a, M), c, eps): n1 += 1; h1 += hit
    return None if n1 == 0 else h1 / n1 - h0 / n0

def main():
    rng = random.Random(5665); rows = []; tries = 0
    while len(rows) < 25 and tries < 20000:
        tries += 1
        t = rng.randint(4, 5); ell = rng.randint(1, t - 2); j = t - 2 - ell
        a = gen_seq(rng, t)
        if a[t] < 8 or a[0] > 600: continue
        qs = [q for q in prime_factors(a[j]) if q >= 5 and all(a[i] % q for i in range(j + 1, t + 1))]
        if not qs: continue
        q = rng.choice(qs); m = a[j + 3]
        As = [A for A in range(m + 2, a[j]) if math.gcd(A, a[j]) == 1 and A % q and A != a[j + 1]]
        As = [a[j + 1]] + rng.sample(As, min(5, len(As)))
        grid = {}; bad = False
        for A in As:
            bs = [b for b in range(m + 1, A) if math.gcd(b, A * m * q) == 1]
            if A == a[j + 1] and len(bs) < 5: bad = True; break
            for b in rng.sample(bs, min(6, len(bs))):
                s = list(a); s[j + 1] = A; s[j + 2] = b
                if j >= 1 and math.gcd(s[j - 1], s[j]) != 1: continue
                d = delta_full(s, q)
                if d is not None: grid.setdefault(A, []).append(d)
        if bad or a[j + 1] not in grid or len(grid[a[j + 1]]) < 3: continue
        Db = sum(grid[a[j + 1]]) / len(grid[a[j + 1]]); allv = [d for v in grid.values() for d in v]
        rows.append(dict(Db=abs(Db) * a[t], Dj=abs(sum(allv) / len(allv)) * a[t], nb=len(grid[a[j + 1]]), n=len(allv)))
    mb = sum(r['Db'] for r in rows) / len(rows); mj = sum(r['Dj'] for r in rows) / len(rows)
    print(json.dumps(dict(families=len(rows), mean_Db_x_at=round(mb, 3), mean_Djoint_x_at=round(mj, 3), ratio=round(mj / mb, 3),
                          pure_noise_ratio=round(sum(math.sqrt(r['nb'] / r['n']) for r in rows) / len(rows), 3),
                          Djoint_q90=round(sorted(r['Dj'] for r in rows)[int(.9 * len(rows))], 3))))

if __name__ == '__main__':
    main()
