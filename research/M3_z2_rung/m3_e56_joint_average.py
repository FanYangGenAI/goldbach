"""M3-E56（预注册：DESIGN.md 第 40 节）：对 a_{j+1} 与 a_{j+2} 同时平均时，约化条件带来的偏差是否被消除。"""
import random, json, math
from m3_e49_coprime import gen_seq, prime_factors
from m3_e54h_reduced_transfer import stats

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
        if a[j + 1] % q in (1, q - 1): continue  # 一般族
        As = [A for A in range(m + 2, a[j]) if math.gcd(A, a[j]) == 1 and A % q]
        As = [A for A in As if A != a[j + 1]]
        As = [a[j + 1]] + rng.sample(As, min(9, len(As)))
        grid = {}
        for A in As:
            bs = [b for b in range(m + 1, A) if math.gcd(b, A * m * q) == 1]
            if A == a[j + 1] and len(bs) < 6: grid = None; break
            for b in rng.sample(bs, min(10, len(bs))):
                s = list(a); s[j + 1] = A; s[j + 2] = b
                if j >= 1 and math.gcd(s[j - 1], s[j]) != 1: continue
                pr, pd, f = stats(s, q)
                if pd is not None: grid.setdefault(A, []).append(pd - pr)
        if not grid or a[j + 1] not in grid or len(grid[a[j + 1]]) < 4: continue
        Db = sum(grid[a[j + 1]]) / len(grid[a[j + 1]])
        allv = [d for v in grid.values() for d in v]
        Dj = sum(allv) / len(allv)
        rows.append(dict(ell=ell, q=q, a_t=a[t], nA=len(grid), n_pairs=len(allv), Db_x_at=round(abs(Db) * a[t], 4), Dj_x_at=round(abs(Dj) * a[t], 4)))
    mb = sum(r['Db_x_at'] for r in rows) / len(rows); mj = sum(r['Dj_x_at'] for r in rows) / len(rows)
    dj = sorted(r['Dj_x_at'] for r in rows)
    print(json.dumps(dict(families=len(rows), mean_Db_x_at=round(mb, 4), mean_Djoint_x_at=round(mj, 4), ratio=round(mj / mb, 3),
                          Djoint_q90=round(dj[int(.9 * len(dj))], 4), H1_ratio_le_half=mj <= 0.5 * mb, H2_q90_le_0p4=dj[int(.9 * len(dj))] <= 0.4,
                          detail=rows)))

if __name__ == '__main__':
    main()
