"""M3-E58（预注册：DESIGN.md 第 42 节）：连续 b 区间 + 对 A 平均下的极小性偏差分解，含安慰剂。"""
import random, json, math
from m3_e49_coprime import gen_seq, prime_factors, strings
from m3_e57_decomp import flags

def main():
    rng = random.Random(5880); prng = random.Random(5881); fams = []; tries = 0
    while len(fams) < 12 and tries < 20000:
        tries += 1
        t = 6; ell = rng.randint(2, 3); j = t - 2 - ell
        a = gen_seq(rng, t)
        if a[t] < 8: continue
        qs = [q for q in prime_factors(a[j]) if 5 <= q and q * q <= a[j + 1] and all(a[i] % q for i in range(j + 1, t + 1))]
        if not qs: continue
        q = rng.choice(qs); m = a[j + 3]
        As = [A for A in range(m + 2, a[j]) if math.gcd(A, a[j]) == 1 and A % q and A != a[j + 1]
              and (j == 0 or math.gcd(a[j - 1], a[j]) == 1)]
        As = [a[j + 1]] + rng.sample(As, min(3, len(As)))
        cls = {'inner': range(j + 3, t), 'j2': [j + 2], 'j1': [j + 1], 'j0': [j], 'head': range(0, j), 'all': range(t)}
        acc = []
        for A in As:
            bs = [b for b in range(m + 1, A) if math.gcd(b, A * m * q) == 1]
            if len(bs) < 8: continue
            s0 = rng.randrange(0, max(1, len(bs) - 30)); bs = bs[s0:s0 + 30]
            for b in bs:
                s = list(a); s[j + 1] = A; s[j + 2] = b
                Rs = []; n0 = h0 = 0
                for (M, eps, c) in strings(s, True):
                    hit = (M * (M + 1)) % q == 0; n0 += 1; h0 += hit
                    red, S = flags(s, M, eps, c)
                    if red: Rs.append((hit, S))
                if not Rs: continue
                pR = sum(h for h, _ in Rs) / len(Rs); st = {'relax': h0 / n0, 'R': pR}; ok = True
                for k, idx in cls.items():
                    kept = [h for h, S in Rs if all(S[i] for i in idx)]
                    if not kept: ok = False; break
                    st[k] = sum(kept) / len(kept); frac = len(kept) / len(Rs)
                    pk = [h for h, _ in Rs if prng.random() < frac]
                    st['pl_' + k] = sum(pk) / len(pk) if pk else pR
                if ok: acc.append(st)
        if len(acc) < 30: continue
        D = {k: sum(x[k] - x['relax'] for x in acc) / len(acc) for k in acc[0]}
        fams.append({k: abs(D[k] - D['R']) * a[t] for k in D if k not in ('relax', 'R')})
    out = {k: round(sum(f[k] for f in fams) / len(fams), 4) for k in fams[0]}
    B = {k: out[k] for k in out if not k.startswith('pl_')}; PL = {k[3:]: out[k] for k in out if k.startswith('pl_')}
    R = {k: round(B[k] / PL[k], 2) for k in B}
    print(json.dumps(dict(families=len(fams), B=B, placebo=PL, ratio=R,
                          H1=B['inner'] <= 1.2 * PL['inner'] and B['head'] <= 1.2 * PL['head'],
                          H2=R['j2'] >= max(R['j0'], R['j1']))))

if __name__ == '__main__':
    main()
