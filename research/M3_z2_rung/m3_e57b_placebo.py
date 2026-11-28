"""探索性（非预注册）：E57 的安慰剂对照。对每一类 X，在同一序列上按 R + S_X 的保留比例随机删除 R 中的串，
算出 B_placebo(X)，与 B_X 比较。若 S_X 的作用与随机删除无异，则 B_X ≈ B_placebo(X)。"""
import random, json, math
from m3_e49_coprime import gen_seq, prime_factors, strings
from m3_e57_decomp import flags

def main():
    rng = random.Random(5771); prng = random.Random(4242); fams = []; tries = 0
    while len(fams) < 20 and tries < 20000:
        tries += 1
        t = 6; ell = rng.randint(2, 3); j = t - 2 - ell
        a = gen_seq(rng, t)
        if a[t] < 8: continue
        qs = [q for q in prime_factors(a[j]) if 5 <= q and q * q <= a[j + 1] and all(a[i] % q for i in range(j + 1, t + 1))]
        if not qs: continue
        q = rng.choice(qs); m = a[j + 3]
        As = [A for A in range(m + 2, a[j]) if math.gcd(A, a[j]) == 1 and A % q and A != a[j + 1]]
        As = [a[j + 1]] + rng.sample(As, min(3, len(As)))
        cls = {'inner': range(j + 3, t), 'j2': [j + 2], 'j1': [j + 1], 'j0': [j], 'head': range(0, j), 'all': range(t)}
        acc = []
        for A in As:
            bs = [b for b in range(m + 1, A) if math.gcd(b, A * m * q) == 1]
            for b in rng.sample(bs, min(4, len(bs))):
                s = list(a); s[j + 1] = A; s[j + 2] = b
                if j >= 1 and math.gcd(s[j - 1], s[j]) != 1: continue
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
                    st[k] = sum(kept) / len(kept)
                    frac = len(kept) / len(Rs)
                    pk = [h for h, _ in Rs if prng.random() < frac]
                    st['pl_' + k] = sum(pk) / len(pk) if pk else pR
                if ok: acc.append(st)
        if len(acc) < 6: continue
        D = {k: sum(st[k] - st['relax'] for st in acc) / len(acc) for k in acc[0]}
        fams.append({k: abs(D[k] - D['R']) * a[t] for k in D if k not in ('relax', 'R')})
    out = {k: round(sum(f[k] for f in fams) / len(fams), 4) for k in fams[0]}
    print(json.dumps(dict(families=len(fams), real={k: out[k] for k in out if not k.startswith('pl_')},
                          placebo={k[3:]: out[k] for k in out if k.startswith('pl_')})))

if __name__ == '__main__':
    main()
