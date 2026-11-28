"""探索性（非预注册）：E57/E57b 的修正设计。在原 A 处，对 b 取一段连续的可容许值（至多 60 个，引理 W 的平均正是对区间），
比较真实的 B_X 与安慰剂（按同一保留比例随机删除）。若各类条件的作用在区间平均下与随机删除同级，比值应接近 1。"""
import random, json, math
from m3_e49_coprime import gen_seq, prime_factors, strings
from m3_e57_decomp import flags

def main():
    rng = random.Random(5772); prng = random.Random(4343); fams = []; tries = 0
    while len(fams) < 12 and tries < 20000:
        tries += 1
        t = 6; ell = rng.randint(2, 3); j = t - 2 - ell
        a = gen_seq(rng, t)
        if a[t] < 8: continue
        qs = [q for q in prime_factors(a[j]) if 5 <= q and q * q <= a[j + 1] and all(a[i] % q for i in range(j + 1, t + 1))]
        if not qs: continue
        q = rng.choice(qs); m = a[j + 3]; A = a[j + 1]
        bs = [b for b in range(m + 1, A) if math.gcd(b, A * m * q) == 1]
        if len(bs) < 20: continue
        st0 = rng.randrange(0, max(1, len(bs) - 60)); bs = bs[st0:st0 + 60]
        cls = {'inner': range(j + 3, t), 'j2': [j + 2], 'j1': [j + 1], 'j0': [j], 'head': range(0, j), 'all': range(t)}
        acc = []
        for b in bs:
            s = list(a); s[j + 2] = b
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
        if len(acc) < 15: continue
        D = {k: sum(x[k] - x['relax'] for x in acc) / len(acc) for k in acc[0]}
        fams.append({k: abs(D[k] - D['R']) * a[t] for k in D if k not in ('relax', 'R')})
    out = {k: round(sum(f[k] for f in fams) / len(fams), 4) for k in fams[0]}
    real = {k: out[k] for k in out if not k.startswith('pl_')}; pl = {k[3:]: out[k] for k in out if k.startswith('pl_')}
    print(json.dumps(dict(families=len(fams), real=real, placebo=pl, ratio={k: round(real[k] / pl[k], 2) for k in real})))

if __name__ == '__main__':
    main()
