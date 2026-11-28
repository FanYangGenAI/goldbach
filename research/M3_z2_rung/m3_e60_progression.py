"""M3-E60（预注册：DESIGN.md 第 44 节）：沿级数 A ≡ A₀ (mod b) 平均时头部约化条件的影响 vs 安慰剂。"""
import random, json, math
from m3_e49_coprime import gen_seq, prime_factors, strings

def head_delta(a, q, j, prng):
    S = strings(a, True); t = len(a) - 1
    tail = []
    for (M, eps, c) in S:
        red = [math.gcd((a[i + 1] * c[i] + c[i + 1] + eps[i]) // a[i], a[i + 1]) == 1 for i in range(t)]
        if all(red[j + 1:]): tail.append(((M * (M + 1)) % q == 0, all(red[:j + 1])))
    if not tail: return None
    pt = sum(h for h, _ in tail) / len(tail)
    full = [h for h, r in tail if r]
    if not full: return None
    frac = len(full) / len(tail)
    pl = [h for h, _ in tail if prng.random() < frac]
    return (sum(full) / len(full) - pt, (sum(pl) / len(pl) - pt) if pl else 0.0)

def main():
    rng = random.Random(6060); prng = random.Random(6061); fams = []; tries = 0
    while len(fams) < 16 and tries < 50000:
        tries += 1
        t = rng.randint(5, 6); ell = rng.randint(1, 2); j = t - 2 - ell
        a = gen_seq(rng, t)
        if a[t] < 8 or a[j] < 4 * a[j + 2]: continue
        qs = [q for q in prime_factors(a[j]) if q >= 5 and all(a[i] % q for i in range(j + 1, t + 1))]
        if not qs: continue
        q = rng.choice(qs); b = a[j + 2]
        A0s = [x for x in range(1, b) if math.gcd(x, b) == 1]
        A0s = rng.sample(A0s, min(3, len(A0s)))
        ds = []; ps = []
        for A0 in A0s:
            A = A0 + b
            while A < a[j]:
                if math.gcd(A, a[j]) == 1 and A % q and (j == 0 or True):
                    s = list(a); s[j + 1] = A
                    r = head_delta(s, q, j, prng)
                    if r is not None: ds.append(r[0]); ps.append(r[1])
                A += b
        if len(ds) < 6: continue
        fams.append(dict(real=abs(sum(ds) / len(ds)) * a[t], placebo=abs(sum(ps) / len(ps)) * a[t], n=len(ds)))
    R = sum(f['real'] for f in fams) / len(fams); P = sum(f['placebo'] for f in fams) / len(fams)
    print(json.dumps(dict(families=len(fams), mean_real_x_at=round(R, 4), mean_placebo_x_at=round(P, 4), ratio=round(R / P, 3),
                          mean_n=round(sum(f['n'] for f in fams) / len(fams), 1), H1=R <= 1.3 * P)))

if __name__ == '__main__':
    main()
