"""M3-E55（预注册：DESIGN.md 第 39 节）：接合层巧合 a_{j+1} ≡ ±1 (mod q) 是否主导部分实际模型的偏差。"""
import random, json, math
from m3_e49_coprime import gen_seq, prime_factors
from m3_e54h_reduced_transfer import stats

def family(a, j, q, rng):
    t = len(a) - 1; m = a[j + 3]
    W = [b for b in range(m + 1, a[j + 1]) if math.gcd(b, a[j + 1] * m * q) == 1]
    if len(W) < 6: return None
    W = rng.sample(W, min(25, len(W))); ds = []
    for b in W:
        ab = list(a); ab[j + 2] = b
        pr, pd, f = stats(ab, q)
        if pd is not None: ds.append(pd - pr)
    if len(ds) < 4: return None
    return abs(sum(ds) / len(ds)) * a[t]

rng = random.Random(5560); gen = []; coin = []; tries = 0
while (len(gen) < 40 or len(coin) < 40) and tries < 20000:
    tries += 1
    t = rng.randint(4, 6); ell = rng.randint(1, t - 2); j = t - 2 - ell
    a = gen_seq(rng, t)
    if a[t] < 8: continue
    qs = [q for q in prime_factors(a[j]) if q >= 5 and all(a[i] % q for i in range(j + 1, t + 1))]
    if not qs: continue
    q = rng.choice(qs); r = a[j + 1] % q
    if r in (1, q - 1):
        if len(coin) < 40:
            v = family(a, j, q, rng)
            if v is not None: coin.append(v)
        continue
    if len(gen) < 40:
        v = family(a, j, q, rng)
        if v is not None: gen.append(v)
    if len(coin) < 40:
        # 配对的巧合族：把 a_{j+1} 换成窗口 (a_{j+2}, a_j) 中最接近、≡ ±1 (mod q) 且保持相邻互素的值
        cands = [A for A in range(a[j + 2] + 1, a[j]) if A % q in (1, q - 1)
                 and math.gcd(A, a[j]) == 1 and math.gcd(A, a[j + 2]) == 1]
        if cands:
            A = min(cands, key=lambda x: abs(x - a[j + 1]))
            a2 = list(a); a2[j + 1] = A
            v = family(a2, j, q, rng)
            if v is not None: coin.append(v)
def summ(v):
    s = sorted(v); return dict(n=len(s), mean=round(sum(s) / len(s), 4), median=round(s[len(s) // 2], 4),
                               q90=round(s[int(.9 * len(s))], 4), max=round(s[-1], 4))
G, C = summ(gen), summ(coin)
print(json.dumps(dict(general=G, coincidence=C, ratio_of_means=round(C['mean'] / G['mean'], 3),
                      H1_ratio_ge_2=C['mean'] >= 2 * G['mean'], H2_general_q90_le_1p5=G['q90'] <= 1.5)))
