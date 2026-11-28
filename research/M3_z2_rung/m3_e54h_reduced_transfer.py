"""探索性（非预注册）：部分实际模型（松弛″ × 全部约化条件 gcd(K_i, a_{i+1}) = 1，不含慢步极小性）
与松弛″之间，q | M(M+1) 的概率差 Δ。q | a_j 取最后出现位置，ℓ ≥ 1；固定其余乘数，b = a_{j+2} 取遍窗口。
报告：单个 b 的 |Δ|·a_t 分布，以及对 b 平均后的 Δ。"""
import random, json, math
from m3_e49_coprime import gen_seq, strings, prime_factors
def stats(a, q):
    S = strings(a, True); t = len(a) - 1
    nr = hr = nrd = hrd = 0
    for (M, eps, c) in S:
        hit = (M * (M + 1)) % q == 0
        red = all(math.gcd((a[i + 1] * c[i] + c[i + 1] + eps[i]) // a[i], a[i + 1]) == 1 for i in range(t))
        nr += 1; hr += hit
        if red: nrd += 1; hrd += hit
    return hr / nr, (hrd / nrd if nrd else None), nrd / nr
def main():
    rng = random.Random(5459); fams = []; single = []
    tries = 0
    while len(fams) < 30 and tries < 3000:
        tries += 1
        t = rng.randint(4, 6); ell = rng.randint(1, t - 2); j = t - 2 - ell
        a = gen_seq(rng, t)
        if a[t] < 8: continue
        qs = [q for q in prime_factors(a[j]) if all(a[i] % q for i in range(j + 1, t + 1))]
        if not qs: continue
        q = rng.choice(qs); m = a[j + 3]
        W = [b for b in range(m + 1, a[j + 1]) if math.gcd(b, a[j + 1] * m * q) == 1]
        if len(W) < 6: continue
        W = rng.sample(W, min(25, len(W)))
        ds = []; fr = []
        for b in W:
            ab = list(a); ab[j + 2] = b
            pr, pd, f = stats(ab, q)
            if pd is None: continue
            ds.append(pd - pr); fr.append(f); single.append(abs(pd - pr) * a[t])
        if not ds: continue
        fams.append(dict(ell=ell, q=q, a_t=a[t], nb=len(ds), mean_delta=round(sum(ds) / len(ds), 5),
                         mean_abs_delta_x_at=round(sum(abs(d) for d in ds) / len(ds) * a[t], 3),
                         max_abs_delta_x_at=round(max(abs(d) for d in ds) * a[t], 3), mean_reduced_frac=round(sum(fr) / len(fr), 3)))
    single.sort()
    print(json.dumps(dict(families=len(fams), mean_delta_over_fams=round(sum(f['mean_delta'] for f in fams) / len(fams), 5),
                          max_abs_mean_delta_x_at=round(max(abs(f['mean_delta']) * f['a_t'] for f in fams), 3),
                          single_absdelta_x_at_median=round(single[len(single) // 2], 3), single_q90=round(single[int(.9 * len(single))], 3),
                          single_max=round(single[-1], 3), detail=fams)))

if __name__ == '__main__':
    main()
