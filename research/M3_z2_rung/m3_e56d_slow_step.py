"""探索性（非预注册）：慢步极小性的数字形式与影响。
(1) 在单元中心 θ = (M + 1/2)/P_t 处，用暴力法核对"只有 v ≡ ±K_i^{−1} (mod a_{i+1}) 才可能破坏 a_{i+1} 的 Thue 极小性"；
(2) 对随机序列比较 P_松弛、P_约化、P_全（约化 × 极小性）下 q | M(M+1) 的概率（q | a_j 取最后出现位置，ℓ ≥ 1）。"""
import random, json, math
from fractions import Fraction as Fr
from m3_e49_coprime import gen_seq, strings, prime_factors

def us(a, M):
    P = math.prod(a); th = Fr(2 * M + 1, 2 * P); out = []; Pm = 1
    for i in range(len(a) - 1):
        out.append((Pm * th) % 1); Pm *= a[i]
    return out

def dist(x):
    x = x % 1; return min(x, 1 - x)

def minimal_brute(a, u):
    return all(not any(dist(v * u[i]) < Fr(1, a[i]) for v in range(1, a[i + 1])) for i in range(len(a) - 1))

def minimal_fast(a, u, c, eps):
    for i in range(len(a) - 1):
        K = (a[i + 1] * c[i] + c[i + 1] + eps[i]) // a[i]
        if math.gcd(K, a[i + 1]) != 1: return False
        vp = pow(K, -1, a[i + 1]) if a[i + 1] > 1 else 1
        for v in (vp, a[i + 1] - vp):
            if 0 < v < a[i + 1] and dist(v * u[i]) < Fr(1, a[i]): return False
    return True

def main():
    rng = random.Random(5664); bv = bc = 0
    for _ in range(25):
        t = rng.randint(3, 5); a = gen_seq(rng, t)
        if a[0] > 400: continue
        SS = strings(a, True)
        for (M, eps, c) in rng.sample(SS, min(60, len(SS))):
            u = us(a, M); bc += 1
            red = all(math.gcd((a[i + 1] * c[i] + c[i + 1] + eps[i]) // a[i], a[i + 1]) == 1 for i in range(t))
            bv += (minimal_brute(a, u) != (red and minimal_fast(a, u, c, eps)))
    rows = []
    while len(rows) < 60:
        t = rng.randint(4, 6); ell = rng.randint(1, t - 2); j = t - 2 - ell
        a = gen_seq(rng, t)
        if a[t] < 8: continue
        qs = [q for q in prime_factors(a[j]) if q >= 3 and all(a[i] % q for i in range(j + 1, t + 1))]
        if not qs: continue
        q = rng.choice(qs); S = strings(a, True)
        cnt = {'relax': [0, 0], 'red': [0, 0], 'full': [0, 0]}
        for (M, eps, c) in S:
            hit = (M * (M + 1)) % q == 0
            red = all(math.gcd((a[i + 1] * c[i] + c[i + 1] + eps[i]) // a[i], a[i + 1]) == 1 for i in range(t))
            cnt['relax'][0] += 1; cnt['relax'][1] += hit
            if red:
                cnt['red'][0] += 1; cnt['red'][1] += hit
                if minimal_fast(a, us(a, M), c, eps): cnt['full'][0] += 1; cnt['full'][1] += hit
        if cnt['full'][0] == 0: continue
        P = {k: v[1] / v[0] for k, v in cnt.items()}
        rows.append(dict(at=a[t], d_red=(P['red'] - P['relax']) * a[t], d_full=(P['full'] - P['relax']) * a[t],
                         frac_min_given_red=cnt['full'][0] / cnt['red'][0]))
    m = lambda k: round(sum(abs(r[k]) for r in rows) / len(rows), 3)
    print(json.dumps(dict(brute_checks=bc, brute_mismatch=bv, seqs=len(rows), mean_abs_dred_x_at=m('d_red'), mean_abs_dfull_x_at=m('d_full'),
                          mean_frac_minimal_given_reduced=round(sum(r['frac_min_given_red'] for r in rows) / len(rows), 3))))

if __name__ == '__main__':
    main()
