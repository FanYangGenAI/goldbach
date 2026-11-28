"""M3-E57（预注册：DESIGN.md 第 41 节）：慢步极小性偏差按层分类的来源分解。"""
import random, json, math
from m3_e49_coprime import gen_seq, prime_factors, strings

def flags(a, M, eps, c):
    """返回 (red, S[i] for i in 0..t-1)；S[i] = True 表示第 i 步满足 Thue 极小性（在单元中心）。"""
    t = len(a) - 1; P = math.prod(a); P2 = 2 * P; x = 2 * M + 1
    num = []; Pm = 1
    for i in range(t + 2):
        num.append((Pm * x) % P2)
        if i <= t: Pm *= a[i]
    red = True; S = []
    for i in range(t):
        K = (a[i + 1] * c[i] + c[i + 1] + eps[i]) // a[i]
        if math.gcd(K, a[i + 1]) != 1: red = False; S.append(False); continue
        v1 = pow(K, -1, a[i + 1]); D = a[i] - a[i + 1]; n = num[i + 2]
        bad = (eps[i] == 1 and v1 * (P2 - n) > D * P2) or (eps[i] == 0 and (a[i + 1] - v1) * n > D * P2)
        S.append(not bad)
    return red, S

def seq_stats(a, q, j, checks):
    t = len(a) - 1; Sx = strings(a, True)
    cls = {'inner': range(j + 3, t), 'j2': [j + 2], 'j1': [j + 1], 'j0': [j], 'head': range(0, j), 'all': range(t)}
    cnt = {k: [0, 0] for k in ['relax', 'R'] + list(cls)}
    m = a[j + 3]; b = a[j + 2]; A = a[j + 1]
    for (M, eps, c) in Sx:
        hit = (M * (M + 1)) % q == 0
        red, S = flags(a, M, eps, c)
        cnt['relax'][0] += 1; cnt['relax'][1] += hit
        if not red: continue
        cnt['R'][0] += 1; cnt['R'][1] += hit
        for k, idx in cls.items():
            if all(S[i] for i in idx): cnt[k][0] += 1; cnt[k][1] += hit
        # 理论同余的核对：S_{j+2} 的 v₁ ≡ b·(y+ε)^{-1} (mod m)；S_{j+1} 的 v₁ ≡ A·m·n_y^{-1} (mod b)
        K2 = (m * c[j + 2] + c[j + 3] + eps[j + 2]) // b
        checks[0] += 1; checks[1] += (pow(K2, -1, m) - b * pow(c[j + 3] + eps[j + 2], -1, m)) % m != 0
        K1 = (b * c[j + 1] + c[j + 2] + eps[j + 1]) // A; ny = eps[j + 1] * m - c[j + 3] - eps[j + 2]
        checks[1] += (pow(K1, -1, b) - A * m * pow(ny, -1, b)) % b != 0
    if any(v[0] == 0 for v in cnt.values()): return None
    return {k: v[1] / v[0] for k, v in cnt.items()}

def main():
    rng = random.Random(5771); fams = []; tries = 0; checks = [0, 0]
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
        acc = []
        for A in As:
            bs = [b for b in range(m + 1, A) if math.gcd(b, A * m * q) == 1]
            for b in rng.sample(bs, min(4, len(bs))):
                s = list(a); s[j + 1] = A; s[j + 2] = b
                if j >= 1 and math.gcd(s[j - 1], s[j]) != 1: continue
                st = seq_stats(s, q, j, checks)
                if st is not None: acc.append(st)
        if len(acc) < 6: continue
        D = {k: sum(st[k] - st['relax'] for st in acc) / len(acc) for k in acc[0]}
        fams.append({**{('B_' + k): abs(D[k] - D['R']) * a[t] for k in ['inner', 'j2', 'j1', 'j0', 'head', 'all']},
                     'DR': abs(D['R']) * a[t], 'a_t': a[t], 'q': q, 'ell': ell})
    B = {k: round(sum(f[k] for f in fams) / len(fams), 4) for k in fams[0] if k.startswith('B_') or k == 'DR'}
    comp = ['B_inner', 'B_head', 'B_j0', 'B_j1', 'B_j2']
    print(json.dumps(dict(families=len(fams), congruence_checks=checks[0], congruence_viol=checks[1], B=B,
                          H1_j2_largest=max(comp, key=lambda k: B[k]) == 'B_j2',
                          H2=B['B_inner'] <= 0.5 * B['B_j2'] and B['B_head'] <= 0.5 * B['B_j2'])))

if __name__ == '__main__':
    main()
