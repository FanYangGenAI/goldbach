"""探索性（非预注册）：引理 W₂ 主项的准确度随规模的变化。纯算术，不需要枚举串：
对 b 取遍 (m, A) 中与 A·m·q 互素的值，y 取遍 [1, m − 2]（且 gcd(y + ε, m) = 1），随机的 w_y ∈ Z/Q 与 θ ∈ (0, 1)，
比较 N₂ = #{(y, b) : w_y·b̄ mod Q ∈ J，(c₀(y)·b mod m) ≤ (b − m)/(1 − θ)} 与主项 Σ (m+1)(min(τ, m) + 1)/(Qm)。
另外与"不加 S_{j+2}"（即引理 W 本身）的相对偏差对照。"""
import random, json, math

def run(m, q, A, rng, ny=60):
    Q = q * m; eps_j = rng.randint(0, 1); J0 = -eps_j * m  # J = [J0, J0 + m]
    bs = [b for b in range(m + 1, A) if math.gcd(b, A * m * q) == 1]
    ys = [y for y in range(1, m - 1) if math.gcd(y + 1, m) == 1]
    ys = rng.sample(ys, min(ny, len(ys)))
    N2 = main2 = N1 = main1 = 0.0
    for y in ys:
        c0 = pow(y + 1, -1, m); w = rng.randrange(Q); th = rng.random()
        for b in bs:
            K = (w * pow(b, -1, Q)) % Q
            inJ = any((K - (J0 + d)) % Q == 0 for d in (0,)) or (J0 <= (K if K <= J0 + m else K - Q) <= J0 + m)
            # 规范化：把 K 取到 [J0, J0 + Q) 再判断是否 ≤ J0 + m
            Kr = (K - J0) % Q
            inJ = Kr <= m
            tau = (b - m) / (1 - th); v = (c0 * b) % m
            S = v <= tau
            N1 += inJ; main1 += (m + 1) / Q
            N2 += inJ and S; main2 += (m + 1) * (min(tau, m) + 1) / (Q * m)
    return dict(m=m, q=q, nb=len(bs), rel_dev_W=round(N1 / main1 - 1, 4), rel_dev_W2=round(N2 / main2 - 1, 4))

def main():
    rng = random.Random(5990); out = []
    for m in (50, 200, 800, 3200):
        for q in (5, 7):
            A = int(m * 1.8) + 7
            out.append(run(m, q, A, rng))
    print(json.dumps(out))

if __name__ == '__main__':
    main()
