"""探索性（非预注册）：引理 W₂ 的逐个 y 版本（引理本身对每个 y 一致成立）。
m = 3200、q ∈ {5, 7}、A = 1.8m + 7，对 40 个 y（随机 w_y、θ），统计每个 y 的 N₂/主项 − 1 的分布，
并与"把同样多的 b 随机打乱后再判定"的二项噪声水平 √(1/主项) 对照。"""
import random, json, math

def main():
    rng = random.Random(5991); out = []
    for q in (5, 7):
        m = 3200; A = int(m * 1.8) + 7; Q = q * m
        bs = [b for b in range(m + 1, A) if math.gcd(b, A * m * q) == 1]
        invQ = {b: pow(b, -1, Q) for b in bs}
        devs = []; zs = []
        for _ in range(40):
            y = rng.randrange(1, m - 1)
            while math.gcd(y + 1, m) != 1: y = rng.randrange(1, m - 1)
            c0 = pow(y + 1, -1, m); w = rng.randrange(Q); th = rng.random(); J0 = -rng.randint(0, 1) * m
            N2 = 0; main2 = 0.0
            for b in bs:
                inJ = ((w * invQ[b]) % Q - J0) % Q <= m
                tau = (b - m) / (1 - th)
                N2 += inJ and ((c0 * b) % m) <= tau
                main2 += (m + 1) * (min(tau, m) + 1) / (Q * m)
            devs.append(N2 / main2 - 1); zs.append((N2 - main2) / math.sqrt(main2))
        devs.sort(); zs_abs = sorted(abs(z) for z in zs)
        out.append(dict(q=q, m=m, nb=len(bs), median_abs_rel_dev=round(sorted(abs(d) for d in devs)[20], 4),
                        max_abs_rel_dev=round(max(abs(d) for d in devs), 4), median_abs_z=round(zs_abs[20], 3), max_abs_z=round(zs_abs[-1], 3)))
    print(json.dumps(out))

if __name__ == '__main__':
    main()
