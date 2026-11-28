"""探索性核对（非预注册）：引理 D 推论的端到端核对。固定 a_j、b = a_{j+2}、尾部数字 c_{j+2}、ε_{j+1}、ε_j、ε_{j−1}，
A 取遍 A₀ + b·u（与 a_j、b 互素），由反向递推求 c_{j+1}、c_j，检验素数 ℓ | a_j 处的头部条件 ℓ ∤ c_j + ε_{j−1}：
 (1) 与推论给出的同余 u(κ − bε_{j−1}) ≢ ε_{j−1}A₀ − ε_j − c⁰ (mod ℓ) 逐个吻合；
 (2) 非退化时保留比例接近 1 − 1/ℓ。"""
import random, json, math
from m3_e49_coprime import prime_factors
def main():
    rng = random.Random(5993); checks = viol = 0; fr = []
    for _ in range(1500):
        aj = rng.randint(30, 3000); b = rng.randint(5, 200); c2 = rng.randrange(1, b - 1)
        e1, e0, em = rng.randint(0, 1), rng.randint(0, 1), rng.randint(0, 1)
        z = c2 + e1
        A0 = rng.randrange(1, b)
        if math.gcd(A0, b) != 1: continue
        kappa = (z * pow(A0, -1, b)) % b
        for l in prime_factors(aj):
            ok = 0; tot = 0; c00 = None
            for u in range(1, 3 * l + 4):
                A = A0 + b * u
                if A >= aj or math.gcd(A, aj) != 1 or math.gcd(A, b) != 1: continue
                c1 = ((-z) * pow(b, -1, A)) % A
                cj = ((-c1 - e0) * pow(A, -1, aj)) % aj
                real = (cj + em) % l != 0
                c0 = c1 - kappa * u  # c⁰
                pred = (u * (kappa - b * em) - (em * A0 - e0 - c0)) % l != 0
                checks += 1; viol += (real != pred); tot += 1; ok += real
            if tot >= 2 * l and (kappa - b * em) % l: fr.append((ok / tot) / (1 - 1 / l))
    fr.sort()
    print(json.dumps(dict(checks=checks, viol=viol, nondegenerate_cases=len(fr),
                          survival_ratio_median=round(fr[len(fr) // 2], 3) if fr else None)))
if __name__ == '__main__':
    main()
