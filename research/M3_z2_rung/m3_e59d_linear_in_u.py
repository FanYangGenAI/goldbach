"""探索性核对（非预注册）：引理 D 的恒等式。固定 b = a_{j+2}、尾部数字 c_{j+2} 与 ε_{j+1}，令 z = c_{j+2} + ε_{j+1}，
A = a_{j+1} 取遍 A₀ + b·u（u = 0, 1, …，与 b 互素且 > b）。由反向关系 c_{j+1} = ((−z)·b^{−1}) mod A 求 c_{j+1}，
断言：c_{j+1} = (κ·A − z)/b，κ = (z·A₀^{−1}) mod b，因而 c_{j+1}(u + 1) − c_{j+1}(u) = κ（关于 u 线性）。"""
import random, json, math
def main():
    rng = random.Random(5992); checks = viol = 0
    for _ in range(3000):
        b = rng.randint(5, 400); z = rng.randint(1, b - 1)
        A0 = rng.randrange(1, b)
        if math.gcd(A0, b) != 1: continue
        kappa = (z * pow(A0, -1, b)) % b
        prev = None
        for u in range(1, 12):
            A = A0 + b * u
            c = ((-z) * pow(b, -1, A)) % A
            checks += 1
            viol += (b * c != kappa * A - z) if kappa * A - z >= 0 else (c != (kappa * A - z) % A)
            if prev is not None and kappa * A - z >= 0 and kappa * (A - b) - z >= 0: viol += (c - prev != kappa)
            prev = c
    print(json.dumps(dict(checks=checks, viol=viol)))
if __name__ == '__main__':
    main()
