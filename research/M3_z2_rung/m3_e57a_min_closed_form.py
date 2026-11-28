"""探索性核对（非预注册）：慢步极小性的闭式。设第 i 步满足约化条件，v₁ = K_i^{−1} mod a_{i+1}，D_i = a_i − a_{i+1}，
θ_{i+2} = {P_{i+1}θ}。断言：a_{i+1} 不是 Thue 极小 ⟺
 (ε_i = 1 且 v₁·(1 − θ_{i+2}) > D_i) 或 (ε_i = 0 且 (a_{i+1} − v₁)·θ_{i+2} > D_i)。
在单元中心 θ = (M + 1/2)/P_t 处用暴力法对照（含 i = t − 1，此时 θ_{t+1} = 1/2）。"""
import random, json, math
from fractions import Fraction as Fr
from m3_e49_coprime import gen_seq, strings

def thetas(a, M):
    P = math.prod(a); th = Fr(2 * M + 1, 2 * P); out = []; Pm = 1
    for i in range(len(a) + 1):
        out.append((Pm * th) % 1)
        if i < len(a): Pm *= a[i]
    return out  # out[i] = θ_i，i = 0..t+1

def dist(x):
    x = x % 1; return min(x, 1 - x)

def main():
    rng = random.Random(5770); checks = viol = slowviol = 0; nonmin = 0
    for _ in range(120):
        t = rng.randint(2, 6); a = gen_seq(rng, t)
        if a[0] > 500: continue
        SS = strings(a, True)
        for (M, eps, c) in rng.sample(SS, min(80, len(SS))):
            th = thetas(a, M)
            for i in range(t):
                K = (a[i + 1] * c[i] + c[i + 1] + eps[i]) // a[i]
                if math.gcd(K, a[i + 1]) != 1: continue
                brute = any(dist(v * th[i]) < Fr(1, a[i]) for v in range(1, a[i + 1]))
                v1 = pow(K, -1, a[i + 1]) if a[i + 1] > 1 else 0
                D = a[i] - a[i + 1]; x = th[i + 2]
                closed = (eps[i] == 1 and v1 * (1 - x) > D) or (eps[i] == 0 and (a[i + 1] - v1) * x > D)
                checks += 1; viol += (brute != closed); nonmin += brute
                if brute and 2 * a[i + 1] <= a[i]: slowviol += 1
    print(json.dumps(dict(checks=checks, viol=viol, nonminimal=nonmin, nonminimal_on_fast_steps=slowviol)))

if __name__ == '__main__':
    main()
