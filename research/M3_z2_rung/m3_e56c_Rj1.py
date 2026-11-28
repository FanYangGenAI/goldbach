"""探索性核对（非预注册）：R_{j+1}（gcd(K_{j+1}, a_{j+2}) = 1）等价于 gcd(a_{j+2}, n_y) = 1，
n_y = ε_{j+1}a_{j+3} − c_{j+3} − ε_{j+2}（只依赖内层数据）。实际上 gcd 本身相等。"""
import random, json, math
from m3_e49_coprime import gen_seq, strings
def main():
    rng = random.Random(5663); checks = viol = 0
    for _ in range(200):
        t = rng.randint(4, 8); a = gen_seq(rng, t); S = strings(a, True)
        for j in range(0, t - 2):
            for (M, eps, c) in S:
                K1 = (a[j + 2] * c[j + 1] + c[j + 2] + eps[j + 1]) // a[j + 1]
                n = eps[j + 1] * a[j + 3] - c[j + 3] - eps[j + 2]
                checks += 1; viol += (math.gcd(K1, a[j + 2]) != math.gcd(n, a[j + 2]))
    print(json.dumps(dict(checks=checks, viol=viol)))
if __name__ == '__main__':
    main()
