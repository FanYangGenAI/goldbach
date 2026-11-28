"""探索性核对（非预注册）：第 73.12 节的同余 K_j^{−1} ≡ a_j·b·n′^{−1} (mod a_{j+1})，n′ = ε_j·b − c_{j+2} − ε_{j+1}，b = a_{j+2}。"""
import random, json, math
from m3_e49_coprime import gen_seq, strings
def main():
    rng = random.Random(5994); checks = viol = skip = 0
    for _ in range(200):
        t = rng.randint(3, 8); a = gen_seq(rng, t)
        for (M, eps, c) in strings(a, True):
            for j in range(0, t - 1):
                A, b = a[j + 1], a[j + 2]
                Kj = (A * c[j] + c[j + 1] + eps[j]) // a[j]
                n1 = eps[j] * b - c[j + 2] - eps[j + 1]
                if math.gcd(Kj, A) != 1 or math.gcd(n1, A) != 1: skip += 1; continue
                checks += 1; viol += (pow(Kj, -1, A) - a[j] * b * pow(n1, -1, A)) % A != 0
    print(json.dumps(dict(checks=checks, viol=viol, skipped_nonreduced=skip)))
if __name__ == '__main__':
    main()
