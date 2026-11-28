"""探索性核对（非预注册）：第 72.6 节的接合层双曲线 b·Z ≡ y + ε_{j+2} − mε_{j+1} (mod m·a_{j+1})，
Z = m·c_{j+1} + K_{j+2}，b = a_{j+2}，m = a_{j+3}，y = c_{j+3}。"""
import random, json
from m3_e49_coprime import gen_seq, strings
rng = random.Random(5458); checks = viol = 0
for _ in range(200):
    t = rng.randint(4, 8); a = gen_seq(rng, t); S = strings(a, True)
    for j in range(0, t - 2):
        b, m = a[j + 2], a[j + 3]
        for (M, eps, c) in S:
            K = (m * c[j + 2] + c[j + 3] + eps[j + 2]) // b
            Z = m * c[j + 1] + K
            checks += 1
            viol += ((b * Z - (c[j + 3] + eps[j + 2] - m * eps[j + 1])) % (m * a[j + 1]) != 0)
print(json.dumps(dict(checks=checks, viol=viol)))
