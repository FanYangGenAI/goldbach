"""探索性（非预注册）：引理 W_R 主项的数值准确度（纯算术，随机 w 与 n，含 q | n 的情形）。"""
import random, json, math
def main():
    rng = random.Random(6062); out = []
    for m in (200, 1000, 3000):
        for q in (5, 7):
            A = int(1.8 * m) + 11; Q = q * m
            bs = [b for b in range(m + 1, A) if math.gcd(b, A * Q) == 1]
            tot_lhs = tot_main = 0.0
            for _ in range(40):
                n = rng.randrange(2, 2 * m) * (q if rng.random() < 0.3 else 1)
                while math.gcd(n, m) != 1: n += 1
                w = rng.randrange(Q); J0 = -rng.randint(0, 1) * m
                good = [b for b in bs if math.gcd(b, n) == 1]
                lhs = sum(1 for b in good if ((w * pow(b, -1, Q)) % Q - J0) % Q <= m)
                tot_lhs += lhs; tot_main += (m + 1) / Q * len(good)
            out.append(dict(m=m, q=q, rel_dev=round(tot_lhs / tot_main - 1, 4)))
    print(json.dumps(out))
if __name__ == '__main__':
    main()
