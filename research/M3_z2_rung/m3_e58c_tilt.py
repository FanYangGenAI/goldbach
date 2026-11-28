"""探索性（非预注册）：实际脊柱上 θ_j（给定 a_j = n，n ∈ [14, 400]）的"相对位置"分布（20 个等宽段，合并不同的 n），
检验慢步极小性 S_{j−2} 造成的阿基米德倾斜是否有界。另外统计 c_j mod 2、mod 3 相对于 n 的局部偏差。"""
import sys, json, math, random
import gmpy2
from gmpy2 import mpz
from m3_e47_large_N import thue_cf

def main():
    rr = random.Random(20261128)
    N = gmpy2.next_prime(mpz(rr.getrandbits(1024)) | (mpz(1) << 1023))
    p = int(sys.argv[1]); S = int(sys.argv[2]); rng = random.Random(p + 29); lo = (N + p - 1) // p
    bins = [0] * 20; tot = 0; loc = {}
    for _ in range(S):
        n0 = mpz(rng.randrange(lo, N)); a, x = p, n0
        while a > 1 and a * x >= N:
            if a != p and 14 <= a <= 400:
                th = x / N  # gmpy2 mpq/mpfr 都可，这里用整数比较
                k = int((x * 20) // N); bins[min(k, 19)] += 1; tot += 1
                c = int(x * a // N)
                for r in (2, 3):
                    if a % r == 0:
                        d = loc.setdefault(r, [0] * r); d[c % r] += 1
            v = thue_cf(a, x, N); a, x = v, (a * x) % N
    dens = [round(b / (tot / 20), 3) for b in bins]
    print(json.dumps(dict(p=p, spines=S, samples=tot, rel_density_20bins=dens, max=max(dens), min=min(dens),
                          local_cj_mod_r_when_r_divides_n={r: [round(v / (sum(d) / r), 3) for v in d] for r, d in loc.items()})))

if __name__ == '__main__':
    main()
