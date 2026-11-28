"""探索性（非预注册）：头部筛权重 h(c) 是否近似为"局部筛"（只看 R_j、R_{j−1} 两层）乘一个常数。
h(c) = #{头部 ε_0..ε_j : 从 c_{j+1} = c 反向得到的路径满足全部约化条件 gcd(K_i, a_{i+1}) = 1（i ≤ j）}；
h_loc(c) = Σ_{ε_j, ε_{j−1}} 1[R_j]·1[R_{j−1}] × 2^{j−1}（更深层的条件换成常数）。报告 h/h_loc 的变异系数。"""
import random, json, math
from m3_e49_coprime import gen_seq

def head_paths(a, j, c):
    """枚举 ε_0..ε_j，返回 (ε 元组, 每层 R_i 是否成立的列表 i = j..0)"""
    out = []
    for e in range(2 ** (j + 1)):
        eps = [(e >> i) & 1 for i in range(j + 1)]
        cc = c; oks = []
        for i in range(j, -1, -1):
            ci = ((-cc - eps[i]) * pow(a[i + 1], -1, a[i])) % a[i]
            K = (a[i + 1] * ci + cc + eps[i]) // a[i]
            oks.append(math.gcd(K, a[i + 1]) == 1)
            cc = ci
        out.append(oks)
    return out

def main():
    rng = random.Random(5561); res = []
    while len(res) < 25:
        t = rng.randint(6, 9); a = gen_seq(rng, t); j = rng.randint(3, t - 2)
        if a[j + 1] < 20: continue
        hs = []; hl = []
        for c in range(1, a[j + 1] - 1):
            P = head_paths(a, j, c)
            h = sum(1 for oks in P if all(oks))
            loc = sum(1 for oks in P if oks[0] and oks[1]) / 2 ** (j - 1) * 2 ** (j - 1)  # 两层都成立的路径数
            hs.append(h); hl.append(loc)
        # 用总体比例把 h_loc 归一化到 h 的均值
        pairs = [(h, l) for h, l in zip(hs, hl) if l > 0]
        lam = sum(h for h, _ in pairs) / sum(l for _, l in pairs)
        ratios = [h / (lam * l) for h, l in pairs]
        mu = sum(ratios) / len(ratios); sd = math.sqrt(sum((r - mu) ** 2 for r in ratios) / len(ratios))
        # 对照：不用局部筛时 h 本身的变异系数
        mh = sum(hs) / len(hs); sdh = math.sqrt(sum((h - mh) ** 2 for h in hs) / len(hs))
        res.append(dict(j=j, a_j1=a[j + 1], cv_h_over_local=round(sd / mu, 3), cv_h=round(sdh / mh, 3),
                        zero_h_with_local_pos=sum(1 for h, l in pairs if h == 0)))
    print(json.dumps(dict(n=len(res), mean_cv_ratio=round(sum(r['cv_h_over_local'] for r in res) / len(res), 3),
                          mean_cv_h=round(sum(r['cv_h'] for r in res) / len(res), 3), detail=res)))

if __name__ == '__main__':
    main()
