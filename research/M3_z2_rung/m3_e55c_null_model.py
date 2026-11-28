"""探索性（非预注册）：E55b 的零模型对照。把 i ≤ j − 2 各层的约化条件换成按节点独立的 Bernoulli(p_i)
（p_i 为该层的经验成功率；节点 = (层, 该层以上的 ε 前缀)，共享前缀的路径共享结果），
再算 h_null/h_loc 的变异系数，与真实的 h/h_loc 比较。"""
import random, json, math
from m3_e49_coprime import gen_seq
from m3_e55b_local_sieve import head_paths

def cv(xs):
    m = sum(xs) / len(xs); return math.sqrt(sum((x - m) ** 2 for x in xs) / len(xs)) / m

def main():
    rng = random.Random(5561); nrng = random.Random(99); out = []
    while len(out) < 25:
        t = rng.randint(6, 9); a = gen_seq(rng, t); j = rng.randint(3, t - 2)
        if a[j + 1] < 20: continue
        data = {c: head_paths(a, j, c) for c in range(1, a[j + 1] - 1)}
        # 各层经验成功率（oks[k] 对应层 i = j − k）
        L = j + 1; succ = [0] * L; tot = [0] * L
        for P in data.values():
            for oks in P:
                for k in range(L):
                    tot[k] += 1; succ[k] += oks[k]
        p = [s / tt for s, tt in zip(succ, tot)]
        real = []; null = []
        for c, P in data.items():
            loc = [all(oks[:2]) for oks in P]
            nl = sum(loc)
            if nl == 0: continue
            h = sum(1 for oks in P if all(oks))
            # 零模型：节点 (k, ε 前缀) 的结果独立抽样；路径索引 e 的二进制给出 ε_0..ε_j，层 k 对应 ε_{j−k}
            memo = {}
            hn = 0
            for e, oks in enumerate(P):
                if not loc[e]: continue
                ok = True
                for k in range(2, L):
                    i = j - k
                    key = (k, e >> i)  # ε_i..ε_j 决定该层节点
                    if key not in memo: memo[key] = nrng.random() < p[k]
                    if not memo[key]: ok = False; break
                hn += ok
            real.append((h, nl)); null.append((hn, nl))
        lam_r = sum(h for h, _ in real) / sum(l for _, l in real)
        lam_n = sum(h for h, _ in null) / max(1, sum(l for _, l in null))
        if lam_n == 0: continue
        out.append(dict(j=j, a_j1=a[j + 1], cv_real=round(cv([h / (lam_r * l) for h, l in real]), 3),
                        cv_null=round(cv([h / (lam_n * l) for h, l in null]), 3)))
    print(json.dumps(dict(n=len(out), mean_cv_real=round(sum(o['cv_real'] for o in out) / len(out), 3),
                          mean_cv_null=round(sum(o['cv_null'] for o in out) / len(out), 3), detail=out)))

if __name__ == '__main__':
    main()
