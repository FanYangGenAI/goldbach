# 把空窗的必要超额定位到两个或三个素因子的合数

**R.2.5.8.5.4.1.8 · 2026-12-12 · 局部推导，待独立复核**

令 $N$ 为偶数，沿用[中心窗口和单位](goldbach_rough_shifts.md) $I=(2N/5,3N/5]$、$X=N/5$、$L=\log N$、$D_N=\mathfrak S(N)X/L^2$。仍按有序端点计数。用 $\Omega$ 按重数计算素因子个数。对固定 $u\in\{32/5,38/5\}$，记

$$
B_k=\{q\in I:P^-(q)>N^{1/u},\ \Omega(q)=k\},\quad
C_k=\sum_{q\in B_k}1_{\mathbb P}(N-q),\quad
Z_k=\mathfrak S(N)|B_k|/L.
$$

$C_1=G_N$ 与这两个截止的选择无关。$C_k$ 在 $k\ge u$ 时为零。

**结论。** 取 $u=32/5$。对每个充分大的偶数，

$$
C_1+C_2+C_3>2.7022D_N,\qquad
G_N=0\quad\Longrightarrow\quad
C_2+C_3>1.0894(Z_2+Z_3).
\tag{1}
$$

因而只需证明这个截止下 $C_2+C_3\le1.0894(Z_2+Z_3)$ 对每个充分大偶数成立，即可推出充分大范围的中心表示。这里没有证明所需上界。与原截止相比，统计范围和分母都变了，不能将 8.94% 与原来的 27.5% 直接比较。

## 1　分层基准

设 $b_1(u)=1$（$u\ge1$），$k\ge2$ 时 $b_k(u)=0$（$u\le k$），其余按下式递推。

$$
b_k(u)=\int_{k-1}^{u-1}b_{k-1}(t)\frac{dt}{t},\qquad
|B_k|=(b_k(u)+o(1))X/L.
\tag{2}
$$

证明如下。令 $w_k(q)$ 为 $q$ 在窗口中分成 $k$ 个大于 $y=N^{1/u}$ 的有序素因子的方式数除以 $k!$。在平方自由数上与指示函数相同。重因子的例外至多 $O(\sum_{r>y}N/r^2)=O(N/y)$。将每项乘以 $\log q=\sum_i\log r_i$，对称性允许只取最后一个素因子的对数并乘 $k$。固定前 $k-1$ 个因子，乘积为 $m$。当 $m\le 2N/(5y)$ 时，最后一个素因子的对数和由素数定理一致给出 $(1+o(1))X/m$。当 $2N/(5y)<m\le3N/(5y)$ 时只用 $O(X/m)$，固定其余因子后，某一个素因子落在有界倍数区间，其倒数和为 $O(1/L)$。其余各坐标的素数倒数和为 $O_u(1)$。$k=1$ 直接用素数定理。

用 $\log q=L+O(1)$，再由素数倒数和的 Mertens 公式取极限，变量 $v_i=u\log r_i/L$ 给出

$$
b_k(u)=\frac1{(k-1)!}\int_{v_i\ge1,\ \sum v_i\le u-1}\prod_{i<k}\frac{dv_i}{v_i}.
$$

沿边界 $\sum v_i=t$ 切片，消去最后一个变量，利用 $1=\sum v_i/t$ 和对称性，得到 (2)。因此 $Z_k/D_N=b_k(u)+o(1)$。

## 2　独立上界的分布输入

对 $k\ge2$ 及任意固定 $0<\theta<1/2$ 和 $A>0$，有

$$
\sum_{d\le N^\theta}\max_{(a,d)=1}
\left|\sum_{q\equiv a\bmod d}w_k(q)-\frac{W_k}{\varphi(d)}\right|
\ll_{u,\theta,A}N/L^A,\qquad W_k=\sum_q w_k(q).
\tag{3}
$$

这里使用 $w_k$，以免把重因子的逐模误差直接累加。以下列出证明以明确分布水平和主项。

先把主项分子换成与 $d$ 互素的权之和。恢复 $W_k$ 的总代价至多
$\sum_{r>y,\ r\ {\rm prime}}(N/r)\sum_{d\le N^\theta,r\mid d}1/\varphi(d)\ll NL/y$，
用到了 $\varphi(rj)\ge(r-1)\varphi(j)$ 和 $\sum_{j\le N}1/\varphi(j)\ll L$。后一个估计也可由 $j/\varphi(j)=\sum_{h\mid j}\mu^2(h)/\varphi(h)$ 求和得到。

将第一个因子 $r$ 和其余乘积 $m$ 各按相邻端点之比 $1+L^{-H}$ 分箱，其中 $H>A+5$ 固定。只保留完全落在 $rm\in I$ 的箱。边界箱只涉及两端总长 $O(NL^{-H})$ 的区间，每个整数总权至多 1。因此对所有模数的边界代价为 $O(NL^{1-H}+N^\theta)$。完整箱数是 $L$ 的固定次幂。

在每个完整箱中，$r\asymp R$ 是素数，$m\asymp M$ 的系数由其他因子的有序分解给出，绝对值有界。$RM\asymp N$ 且 $R,M\gg y$。特征正交展开中主特征项已扣除。对非主特征写 $d=fj$，其中 $f>1$ 为本原导子。两边系数都再限制与 $j$ 互素。把所得两个本原特征和记为 $U_\chi,V_\chi$。由于 $\varphi(fj)\ge\varphi(f)\varphi(j)$，在固定 $j$、$F\le f<2F$ 内，由 Cauchy 不等式和乘法大筛 [1]，该箱误差至多

$$
\frac1{\varphi(j)}\sum_{f\sim F}\frac1{\varphi(f)}
\sum_{\chi\bmod f}^{*}|U_\chi V_\chi|
\ll\frac{\sqrt{RM(R+F^2)(M+F^2)}}{F\varphi(j)} .
$$

相对于 $N/\varphi(j)$，右边为 $O(1/F+R^{-1/2}+M^{-1/2}+F/\sqrt N)$。故对 $F\ge L^B$，先选足够大的固定 $B$ 即可吸收箱数、导子分段和 $j$ 的求和。对 $1<f<L^B$，用 Siegel–Walfisz 定理 [1] 逐单位类求和，任意固定 $J$ 均有 $U_\chi\ll_{B,J}R/L^J+O(L)$。后一项为去除整除 $j$ 的素数的代价。$|V_\chi|\ll M$，每个 $f$ 的特征数至多 $\varphi(f)$，选足够大的 $J$ 即得 (3)。这里并未对两个相关的素数指示函数假设独立性。

## 3　交换筛选端点

固定 $k\ge2$。以 $q$ 的权 $w_k(q)$ 筛 $N-q$，只筛不整除 $N$ 的素数。对支持在这些素数上的平方自由 $d$，取 (3) 中的 $a=N\bmod d$，密度为 $1/\varphi(d)$。略去的素数只会放宽上界。取筛选截止 $z=N^{\theta/3}$，真素数端点都能通过。由[前稿第 2 节](goldbach_rough_shifts.md)的一维乘积与线性筛 [2]，$s=3$，$F(3)=2e^\gamma/3$，故

$$
C_k\le W_k\,\frac{e^{-\gamma}\mathfrak S(N)}{\log z}(F(3)+o(1))+O(N/y).
$$

先固定 $\theta$，再令 $\theta\uparrow1/2$，得到 $\limsup C_k/D_N\le4b_k(u)$。对 $k\ge4$ 求和即得独立的尾部上界。这里未使用 $C_k\le T_N$ 或 $G_N=0$。

另一方面，以真实素数 $p=N-q$ 为输入筛 $q$，用普通 Bombieri–Vinogradov 和线性筛下界，正如前稿式 (2)。两种截止都满足 $2<u/2<4$，故

$$
\liminf\frac{C_1+C_2+C_3}{D_N}
\ \ge\ 4\log(u/2-1)-4\sum_{k\ge4} b_k(u).
\tag{4}
$$

这里及全文极限均沿偶数。用 (2) 的分母上界和 (4) 的严格常数余量得到 (1)。

## 4　常数和检查

运行 [factor_sectors.py](factor_sectors.py)。每单位 200000 格，缩放 $10^{15}$，在每格上以分子的单调性和分母的反向端点给出两个有理界。对数下界用正项级数。判断均使用分数，表格按保守方向截取。

| $u$ | $b_2+b_3$ 上界 | $\sum_{k\ge4} b_k$ 上界 | (4) 右侧下界 | 空窗时 $(C_2+C_3)/(Z_2+Z_3)$ 最终严格大于 |
|---|---:|---:|---:|---:|
| $32/5$ | 2.48047 | 0.11290 | 2.7022 | 1.0894 |
| $38/5$ | 3.00282 | 0.26431 | 3.0612 | 1.0194 |

若额外采用[分段筛选](staged_sieve.md)的下界 $4.1658728$，第二行的比例可提高至 $1.035$。第一行完全不需要该输入。$N=10^6$ 时，按非降顺序枚举因子与逐个试除都得到第一行的分层数 $(2096,2978,1135,137,3,0)$，第二行 $(2096,3386,1714,366,42,2,0)$。该检验只核对计数约定。

**剩余问题。** 分层上界的系数 4 乘在小尾部上是有用的，直接乘在 $b_2+b_3$ 上则太大。需要一个能区分偶数个和奇数个素因子的额外输入，或另一种不经过这个比较的证明。本文未给出有效起点。

## 文献

1. K. Kedlaya，Notes on analytic number theory，[定理 16.2](https://kskedlaya.org/ant/chap-largesieve2.html)、[定理 10.11](https://kskedlaya.org/ant/chap-errorbounds2.html)和[定理 17.1](https://kskedlaya.org/ant/chap-bombieri.html)。只用固定对数幂范围的 Siegel–Walfisz，不使用有效常数。
2. K. Matomäki 与 S. Zuniga–Alterman，[Weighted sieves with switching](https://doi.org/10.1017/S0305004125000258)，式 (2.4)–(2.5) 及引理 2.5。本文把筛法用在上述中心窗口，不主张这些工具或常数具有文献优先权。
