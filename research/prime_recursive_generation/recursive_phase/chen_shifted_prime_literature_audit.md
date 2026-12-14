# 新的移位素数乘法函数结果对 signed switching 的适用性审计

**R.2.5.8.5.4.1.46 · 2026-12-14 · PROVED applicability audit**

CHENFAMILYHL 条件性关闭了把所有端点层正化后分别上界的统一权路线。
剩余方向必须直接利用 Liouville/单位 Möbius 符号。本文核对 2026 年最新
的“移位素数上的乘法函数”结果，判断它们能否无循环地控制当前
$H_1,H_2$ 或 $Q_t$。

## 1　当前所需量词与支持

当前中心为每个充分大偶数 $N$，变量位于

$$
q,p=N-q\in(2N/5,3N/5],                                   \tag{1}
$$

并带有至少一种支持限制

$$
P^-(q)>N^{8/87},\qquad P^-(p)>N^{1/6}.                    \tag{2}
$$

$H_1$ 还要求 $p$ 为素数并带 Chen 权，$H_2$ 则要求 $q$ 落在指定三素因子
扇区。需要的结论必须对**每个** $N$ 成立，误差尺度至多
$o(D_N)$，其中 $D_N\asymp N/\log^2N$。平均移位、固定移位或只到
$N^{o(1)}$ 的粗数条件都不能自动满足这些量词。

## 2　Hughes 2026 定理的精确范围

Scott D. Hughes, *Two-point Chowla and multiplicative functions at shifted
primes*, arXiv:2612.15815（2026-12-09）证明：

1. 对**固定**整数仿射式 $a_1n+b_1,a_2n+b_2$，其中系数和截距不随
   $x$ 改变，得到二点 Möbius/Liouville 抵消；
2. 对**固定非零**移位 $\nu$，有
   $\sum_{p\le x}\lambda(p+\nu)\ll_{\nu,\eta}
   \pi(x)(\log x)^{-1/2+\eta}$，Möbius 同样成立；
3. 其粗数符号等分结论允许的截止 $Z_0$ 满足

$$
\log Z_0\le(\log x)^{1/2-2\eta}.                          \tag{3}
$$

该文的核心是把移位素数和与预筛 Cramér 模型比较，再用 determinant
method 控制 Type II 项。这确实是无条件打破固定移位奇偶障碍的新输入。

## 3　不能直接用于当前中心问题的三个严格原因

### 3.1　移位随尺度增长

把当前和写成素数变量 $p$ 后，另一端是 $N-p$。这相当于仿射式截距
$b=N$，并且斜率为 $-1$；当 $N\asymp x$ 时，截距随 $x$ 同阶增长。
Hughes 定理的隐含常数允许依赖固定的 $a_i,b_i$ 或 $\nu$，没有给出
$|\nu|\asymp x$ 的一致性。因此不能逐个代入 $\nu=N$ 后令 $N\to\infty$。

### 3.2　粗数截止相差一个幂次

由 (3)，

$$
Z_0\le\exp\{(\log x)^{1/2-2\eta}\}=x^{o(1)}.              \tag{4}
$$

而 (2) 需要 $Z_0=x^{8/87}$ 或 $x^{1/6}$，其对数分别是
$(8/87)\log x$、$(1/6)\log x$。二者最终严格大于
$(\log x)^{1/2-2\eta}$。所以该文的 rough-sign 等分结论不覆盖当前支持；
这不是常数微调能够修复的缺口。

### 3.3　缺少“每个中心”量词和三因子权

Lichtman 2020 及 Lichtman--Teräväinen 2021 的 Hardy--Littlewood--Chowla
结果允许移位增长，但结论是在 $h\le H$ 上平均，只排除 $o(H)$ 个异常
移位。它们不能排除无限稀疏的坏偶数。Hughes 的固定移位结论则不平均，
但不带当前 $q=rst$ 扇区、Chen 权或两个多项式粗数截止。删除这些支持
之外的项并非 $o(D_N)$，不能由全区间抵消推出受限和抵消。

## 4　Lü--Wang--Wu 结果也不补足缺口

Lü, Wang, Wu, *On the Hardy--Littlewood--Chowla conjecture*,
arXiv:2610.20242，证明固定移位

$$
\sum_{p\le x}\mu(p+2)=o(\pi(x)).                          \tag{5}
$$

其 sifted Vaughan 分解和 determinant 方程是重要技术进展，但公开定理的
移位是固定的 $2$，也没有 (1)--(2) 的增长截距、中心窗和多项式粗数支持。
故 (5) 同样不能作为当前逐偶数 signed switching 的黑盒输入。

## 5　二次 Chen 权是更直接但尚未闭合的新入口

Wang, Zhu, Song, *The (1 + 1.745928) Bound in Goldbach's Problem via a
Quadratic Refinement of Chen's Weight*, arXiv:2612.04863（2026-12-03）提出
与当前路线更接近的非线性权。其阈值为

$$
\alpha=9/100,\quad\beta=31/200,\quad d_0=25/128,\quad
\sigma=29/125,\quad\tau=29/100,
$$

并在中间带 $[\beta,d_0)$ 的素因子占用数 $v_2$ 上加入
$\binom{v_2}{2}$。预印本的主定理声称对每个充分大偶数给出正比例的
$N=p+rq$，其中 $p,q$ 为素数，$r=1$ 或素数，且
$r\le q^{0.745928}$；证明使用 Lichtman 超平方根分布、标记三卷积分解和
四标记 Buchstab 展开。其有理证书给出

$$
L>5.20025515,\qquad J<0.473563690,\qquad K<6.78273257.     \tag{7}
$$

这项工作具有两点直接意义：

1. $\binom{v_2}{2}$ 是依赖因子扇区的二次权，确实不属于
   CHENFAMILYHL 已关闭的统一 $(1,t,0)$ 族；所以“返回非线性扇区权”有
   新的实质依据。
2. 其结论仍是 prime+$P_2$，允许 $r>1$，没有把半素数端点消成素数端点。
   对本项目而言，这主要加强 $E_0,E_1$ 型层的结构控制，并不直接给出
   $G_N>0$。

适用性上还有两个缺口。第一，预印本的最终计数不是当前中央窗和
$H_1-H_2/2$ 的带符号上界。第二，它验证的是特定三卷积恢复后对
Lichtman Proposition 5.2 的假设；没有给出 CHENV3SWITCHLIT 所缺的
switched $P_3$--$P_3$ 序列 A4/A5。因此不能把 (7) 当作当前双端相关已证。
其 Lean 声明是相对于所引用解析定理的形式验证，外部定理的适用性仍须
逐项人工核对；本文只登记预印本的明确命题，不把“形式验证”扩大解释为
本项目所需命题也已验证。

## 6　结论与可检验的返回条件

**严格审计结论：** 上述新定理均不能直接推出当前 $H_1,H_2$ 的
$o(D_N)$ 控制；若直接引用，会把“固定参数”偷换成“参数与尺度同阶增长”，
或把 $N^{o(1)}$ 粗数截止偷换成固定幂截止。平均移位结果还会留下未排除
的稀疏偶数，不能完成强 Goldbach 的全称量词。

但 Hughes 与 Lü--Wang--Wu 的 determinant/parity-conjugacy，以及
Wang--Zhu--Song 的二次扇区权，给出两个实质返回条件。其一是重新证明
Type II 比较在

$$
|\nu|\asymp x,\quad p,N-p\asymp x,\quad
P^-(q)>x^{8/87},\quad P^-(p)>x^{1/6}                     \tag{6}
$$

下对截距一致，并允许 $q=rst$ 的 dyadic 三卷积系数。其二是把二次占用
权嵌入当前中央窗的 $H_1,H_2$，同时证明它产生的 switched 序列 A4/A5，
而不是只恢复 prime+$P_2$。只有达到 (6) 且误差 $o(x/\log^2x)$，才可能
为当前 signed switching 提供非循环输入。本文只定位适用性与缺口，
没有证明这种扩展，也没有证明强哥德巴赫猜想。

## 文献

1. S. D. Hughes, [*Two-point Chowla and multiplicative functions at shifted
   primes*](https://arxiv.org/abs/2612.15815), arXiv:2612.15815.
2. G. Lü, Z. Wang, J. Wu,
   [*On the Hardy--Littlewood--Chowla conjecture*](https://arxiv.org/abs/2610.20242),
   arXiv:2610.20242.
3. J. D. Lichtman,
   [*Averages of the Möbius function on shifted primes*](https://arxiv.org/abs/2009.08969),
   arXiv:2009.08969.
4. J. D. Lichtman, J. Teräväinen,
   [*On the Hardy--Littlewood--Chowla conjecture on average*](https://arxiv.org/abs/2111.08912),
   arXiv:2111.08912.
5. J. Wang, T. Zhu, X. Song,
   [*The (1 + 1.745928) Bound in Goldbach's Problem via a Quadratic Refinement
   of Chen's Weight*](https://arxiv.org/abs/2612.04863), arXiv:2612.04863.
