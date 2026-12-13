# 当前单交换区域下 Chen 线性权重的斜率障碍

**R.2.5.8.5.4.1.15 · 2026-12-12 · 严格、受限结论**

[有理参数改进](parity_threshold_optimized.md)使用

$$
W(q)=1-\frac12a(q),\qquad
a(q)=\sum_{N^b<r\le N^{1/3}}v_r(q),\qquad b=8/87.
$$

本文检验在保持同一个三因子交换区域 $\mathcal B$、$\mathcal V$ 时，能否
只把斜率 $1/2$ 改成别的常数来提高充分阈值。

## 1　一般线性权重

对 $1/2\le\theta\le1$ 定义

$$
W_\theta(q)=1-\theta a(q),\qquad
T_\theta=\sum_{q\in\mathcal T}W_\theta(q),\qquad
H_{1,\theta}=\sum_{q\in\mathcal T}W_\theta(q)\lambda(q).
$$

若 $q$ 有奇数个素因子且 $W_\theta(q)>0$，则只有以下两种可能。

1. $q$ 为素数，此时权为 1。
2. $q$ 恰含三个素因子，并且只有一个因子落在
   $(N^b,N^{1/3}]$，此时权为 $1-\theta$，且 $q\in\mathcal B$。

事实上，三因子情形至少有一个因子落在该区间。若有两个，则
$W_\theta\le1-2\theta\le0$。若 $\Omega(q)\ge5$，至多两个因子能大于
$N^{1/3}$，故 $a(q)\ge3$ 且 $W_\theta<0$。重因子按重数计算，不改变结论。

因此有精确组合不等式

$$
T_\theta-H_{1,\theta}
\le2G_N+2(1-\theta)B.
$$

结合原来的 $2B\le V-H_2$，得到

$$
2G_N+H_{1,\theta}-(1-\theta)H_2
\ge T_\theta-(1-\theta)V.
\tag{1}
$$

若 $\theta<1/2$，含三个素因子且 $a(q)=2$ 的位置仍有正权，却不属于当前
交换区域 $\mathcal B$。所以同一逐项支配不再成立，必须另加一个交换区域
或新的上界。本文不排除这种扩展，只说明它已不是“只调斜率”。

## 2　解析常数严格随斜率下降

沿用上一节点的记号

$$
\begin{aligned}
A_b&=\frac{e^{-\gamma}}b f\!\left(\frac1{2b}\right),\\
J_b&=\int_b^{1/3}
 \frac{e^{-\gamma}}bF\!\left(\frac{1/2-x}{b}\right)\frac{dx}{x},\\
\beta_b&=\int_b^{1/3}\frac{\log(2-3x)}{x(1-x)}\,dx.
\end{aligned}
$$

普通线性筛和同一个交换上筛给出

$$
\liminf\frac{
2G_N+H_{1,\theta}-(1-\theta)H_2}{D_N}
\ge K_b(\theta),
\qquad
K_b(\theta)=A_b-\theta J_b-4(1-\theta)\beta_b.
\tag{2}
$$

这里没有加入新的分布假设。关键是 $J_b>4\beta_b$。标准线性上筛函数
满足

$$
s e^{-\gamma}F(s)\ge2.
$$

令 $s=(1/2-x)/b$，则 $J_b$ 的被积函数至少为

$$
\frac{2}{x(1/2-x)}=\frac4{x(1-2x)}.
$$

而对 $0<x<1/3$，

$$
\frac{1-x}{1-2x}>1>\log2\ge\log(2-3x).
$$

故逐点严格有

$$
\frac4{x(1-2x)}
>
\frac{4\log(2-3x)}{x(1-x)},
$$

积分即得 $J_b>4\beta_b$。所以

$$
K_b'(\theta)=4\beta_b-J_b<0.
$$

## 3　结论与返回条件

在当前只处理 $a(q)=1$ 三因子区域的架构内，$\theta=1/2$ 是
$[1/2,1]$ 上唯一使认证常数最大的线性斜率。增大斜率会严格削弱
0.3697 阈值，减小斜率则必须引入此前未控制的 $a(q)=2$ 三因子区域。

这不是 Goldbach 证明，也没有否定非线性权重、多交换区域或新的奇偶
输入。它严格排除了“保持其余证明不变，只优化 Chen 权斜率”这一子路线。

## 文献输入

只使用标准一维线性筛函数的性质
$s e^{-\gamma}F(s)\ge2$。其归一化和时滞方程与
[分段筛选](staged_sieve.md)及
[Matomäki–Zuniga-Alterman 的 weighted sieve](https://doi.org/10.1017/S0305004125000258)
中采用的约定相同。其余步骤为本文的逐项组合推导。
