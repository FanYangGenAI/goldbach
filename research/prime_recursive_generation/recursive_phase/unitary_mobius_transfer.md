# 粗数端点上从 Liouville 符号转移到单位 Möbius 符号

**R.2.5.8.5.4.1.12 · 2026-12-12 · 逐点转移引理，待独立复核**

沿用[有理参数改进](parity_threshold_optimized.md)，取

$$
b=8/87,\qquad c=1/3,\qquad y=N^b,\qquad z=N^{1/6}.
$$

写

$$
\lambda(n)=(-1)^{\Omega(n)},\qquad g(n)=(-1)^{\omega(n)},
$$

其中 $\Omega$ 按重数计算素因子，$\omega$ 只计算不同素因子。$g$ 通常称为
单位 Möbius函数。本文只作函数替换，不引用任何关于 $g$ 的加法表示来
推断素数表示。

## 1　逐点平方因子界

对任意 $Y\ge2$，

$$
\#\{1\le n\le N:P^-(n)>Y, \lambda(n)\ne g(n)\}
\le N\sum_{r>Y}\frac1{r^2}
\le \frac{N}{Y-1}.
\tag{1}
$$

第一个和只需对素数 $r$ 求和，写成全部整数只会放大上界。若
$\lambda(n)\ne g(n)$，则 $\Omega(n)-\omega(n)$ 为奇数，特别地某个素数
$r$ 满足 $r^2\mid n$。粗数条件再给出 $r>Y$。对每个 $r$，至多
$\lfloor N/r^2\rfloor\le N/r^2$ 个正整数不超过 $N$ 且被 $r^2$ 整除。最后使用
$\sum_{m>Y}m^{-2}\le1/(Y-1)$。这证明 (1)，并且对每个 $N$ 单独成立。

## 2　两个带符号和的替换

令 $H_1,H_2,H$ 与上一节点完全相同。定义

$$
H_1^{(g)}=\sum_{q\in\mathcal T}W(q)g(q),\qquad
H_2^{(g)}=\sum_{q\in\mathcal V}g(N-q),\qquad
H^{(g)}=H_1^{(g)}-\tfrac12H_2^{(g)}.
$$

在 $q\in\mathcal T$ 上，$P^-(q)>y$。又因 $q<N$，有
$\Omega(q)<1/b=87/8$，所以 $\Omega(q)\le10$ 且
$|W(q)|\le1+\Omega(q)/2\le6$。由 (1)，

$$
|H_1-H_1^{(g)}|\le12\frac{N}{N^b-1}.
\tag{2}
$$

在 $q\in\mathcal V$ 上，$p=N-q$ 满足 $P^-(p)>z$。忽略对 $q$ 的限制并
再次使用 (1)，得到

$$
|H_2-H_2^{(g)}|\le2\frac{N}{N^{1/6}-1}.
\tag{3}
$$

Goldbach 奇异级数满足一致下界
$\mathfrak S(N)\ge2\prod_{r>2}(1-(r-1)^{-2})>0$。因此

$$
D_N\gg N/\log^2N,\qquad H-H^{(g)}=o(D_N)
\tag{4}
$$

一致地沿所有偶数 $N\to\infty$ 成立。这里没有对符号作随机性假设。

## 3　新的等价充分目标

上一节点证明

$$
2G_N+H>0.3697D_N.
$$

结合 (4)，对任意固定 $\varepsilon>0$，每个充分大的偶数都满足

$$
2G_N+H^{(g)}>(0.3697-\varepsilon)D_N.
\tag{5}
$$

特别地，如果能独立证明

$$
H^{(g)}\le0.36D_N
\tag{6}
$$

对所有充分大偶数成立，则取例如 $\varepsilon=10^{-4}$，可推出
$G_N>0.0048D_N$，从而得到充分大范围的中心 Goldbach 表示。有限范围和
有效起点仍须另行处理。

## 4　现有单位 Möbius 结果能做什么

最新的单位 Möbius加法结果证明，对每个充分大整数，四种无条件符号模式
各至少出现 $N/(128\log^3N)$ 次，并给出几乎所有目标上的四分之一渐近。
这说明 $g$ 比 $\lambda$ 已有更强的逐点加法理论。不过该定理统计全部
$1\le a<N$，没有要求一端为素数、两端为粗数，亦不带 Chen 权 $W$。
其 $N/\log^3N$ 下界也比当前自然尺度 $D_N\asymp N/\log^2N$ 小一个
对数因子。因此不能直接推出 (6)。

Liouville 函数现有的无条件逐点卷积结论只排除了
$|\sum_{n<N}\lambda(n)\lambda(N-n)|=N-1$ 的极端情形。更强的每种符号模式
定量下界目前仍需要 GRH。即使这些无权结果成立，它们也没有当前支持
限制。故本文的转移是严格的降维步骤，还不是对 (6) 的证明。

## 5　下一步的可检验方向

单位 Möbius方法使用最小的不整除 $N$ 的奇素数和乘法恒等式，产生逐点
$N/\log^3N$ 的符号模式下界。下一步应检查这些映射是否能在以下集合内
保持足够多元素：

$$
P^-(q)>N^{8/87},\qquad P^-(N-q)>N^{1/6},\qquad q\in(2N/5,3N/5].
$$

如果映射引入固定小素因子，它会立即离开粗数支持，不能用于 (6)。只有
在保留上述支持和权重后得到 $N/\log^2N$ 尺度的单侧不等式，才会推进
父目标。

## 文献

1. A. P. Mangerel，
[On a Goldbach-type problem for the Liouville function](https://arxiv.org/abs/2404.12117)，
定理 1.2 的非极端卷积结论。
2. A. P. Mangerel，
[On Shusterman's Goldbach-type problem for sign patterns of the Liouville function](https://arxiv.org/abs/2412.17199)，
GRH 下的逐点符号模式结果。
3. [A Goldbach-Type Problem for the Unitary Möbius Function](https://arxiv.org/abs/2611.10499)，
定理 1.5、1.7。这里只引用其结论来界定下一步，不把无支持限制的结果
移植到粗数集合。
