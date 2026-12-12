# 带符号充分阈值的有理参数改进

**R.2.5.8.5.4.1.11 · 2026-12-12 · 严格常数改进，待独立复核**

沿用[上一节点](parity_threshold.md)的定义和证明，只把粗筛截止从

$$
b=1/11
$$

改为

$$
b=8/87,\qquad c=1/3.
$$

权重仍为

$$
W(q)=1-\frac12\sum_{N^b<r\le N^c}v_r(q).
$$

相应的 $\mathcal T,\mathcal B,\mathcal V,H_1,H_2$ 均按这个新 $b$ 定义，且
$H=H_1-H_2/2$。这里没有改变中心窗口、交换筛选截止 $N^{1/6}$ 或
$D_N=\mathfrak S(N)N/(5\log^2N)$。

## 1　结论

对每个充分大的偶数 $N$，

$$
\boxed{2G_N+H>0.3697D_N.}
\tag{1}
$$

因此，若能独立证明 $H\le0.36D_N$，则

$$
G_N>0.00485D_N.
$$

这仍是条件性收缩，并没有证明所需的带符号上界。与上一节点的
$0.369D_N$ 相比，严格余量有所增加，证明结构和未解障碍没有变化。

## 2　组合不等式不随参数改变

因为 $c=1/3$，$q<N$ 至多含两个大于 $N^c$ 的素因子。若 $\Omega(q)=3$
且 $W(q)>0$，则恰有一个素因子落在 $(N^b,N^c]$，另两个大于 $N^c$，
因而该项属于 $\mathcal B$ 且权为 $1/2$。若 $\Omega(q)\ge5$ 为奇数，
至少三个素因子不超过 $N^c$，故 $W(q)\le-1/2$。重复素因子按重数计，
不改变这两个判断。因此上一节点的精确不等式仍成立：

$$
2G_N+H\ge T_W-\tfrac12V.
\tag{2}
$$

这一步没有使用 $G_N>0$，也没有假设 Liouville 符号平均为零。

## 3　一般常数及本参数

普通 Bombieri–Vinogradov 定理和一维线性筛给出

$$
\liminf\frac{T_W}{D_N}\ge A_b-\frac12J_b,
$$

其中

$$
\begin{aligned}
A_b&=\frac{e^{-\gamma}}b f\!\left(\frac1{2b}\right),\\
J_b&=\int_b^{1/3}
 \frac{e^{-\gamma}}bF\!\left(\frac{1/2-x}{b}\right)\frac{dx}{x}.
\end{aligned}
$$

交换端点的三因子区域只改变下积分端点，其体积常数为

$$
\beta_b=\int_b^{1/3}\frac{\log(2-3x)}{x(1-x)}\,dx.
$$

同一乘法大筛论证和截止为 $N^{1/6}$ 的上筛给出

$$
\limsup V/D_N\le4\beta_b.
$$

故

$$
\liminf\frac{2G_N+H}{D_N}
\ge A_b-\frac12J_b-2\beta_b.
\tag{3}
$$

这些公式与原始文献中 Chen 权下筛主项减去一半上筛积分的形式一致。
文献的线性筛引理使用同一对标准函数 $f,F$。本文仍只把该工具用于当前
中心窗口，未引用文献应用部分的存在性结论。

## 4　向外取整的有理数复算

运行 [parity_threshold_optimized.py](parity_threshold_optimized.py)。程序复用
[staged_sieve_bounds.py](staged_sieve_bounds.py) 对
$s e^{-\gamma}f(s)$ 和 $s e^{-\gamma}F(s)$ 的有理区间递推。默认每单位
240000 格，外层积分 80000 格。因为

$$
bK=16n,\qquad K/3=58n,\qquad K=174n,
$$

全部积分端点均为整数。程序验证

$$
\begin{aligned}
A_b&>6.1026,\\
J_b&<9.3022,\\
\beta_b&<0.54091,\\
A_b-J_b/2-2\beta_b&>0.3697.
\end{aligned}
$$

最后一行直接用未截短分数计算。$J_b$ 的每个网格用归一化上筛函数的
单调性及分母下界向上取整。$\beta_b$ 用
$\log z=2\operatorname{atanh}((z-1)/(z+1))$ 的正项级数和几何尾界向上取整。
由 (2)、(3) 并给渐近误差留下固定余量，得到 (1)。

参数 $8/87$ 来自浮点扫描后的简单有理点。扫描只用于选点，不用于证明
最优性。本文只主张该点严格优于上一节点已经认证的常数。

## 5　剩余障碍

需要对每个充分大偶数逐点证明

$$
H_1-\tfrac12H_2\le0.36D_N.
$$

$H_1$ 本身含有真素数对贡献 $-G_N$，所以任何使用 $G_N$ 正下界的估计
都会循环。现有的单端余数分布和合数分层上界无法控制该符号组合，
[奇偶反模型](parity_blocks.md)已经说明这一点。

## 文献输入

K. Matomäki 与 S. Zuniga–Alterman，
[Weighted sieves with switching](https://doi.org/10.1017/S0305004125000258)，
式 (2.4)–(2.5)、引理 2.5 及第 6 节中的 Chen 权积分。本文的参数和常数
由上述中心窗口重新计算。
