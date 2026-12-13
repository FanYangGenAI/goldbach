# 五因子层的 Type II 系数覆盖与剩余假设

**R.2.5.8.5.4.1.28 · 2026-12-13 · 严格分解/文献适用性修正**

上一节点把 Maynard--Lichtman 的超平方根结果概括为“只分布素数，因而
不能用于受限 $P_3$ 序列”。这对论文的最终主定理是正确的，但作为技术
工具的判断过强：Maynard 的 Proposition 5.1 本身是一般双线性卷积的
Type II 估计。本节点精确记录它已覆盖的**系数形状**以及尚未满足的
假设；不把形状匹配误报为分布定理已经成立。

## 1　Dyadic $P_3$ 块的严格双线性分解

考虑上一节点的交换端点

$$
q=rst\asymp N,\qquad
N^{8/87}<r\le N^{1/3}<s\le t,
$$

并把 $r,s,t$ 分别限制在 dyadic 区间 $R,S,T$。对固定块，令

$$
\alpha_n=\mathbf 1_{n\ {\rm prime}}\mathbf 1_{n\sim R},
\qquad
\beta_m=
\sum_{\substack{m=st\\s\sim S,\ t\sim T\\s,t\ {\rm prime}}}1.
\tag{1}
$$

则该块的 $q$-系数精确为卷积

$$
c_q=\sum_{nm=q}\alpha_n\beta_m.                 \tag{2}
$$

其中 $|\beta_m|\le\tau_2(m)$，而素数指标 $\alpha$ 满足经典
Siegel--Walfisz 条件；在此尺度还满足 Maynard 所要求的
$P^-(n)\ge z_0$。乘积窗、$s\le t$ 以及 dyadic 端点可分别放入区间
条件和系数定义中，不破坏式 (2) 或除数函数上界。因此这不是把 $P_3$
“当成素数”，而是把它写成 Proposition 5.1 允许的
$\alpha*\beta$ 系数形状。

若

$$
r=N^{\rho+o(1)},\qquad \frac1{10}\le\rho\le\frac13,
\tag{3}
$$

则 $\alpha$ 变量正落在 Maynard 对 $x\asymp N$ 所指出的关键 Type II
区间 $[x^{1/10},x^{1/3}]$。故上一节点“冻结两因子后剩余素数长度小于
$N^{3/5}$”并不是排除此块的有效理由：Proposition 5.1 分布的是整个
卷积 $nm\asymp N$，并不要求单个素数变量本身长于模数水平。

严格地说，由当前下界 $\rho>8/87$，式 (3) 尚未直接覆盖的最小因子带为

$$
\frac8{87}<\rho<\frac1{10},\qquad
\frac1{10}-\frac8{87}=\frac7{870}=0.00804597\ldots .
\tag{4}
$$

式 (4) 只量化当前选择 $\alpha=\mathbf 1_r$ 时的系数区间缺口；Maynard
文中说明较小变量可结合除数函数估计处理，但其 Proposition 5.2 并未
直接陈述带两个素数指标的当前块，所以这里不宣称该窄带已经覆盖。

## 2　为什么仍不能直接引用 Proposition 5.1

系数形状匹配还缺少两个独立假设。

### 2.1　外层模权并未证明三重良好可因子化

Proposition 5.1 要求 $\lambda_d$ 是 level
$N^{3/5-O(\varepsilon)}$ 的 **triply well-factorable weight**。当前
$d=s_1s_2s_3$ 只是一次自然的三因子表示，并带有排序、Buchstab 截止和
余下辅因子的耦合条件。三重良好可因子化要求对允许的每个
$D=D_1D_2D_3$ 都有相应的卷积分解；“某个 $d$ 恰有三个已暴露因子”不
推出这一性质。因此尚不能把当前 $V_5$ 模权代入该命题。

### 2.2　Maynard 2020 固定余类，不对 $a=N$ 一致

该论文在记号约定中明确把余类 $a$ 视为固定整数，并允许隐常数依赖
$a$。当前同余为 $q\equiv N\pmod d$，余类随主尺度增长，故
Proposition 5.1 的原文版本不能逐点一致地用于所有偶数 $N$。

Lichtman 2023 的后续工作给出了 $|a|<x^{1+\varepsilon}$ 范围的一致估计，
并把 $a=x$ 用于 Goldbach 上界；这说明“增长余类”不是原则性死路。
但其 Goldbach 应用使用论文专门分解的线性筛权，而且论文也明确指出
这些权并非简单地满足三重良好可因子化。要用于当前 $V_5$ 权，仍须逐条
核对其更精细的 support-factorization 条件，不能只引用最终 Goldbach
上界。

## 3　本轮严格结论

本节点修正上一轮过强的否定，并得到以下精确状态。

1. **已证的代数分解：** 对每个 dyadic $P_3$ 块，式 (1)--(2) 给出
   除数有界的双线性卷积；当 $\rho\in[1/10,1/3]$ 时，它匹配 Maynard
   Proposition 5.1 的 Type II 系数区间。
2. **未证的解析输入：** 当前 Buchstab 模权尚未证明为三重良好可因子化，
   Maynard 原命题又不对增长余类一致；所以尚未得到所需 $3/5$ 分布。
   后续[支持障碍审计](chen_v5_factorability_obstruction.md)进一步证明：
   自然平衡三素因子权实际上不满足良好可因子化的必要支持条件。
3. **剩余长度边界：** 以最小因子作 Siegel--Walfisz 变量时，唯一未直接
   落入关键区间的指数带宽为 $7/870$；是否可由换分组或 Lichtman 的
   精细 support factorization 覆盖，留作下一节点。

因此，本轮没有证明 $V_5$ 上界或强哥德巴赫猜想；实质进展是把“需要全新
$P_3$ Type II/III 定理”缩减为两个可检验的权结构/一致性条件，并纠正了
以单个素数变量长度否定双线性估计的错误理由。
