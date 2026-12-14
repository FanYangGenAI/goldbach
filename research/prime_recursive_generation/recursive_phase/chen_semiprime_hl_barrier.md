# 半素数端点对联合充分目标的条件性障碍

**R.2.5.8.5.4.1.44 · 2026-12-14 · CONDITIONAL theorem**

CHENCOMBINEDAUDIT 显示联合坏量

$$
\mathcal C_N=2E_{0,N}+E_{1,N}+B+2V_3                     \tag{1}
$$

的主要质量来自 $E_0,E_1$。本节点在一个明确写出的二线性
Hardy--Littlewood 假设下计算这两层的渐近主常数。结论是：标准素数模型
预测仅 $2E_0+E_1$ 就严格超过上一节点的全部预算。因此
$\mathcal C_N\le2.2088D_N$ 不是一个与标准渐近相容的主攻目标。

## 1　使用的假设及适用范围

令 $I=(2N/5,3N/5]$，$b=8/87$，并令

$$
D_N=\mathfrak S(N)\frac{N}{5\log^2N}.
$$

只在本节点假设如下平均二线性 Hardy--Littlewood 渐近：对任意固定
$0<u<v<1/2$，当 $N$ 沿偶数趋于无穷时，

$$
\sum_{\substack{N^u<r\le N^v\\r\ {m prime},\ r\nmid N}}
\#\{s:\ rs\in I,\ s\ {m prime},\ N-rs\ {m prime}\}
=\left(\int_u^v\frac{dx}{x(1-x)}+o(1)\right)D_N.          \tag{HL2}
$$

若在 $v=1/2$ 取端点，只计 $r\le s$。假设要求误差在固定指数分箱求和后
为 $o(D_N)$；普通 Bombieri--Vinogradov、线性筛或现有 CHENV5GLOBAL
上界均不给出 (HL2)。本文不引用 (HL2) 作为无条件定理，也不从中宣称
Goldbach 表示存在。

该主项来自固定 $r$ 时两线性式 $s$ 与 $N-rs$ 的 Hardy--Littlewood
局部因子。除 $r$ 处多出 $(r-1)/(r-2)=1+o(1)$ 外，其奇异级数正是
$\mathfrak S(N)$；区间长度为 $N/(5r)$，两个对数分别为
$(1-x)\log N$ 与 $\log N$，再用素数 $r$ 的
$\sum1/r\sim\int dx/x$ 得到 (HL2)。这段推导说明了归一化及因子次序，
但 (HL2) 本身仍是条件假设。

## 2　两个半素数层的条件渐近

$E_{0,N}$ 中两个因子都大于 $N^{1/3}$。令 $r$ 为较小因子，则
$1/3<x\le1/2$，每个乘积只计一次。由 (HL2)，

$$
E_{0,N}=(\log2+o(1))D_N.                                  \tag{2}
$$

$E_{1,N}$ 中较小因子唯一落在 $(N^b,N^{1/3}]$，故

$$
\begin{aligned}
E_{1,N}
&=\left(\int_b^{1/3}\frac{dx}{x(1-x)}+o(1)\right)D_N\\
&=\left(\log\frac{1-b}{2b}+o(1)\right)D_N
=\left(\log\frac{79}{16}+o(1)\right)D_N.                 \tag{3}
\end{aligned}
$$

因此

$$
\boxed{
2E_{0,N}+E_{1,N}
=\left(\log\frac{79}{4}+o(1)\right)D_N.}                 \tag{4}
$$

## 3　与联合预算的严格比较

`chen_semiprime_hl_barrier.py` 用

$$
\log2=2\operatorname{atanh}(1/3),\qquad
\log(79/64)=2\operatorname{atanh}(15/143)
$$

的正项有理级数和显式几何尾界认证

$$
\log\frac{79}{4}>2.9828>2.2088,                           \tag{5}
$$

实际间隔大于 $0.774D_N$。由于 $B,V_3\ge0$，(HL2) 蕴含对每个充分大偶数

$$
\mathcal C_N>2.2088D_N.                                   \tag{6}
$$

所以在 (HL2) 下，CHENCOMBINED 的联合充分条件最终必失败。这里否定的是
这个特定的非负逐层上界目标，不是强哥德巴赫猜想；事实上 (HL2) 只描述
素数加半素数的平均分箱渐近，不能替代所需的素数加素数结论。

## 4　路线结论

本轮没有得到无条件合数端点上界，也没有证明强哥德巴赫猜想。严格结论
是条件命题 (HL2)$\Rightarrow$(6)，并与上一轮有限数据一致。当前路线若
继续，必须在形成 (1) 之前保留负号或取消对 $G_N$ 的过度剥离，使
$E_0,E_1$ 能与偶数因子层发生带符号抵消；继续分别上界
$E_0,E_1,B,V_3$ 已不再是合理主线。
