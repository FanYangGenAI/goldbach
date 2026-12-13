# 超平方根分布结果对五因子层的适用性审计

**R.2.5.8.5.4.1.27 · 2026-12-13 · 严格文献适用性审计**

上一节点指出，直接识别平衡 $V_5$ 区域需要约 $N^{3/5}$ 的模数水平。
现有文献确有达到甚至超过 $3/5$ 的分布定理。本文检查它们是否已经填补
当前缺口。

## 1　现有超平方根定理实际控制什么

Maynard，
[Primes in arithmetic progressions to large moduli II](https://arxiv.org/abs/2006.07088)，
定理 1.1 证明：当模数权为适当的三重可因子化权时，**素数**在算术级数
中的平均分布可达 $x^{3/5-\varepsilon}$。

Lichtman，
[Primes in arithmetic progressions to large moduli, and Goldbach beyond the square-root barrier](https://arxiv.org/abs/2309.08522)，
把三重可因子化权下的素数分布提高到
$x^{66/107-\varepsilon}$，并对特定线性筛权得到依赖模数因子结构的
$7/12$ 至 $66/107$ 水平。

两项最终主定理的被分布序列都是素数（或论文中明确构造的线性筛权应用），
并没有直接陈述以下当前所需估计：

$$
\sum_{d\le N^{3/5-\varepsilon}}\lambda_d
\left(
\sum_{\substack{q\in\mathcal B\\q\equiv N\pmod d}}1
-\text{相应主项}
\right),
\tag{1}
$$

其中 $\mathcal B$ 是带因子大小和次序限制的三素因子乘积序列。

## 2　不能通过冻结两个因子直接化为素数定理

写

$$
q=rst,\qquad
N^{8/87}<r\le N^{1/3}<s\le t,\qquad q<3N/5.
$$

冻结 $r,s$ 后，被分布的剩余变量 $t$ 是素数，但其长度至多

$$
t<\frac{3N/5}{N^{8/87}N^{1/3}}
\ll N^{\,1-8/87-1/3}
=N^{50/87}.
\tag{2}
$$

而

$$
\frac{50}{87}=0.5747\ldots<\frac35.
$$

在平衡五因子区域，待处理模数 $d=s_1s_2s_3$ 自然为 $N^{3/5}$。
它甚至大于式 (2) 中单个素数变量的完整长度。因此，冻结两个 $q$ 因子
后不能把 Maynard 或 Lichtman 的“素数模 $d$”定理套入；定理中的尺度
$x$ 必须是被计数素数的尺度，而不是原始目标 $N$。

不过，这个长度比较**不能排除** Maynard 的一般卷积工具 Proposition
5.1；后者的尺度是整个双线性乘积。其可用区间与剩余假设在后续
[Type II 系数覆盖审计](chen_v5_typeii_partial_coverage.md)中修正。

## 3　三重可因子化模权仍不够

$d=s_1s_2s_3$ 的形式提示三重可因子化，但这只涉及外层模数权。式 (1)
的内层系数是三素因子卷积，并带有

$$
r\le N^{1/3}<s\le t,\qquad rst\in(2N/5,3N/5]
$$

等耦合限制。现有素数分布主定理不能仅因 $\lambda_d$ 可因子化，就自动
替换成对该 $P_3$ 卷积的分布定理。另一方面，Maynard Proposition 5.1
确实是一般双线性卷积估计；后续审计表明部分 dyadic 块匹配它的系数假设。
真正尚缺的是当前模权的三重良好可因子化证明、增长余类的一致版本以及
剩余长度配置，而不是笼统地说所有 $P_3$ 块都需要全新的 Type II 定理。

Matomäki--Zuniga-Alterman，
[Weighted sieves with switching](https://arxiv.org/abs/2405.19063)，
确实把 switched sequence 的分布作为独立假设
$\theta_2(\alpha)$；它没有从原序列的分布自动推出 switched 分布。这与
当前缺口一致。

## 4　结论和精确返回条件

已知的 $3/5$、$66/107$ 超平方根素数分布主定理**不能直接填补**上一节点
的 $V_5$ 缺口。直接引用最终主定理会混淆被分布序列；但其证明中的一般
卷积命题不能一并排除。

可行返回条件应改写为以下任一项：

1. 对受限三素因子序列 $\mathbf1_{\mathcal B}$ 本身证明式 (1) 型
   $3/5-\varepsilon$ 加权分布；
2. 证明当前 Buchstab 模权满足现有卷积命题所需的 factorization/support
   条件，并覆盖 $r,s,t$ 的全部允许长度；
3. 设计新的 switching，使最终被分布的素数变量长度足以容纳转移后的
   模数。

本节点没有证明这些新估计，只严格排除了把现有超平方根“素数”主定理
直接移植到当前 $P_3$ 序列的做法。关于一般卷积命题的原结论已由下一节点
收紧。
