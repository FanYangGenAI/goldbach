# 同一套单端分布估计允许中心全空，也允许大量真素数搭档

**R.2.5.8.5.4.1.9 · 2026-12-12 · 关于输入信息的反模型，待独立复核**

这里只替换原来固定的第一个端点。第二端点仍逐个按真整数分解，判素也用真素数集合 $\mathbb P$。构造的集合不是素数集，结论不产生哥德巴赫反例。奇偶障碍的背景见 [1]。下面专门检查本分支用到的余数、窗口、合数分层以及跨尺度相容性，不主张文献首创。

## 1　结论与边界

记 $A(J;d,a)$ 为集合 $A$ 在实区间 $J$ 中落在 $a\bmod d$ 的元素数，$\ell(J)=\int_J dt/\log t$，区间限制在 $[2,\infty)$。存在**一个固定的**整数集 $A\subset[2,\infty)$ 和趋向无穷的偶数序列 $N_j$（可取稀疏的 2 的幂），使下列各项同时成立。对每个固定 $0<\epsilon<1/2$ 和 $H>0$，有

$$
\sum_{d\le x^{1/2-\epsilon}}\max_{(a,d)=1}\sup_{J\subset[2,x]}
\left|A(J;d,a)-\frac{\ell(J)}{\varphi(d)}\right|
\ll_{\epsilon,H} x/(\log x)^H.
\tag{1}
$$

上确界只取区间。对 $N=N_j$，令 $L=\log N$，$I=(2N/5,3N/5]$，$J_0=N-I$。对所有 $d\le N^{1-\epsilon}$ 且 $(d,N)=1$ **逐个**有

$$
\sup_{J\subset J_0}
\left|A(J;d,N)-\frac{\ell(J)}{\varphi(d)}\right|
\ll_{\epsilon,H}\frac{N}{dL^H}.
\tag{2}
$$

其余 $d$ 为偶数，在目标类中的计数为零。特别地，(2) 可对该范围内任意绝对值不超过 1 的模数权求和，损失至多一个对数。这里超过平方根的结论只针对指定的余数 $N$ 和这些指定的 $N_j$。

可预先指定符号 $\sigma_j\in\{+1,-1\}$。取交替符号，沿两列子序列分别有下列结果。

- 所有 $N_j$ 都不在 $A+A$ 中。
- 当 $\sigma_j=+1$ 时，所有 $p\in A\cap J_0$ 都使 $N-p$ 含偶数个素因子，故**没有一个**真素数搭档。
- 当 $\sigma_j=-1$ 时，$p\in A\cap J_0$ 的真素数搭档数量为 $(2+o(1))D_N$。

更精确地，沿用[分层计数](factor_sectors.md)中 $u=32/5,38/5$、$B_k,b_k,D_N,Z_k$ 的记号。**两种截止同时**满足

$$
C^A_k=\#\{q\in B_k:N-q\in A\}
=\big((1+\sigma_j(-1)^k)b_k(u)+o(1)\big)D_N .
\tag{3}
$$

因此模型也满足上轮各层 $4b_k$ 的上界。取正号和 $u=38/5$，[有理数复算](factor_sectors.py)给出

$$
4.266 < 2(b_2+b_4+b_6)<4.268,\qquad
1.305 < \frac{2(b_2+b_4+b_6)}{\sum_{k=2}^7 b_k}<1.307 .
$$

第二个量是合数比值的极限，落在[前缀筛选](staged_sieve.md)要求的 $(1.275,1.333)$ 内。取正号和 $u=32/5$ 时，$C^A_3=0$，仅 $C^A_2$ 就能超过 [上一轮式 (1)](factor_sectors.md) 的门槛。

**可排除的推理。** 只把第一个端点作为满足 (1)、(2) 及上述分层上界的集合，无法从这些假设推出充分大目标必有中心真素数搭档。证明可以使用真素数的其他性质。本构造没有复现真素数的全部支撑条件、所有移动余数上的超平方根分布或两端之间的关联。

## 2　一个用于转移余数的引理

写 $\lambda(n)=(-1)^{\Omega(n)}$，记 $\tau$ 为约数个数。任给固定 $\delta>0$、$B>0$，对 $D\le X^{1/2-\delta}$ 有

$$
\sum_{m\le D}\tau(m)
\max_{b\bmod m}\sup_{0\le Y\le X}
\left|\sum_{\substack{n\le Y\\n\equiv b\bmod m}}\lambda(n)\right|
\ll_{\delta,B} X(\log X)^{-B}.
\tag{4}
$$

这里允许非单位类。说明从经典结果到 (4) 的每一步。

1. 先只取单位类、去掉 $\tau$、固定 $Y=X$。用 [2] 引言陈述的 Liouville 版 Bombieri–Vinogradov 定理，对模数分成 $(Q/2,Q]$。例外模数各用 $O(X/Q)$，其余用定理误差。定理若保留全局均值，则由 Davenport 估计 [3] 在频率零处消去，且 $\sum_{m\le D}1/\varphi(m)\ll\log X$。取足够大对数幂吸收分段。
2. 仍只取单位类。在 $[0,X]$ 上取间距 $X/(\log X)^K$ 的网格，$K>B+3$。非零网格点均可用第一步，幂次余量可降为 $\delta/2$。将第一步的对数幂另增 $K+2$，逐点相加。插值误差求和为 $O(X(\log X)^{1-K}+D)$。因此可取上确界。
3. 记上一步单模最大值为 $E_m^*(X)$。它不超过 $2X/m$。由 Cauchy 不等式，带 $\tau$ 的和至多为
$\big(\sum E_m^*\big)^{1/2}\big(2X\sum_{m\le D}\tau(m)^2/m\big)^{1/2}$。
后一个和中的约数平方可用四重约数函数控制，对数损失可吸收。
4. 对任意余数令 $g=(b,m)$，$m=gh$，写 $n=gn'$。由完全乘法性，原最大值不超过 $\sum_{g\mid m}E^*_{m/g}(X/g)$。因 $D/g\le(X/g)^{1/2-\delta}$，$\log(X/g)\gg\log X$，用 $\tau(gh)\le\tau(g)\tau(h)$，最后只损失 $\sum_{g\le D}\tau(g)/g\ll(\log X)^2$。这就给出 (4)。

## 3　在一个区间构造选择概率

先固定整数 $j\ge 5$，令 $N$ 为足够大的 2 的幂。记

$$
U=N/L^j,\quad K=(U,N-U),\quad z=\exp(L^{1/4}),\quad
P=\prod_{r\le z,\ r\ \mathrm{prime}}r,\quad V=\varphi(P)/P .
$$

在 $K$ 内给整数 $p$ 指定边际选择概率

$$
w(p)=\frac{1_{(p,P)=1}}{V\log p}
             \big(1+\sigma_j\lambda(N-p)\big).
\tag{5}
$$

由 Mertens 乘积，$V^{-1}=O(L^{1/4})$，且 $\log p\sim L$ 一致。故 $w(p)=O(L^{-3/4})$，所有互补点的概率之和小于 1。所有偶数的权为零。正号会删掉每个真素数搭档，负号会将其未加奇偶权时的概率加倍。

为处理小素数条件，取 $s=\lceil L^{1/4}\rceil$，把容斥截至 $s-1$ 阶。由二项式恒等式，逐点绝对误差不超过 $\sum_{e\mid(p,P),\,\Omega(e)=s}1$。所有用到的 $e$ 都不超过 $E=z^s=N^{o(1)}$。记 $R=\sum_{r\le z,\ r\ \mathrm{prime}}1/r=O(\log L)$。对 $(a,d)=1$，在 $p\equiv a\bmod d$ 的区间 $J\subset K$ 上，总截断误差至多

$$
\frac{N}{d}\frac{R^s}{s!}+E .
\tag{6}
$$

因为只有 $(e,d)=1$ 才有解，每个 $e$ 的贡献至多 $N/(de)+1$。$R^s/s!$ 比任意固定负对数幂都小。对带 $\lambda$ 的部分也能用相同的绝对误差。

先在分子中不计 $\lambda$。中国剩余定理给出 $|J|/d$ 乘以 $\prod_{r\le z,\,r\nmid d}(1-1/r)$，误差同 (6) 的量级。主项乘积的截断也由相同的二项式估计控制。这里及下文乘积下标 $r$ 只走素数。除以 $V$ 后，该乘积与 $d/\varphi(d)$ 的相对差为 $O(L/z)$，因为只漏掉 $d$ 中大于 $z$ 的素因子。最后对 $1/\log p$ 部分求和，得到 $\ell(J)/\varphi(d)$。误差在 (1) 的范围求和，或在 (2) 的范围逐项估计，都能满足任意固定的对数幂。以上估计甚至对 $J\subset K$ 成立。

## 4　奇偶项在两类检验中都不可见

**一般单位类。** 固定 $d\le N^{1/2-\epsilon}$、$(a,d)=1$。容斥后，$p\equiv a\bmod d$ 和 $e\mid p$ 固定 $N-p$ 在模 $de$ 的一个类中。这个类可能与模数不互素。对 $d$ 求和时，同一 $m=de$ 出现至多 $\tau(m)$ 次。$m\le N^{1/2-\epsilon/2}$，故 (4) 直接控制任意区间上带 $\lambda$ 的总误差。区间用两个前缀相减，(6) 的总误差同样可忽略。对 $1/\log p$ 部分求和及除以 $V$ 只需预留固定对数幂。这证明 (1) 的区间版本在单块的期望上成立，右端用 $N/L^H$。

**目标类。** 固定任意 $d\le N^{1-\epsilon}$，$(N,d)=1$。此时先写 $N-p=dt$。完全乘法性给出 $\lambda(N-p)=\lambda(d)\lambda(t)$。对每个 $(e,d)=1$，条件 $e\mid p$ 固定 $t\equiv Nd^{-1}\bmod e$。对 $X=N/d\ge N^\epsilon$ 直接用 (4)，现在模数只有 $e\le E\le X^{1/4}$，且 $\log X\ge\epsilon L$。故误差逐个 $d$ 均为 $O_{\epsilon,H}(N/(dL^H))$。这里没有用到一般余数类超过平方根的估计。这个步骤给出 (2) 的期望形式。

## 5　检查真实合数分层

在 $J_0$ 中 $\log p=L+O(1)$。对 $q\in B_k$，奇偶因子恒为 $1+\sigma_j(-1)^k$。需要另算

$$
\sum_{q\in B_k}1_{(N-q,P)=1}
=\left(\prod_{2<r\le z}\left(1-\frac1{r-1}\right)+o(V)\right)|B_k| .
\tag{7}
$$

只对非空层 $k<u$ 讨论。由于 $q$ 为奇数，$r=2$ 无需筛。对奇数 $e\mid P$ 用[分层计数式 (3)](factor_sectors.md) 取余数 $N$。先在权 $w_k$ 下做截断容斥，主项用 $1/\varphi(e)$，误差绝对和为任意对数幂节省。$k=1$ 直接用素数的 Bombieri–Vinogradov 定理。截断误差使用第 $s$ 阶同一分布结论，主项相对误差至多 $(\sum_{2<r\le z}1/(r-1))^s/s!$。最后一次性恢复重复因子，代价 $O(N^{1-1/u})$。这就得到 (7)。该乘积除以 $V$ 为 $2\prod_{2<r\le z}(1-1/(r-1)^2)=\mathfrak S(N)+o(1)$，因 $N$ 为 2 的幂。代入 (5) 即得 (3) 的期望形式。

## 6　从概率到一个固定集合

对 $K$ 中每对互补点 $\{p,N-p\}$，以各自的概率 $w(p),w(N-p)$ 选择其中一个，以剩余概率两个都不选。不同无序对独立。中点为偶数，自动不选。这样同一块的自和集中绝无 $N$。

任意一个模 $d$ 的区间计数是至多 $N/d+1$ 个独立的 $[0,1]$ 随机变量之和，按无序对分组。由 Hoeffding 不等式 [4]，偏离期望超过 $L\sqrt{N/d+1}$ 的概率至多 $2\exp(-2L^2)$。整数端点、模数、余数只有多项式种组合，另加有限个分层计数，后者用 $d=1$ 的偏差界。并集界保证存在一个实现同时满足所有偏差界。在 (1) 范围内求和损失为 $O(L\sqrt{N N^{1/2-\epsilon}})$，在 (2) 范围内逐项相对 $N/d$ 的损失至多 $O(LN^{-\epsilon/2})$，在 (3) 中损失 $o(D_N)$。

最后将不同块放到同一数轴。依次取足够大的 2 的幂 $N_j$，使 $U_j=N_j/(\log N_j)^j>N_{j-1}^2$，并使 $\log U_j\ge(\log N_j)/2$。每次固定 $j$ 才选 $N_j$。在每块取上述实现，在 $[N_j-U_j,N_j]$ 全部留空，其他未指定处填入真素数。从而 $p\le U_j$ 时搭档已被清空，$U_j<p<N_j-U_j$ 时搭档按互斥方式抽取。更晚的块不改变此前的和。这证明了所有指定的 $N_j\notin A+A$。

为明确对角选取与全局误差，写 $L_j=\log N_j$。选块时要求以下有限个条件。

- 在 $K_j$ 内，(1) 左边对 $d\le N_j^{1/2-1/j}$ 的误差以及真素数的相同误差都小于 $N_j/L_j^{4j}$。前者由上文取更高固定对数幂，后者由普通 Bombieri–Vinogradov 加第二节的网格法与部分求和。网格处真素数主项直接用 $\ell(J)/\varphi(d)$，小于首格的区间可由平凡计数控制。
- 在 $J_0$ 内，对 $d\le N_j^{1-1/j}$，(2) 的左边小于 $N_j/(dL_j^j)$。两个截止的 (3) 归一化误差均小于 $1/j$。

全部条件在固定 $j$ 时对充分大 $N_j$ 成立，故可以同时要求 $L_j^j\le N_j^{1/j}$。这也保证 $\log U_j\sim L_j$。不同块间不需要任何概率独立性。

对一般 $x$，与真素数集比较，令 $j$ 为满足 $U_j\le x$ 的最后一个下标，$D=x^{1/2-\epsilon}$。此前所有变动都在 $[2,N_{j-1}]$，平凡求和误差为 $O(N_{j-1}\log x+D)$，由间距可忽略。若 $N_j\le x/(\log x)^{H+3}$，最后一块也可按同一方法忽略。否则
$x/(\log x)^{H+3}<N_j\le xL_j^j$，所以 $\log x\sim L_j$，且最终 $D\le N_j^{1/2-1/j}$。最后一块的内部比较损失至多 $2N_j/L_j^{4j}\le 2x/L_j^{3j}$。若已触及清空的顶段，则 $x\ge N_j-U_j$，该段平凡比较损失 $O(U_j\log x+D)$。两者对每个固定 $H$ 最终都为 $o(x/(\log x)^H)$。加回真素数集的普通分布估计，(1) 对全部 $x$ 成立。

## 7　下一步能检验什么

对同一 $N$ 的单块，两个符号都可构造。若在窗口中只取 $P^-(q)>N^{1/u}$ 的点，则正号使下式达到正极值，负号使其达到负极值。

$$
\sum_{\substack{q\in I\\P^-(q)>N^{1/u}}}1_A(N-q)\lambda(q).
$$

因此，一种值得单独检验的输入是将 $1_A$ 换为真素数指示后，是否能对带因子区间限制的此类带符号和给出严格节省。排除极值模型本身仍不保证存在素数对，三因子合数也有负号。后续必须先导出足以迫使 $C_1>0$ 的具体阈值，避免把任意非零节省当成证明。

## 外部输入

1. T. Tao，[A general parity problem obstruction](https://terrytao.wordpress.com/2014/11/21/a-general-parity-problem-obstruction/)，筛法奇偶问题的背景。本文的具体构造与量词由上文论证。
2. X. Shao，[Gowers norms of multiplicative functions in progressions on average](https://arxiv.org/pdf/1607.01814)，第 1 页引言的经典 Bombieri–Vinogradov 定理及紧随其后的 Liouville 版本。这里没有用其高阶 Gowers 范数推论来索取任意对数幂。
3. T. Tao，[A conjectural local Fourier-uniformity of the Liouville function](https://terrytao.wordpress.com/2015/12/02/a-conjectural-local-fourier-uniformity-of-the-liouville-function/)，只用开头列出的 Davenport 全区间估计。真素数分布及乘法大筛来源见[合数分层](factor_sectors.md)。
4. W. Hoeffding，[Probability inequalities for sums of bounded random variables](https://doi.org/10.1080/01621459.1963.10500830)，定理 2。
