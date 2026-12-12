# 一个能保证中心有解的带符号和上界

**R.2.5.8.5.4.1.10 · 2026-12-12 · 充分条件的推导，待独立复核**

[反模型](parity_blocks.md)表明，已经使用过的单端估计可以容许极端的奇偶偏差。这里推导一个具体的逐点目标。记 $\lambda(n)=(-1)^{\Omega(n)}$，$\Omega$ 按重数计。沿用偶数 $N$、$L=\log N$、$I=(2N/5,3N/5]$、$p=N-q$、$D_N=\mathfrak S(N)N/(5L^2)$ 及有序中心素数对数 $G_N$。对 $q\in I$ 记

$$
b=1/11,\quad c=1/3,\quad
a(q)=\sum_{N^b<r\le N^c}v_r(q),\quad W(q)=1-\frac{a(q)}{2}.
$$

$r$ 只走素数，$v_r$ 计重数。令 $\mathcal T$ 是 $q\in I$ 中 $P^-(q)>N^b$ 且 $p$ 为素数的位置。令 $\mathcal B$ 是 $q\in I$ 中恰分解为三个素因子 $r,s,t$ 的位置，其中 $N^b<r\le N^c<s\le t$。这里允许 $s=t$。令 $\mathcal V$ 为 $\mathcal B$ 中 $P^-(p)>N^{1/6}$ 的位置。在 $\mathcal V$ 中不要求 $p$ 是素数。

定义两个带符号和及其组合

$$
H_1=\sum_{q\in\mathcal T} W(q)\lambda(q),\qquad
H_2=\sum_{q\in\mathcal V}\lambda(N-q),\qquad
H=H_1-\tfrac12 H_2 .
$$

**局部结论。** 对每个充分大的偶数，有

$$
\boxed{2G_N+H>0.369\, D_N.}
\tag{1}
$$

因此若能独立证明 $H\le0.36D_N$，将得到 $G_N>0.0045D_N$。例如 $H_1\le0.18D_N$ 且 $H_2\ge-0.36D_N$ 已经足够。只需这两个方向，也可以直接控制组合。尚未得到该上界。证明大偶数的结论后仍需处理有效起点和有限范围。

## 1　为什么只剩这两个符号和

记 $T_W=\sum_{\mathcal T}W(q)$，$B=\#\{q\in\mathcal B:N-q\in\mathbb P\}$，$V=|\mathcal V|$。有精确不等式

$$
T_W-H_1=2\sum_{\substack{q\in\mathcal T\\\Omega(q)\ \mathrm{odd}}}W(q)
\le 2G_N+B,\qquad 2B\le V-H_2.
\tag{2}
$$

因为 $q<N$，它至多有两个大于 $N^{1/3}$ 的素因子，按重数计也成立。一个素因子时 $W=1$。三个时，只有恰好两个大于 $N^{1/3}$ 才有正权，此时 $W=1/2$。五个或更多时 $a(q)\ge3$。这证明第一个不等式。第二个来自 $\mathcal V$ 中所有素数 $p$ 的符号都为负，而每个 $B$ 中的 $p$ 都通过 $N^{1/6}$ 的截止。

于是

$$
2G_N+H\ \ge\ T_W-\tfrac12V.
\tag{3}
$$

这里对 $V$ 只需普通筛上界的一半。代价是保留交换端点后的 $H_2$，其符号不能丢弃。

## 2　带权前缀的无条件下界

沿用[分段筛选](staged_sieve.md)中线性筛函数 $f,F$ 的记号。这里只用普通 Bombieri–Vinogradov 和一维线性筛 [1]，不需要超平方根的分布结论。记

$$
A=11e^{-\gamma} f(11/2),\qquad
J=\int_b^c \frac{e^{-\gamma} F((1/2-x)/b)}{b}\frac{dx}{x}.
$$

有 $\liminf T_W/D_N\ge A-J/2$。先取固定 $\theta<1/2$ 且 $\theta>c+b$。对 $|\mathcal T|$ 用模数水平 $N^\theta$ 的下筛，得到系数 $e^{-\gamma}f(\theta/b)/b$。对减项 $\sum_{q\in\mathcal T} a(q)$，先只计不同的 $r$，重数的差至多 $O(N^{1-b})$，因为每个粗数至多有十个因子。

具体地，将 $x=\log_N r\in(b,c]$ 划成固定小段 $(v,w]$。对每段取所有满足 $r\mid N-p$ 的 $(r,p)$，筛去 $N-p$ 中不超过 $N^b$ 的因子。后续模数 $d$ 只含小素因子，可用水平 $N^{\theta-w}$。故 $rd\le N^\theta$，$r$ 是乘积里唯一大于 $N^b$ 的素因子，余项合并时没有重数损失。若 $(rd,N)>1$ 则无解，否则主密度为 $1/((r-1)\varphi(d))$。筛密度在整除 $N$ 的素数上取零。若采用要求对所有小模数成立的线性筛表述，可在该段的筛序列中仅指定小于等于 $N^b$ 的筛素数，筛权仅在它们的平方自由乘积上求值。

该段主项用 $\sum_{N^v<r\le N^w,\ r\nmid N}1/(r-1)\to\log(w/v)$，上筛系数为 $e^{-\gamma}F((\theta-w)/b)/b$。先令 $N\to\infty$，再令网格趋细、$\theta\uparrow1/2$，得到 $J$。这里始终对一整段求和后应用分布估计。

## 3　交换端点后只用无符号上界

集合 $\mathcal B$ 的大小为 $(\beta+o(1))N/(5L)$，其中

$$
\beta=\int_b^c\frac{\log(2-3x)}{x(1-x)}\,dx.
$$

为核对因子次序，先对 $r$ 固定指数 $x$，余下两个素因子先标号再除以 2。对 $s$ 的指数 $v$，用素数定理数 $t$ 并对 $s,r$ 部分求和，得到内积分
$\tfrac12\int_c^{1-x-c}dv/(v(1-x-v))=\log((1-x-c)/c)/(1-x)$。
端点处 $t>N^c$ 引起的边界层与[分层计数第 1 节](factor_sectors.md)相同，$s=t$ 的差为 $O(N^{1-c})$。

对这组乘积，用[分层计数第 2 节](factor_sectors.md)的证明，其中第一个素数因子限于 $(N^b,N^c]$，其余两个大于 $N^c$。这些条件分别落在第一个变量和余下乘积的系数内，分箱后仍可对第一个素数区间使用 Siegel–Walfisz。按有序分解除以 2 后做筛，最后恢复平方例外。于是对 $p=N-q$ 用上筛，截止为 $N^{1/6}$，水平取任意固定 $\theta<1/2$ 靠近 $1/2$。取极限 $6\theta\uparrow3$，由 $F(3)=2e^\gamma/3$ 得

$$
\limsup V/D_N\le 4\beta.
$$

即使在整除 $N$ 的筛素数上不作删除也只会放大该上界。因此 (3) 给出 $\liminf(2G_N+H)/D_N\ge A-J/2-2\beta$。

## 4　有理区间与有限审计

运行 `python -B parity_threshold.py`。程序 [parity_threshold.py](parity_threshold.py) 复用 [staged_sieve_bounds.py](staged_sieve_bounds.py) 的线性筛时滞递推。每单位 200000 格求函数，外层积分为 60000 格。用 $s e^{-\gamma} F(s)$ 的单调性取上端，在 $x(1/2-x)$ 的两个因子中分别取下端。对 $\log(2-3x)$ 取左端，用 $2\operatorname{atanh} v$ 的正项级数和几何尾界。程序直接用未截短分数验证

$$
A>6.17330,\quad J<9.41712,\quad \beta<0.54778,\qquad
A-J/2-2\beta>0.3692.
$$

最后一个不等式用完整分数独立计算，不能从前三个显示值直接取等号。留出渐近误差后即为 (1)。另对 $10\le N\le5000$ 的全部偶数逐项核对 (2)、(3)，包含重因子、五因子及以上的奇数层和 $\mathcal V$ 中的合数端点。这些检查不用于外推 (1) 的起点。

## 5　防止循环使用的条件

$H_1$ 中的真素数对贡献为 $-G_N$。虽然写出 $\lambda(q)$ 无需先判定 $q$ 是否为素数，但若估计 $H_1$ 时已经使用了 $G_N$ 的正下界，论证就会循环。同样，若把 $H_2$ 下界退回到 $-V$，式 (3) 会退回未节省的交换上界。需要评估的是符号的逐点偏差，位移平均或单独控制无符号部分都不够。本文没有假设任一符号和均值为零。

[1] K. Matomäki 与 S. Zuniga–Alterman，[Weighted sieves with switching](https://doi.org/10.1017/S0305004125000258)，线性筛引理 2.5 及 Chen 权的讨论。普通素数分布与乘法大筛来源见[合数分层](factor_sectors.md)。这里的阈值由上述中心窗口和具体权函数计算，不作优先权主张。
