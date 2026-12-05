# 哥德巴赫猜想：仓库研究总结与卡点分析

> 整理日期：2026-12-05。对象：`FanYangGenAI/goldbach` 的本地材料与远端研究分支。
> 本文按主题归并研究记录，区分精确推导、证明草稿、数值支持与已撤回判断。本次没有重新运行大规模实验，也不构成对全部证明的独立复核。文末链接固定到本次读取的 commit，便于追溯。

## 1. 总体判断

仓库已经从“用 AI 寻找素数对”发展出三类工作：

1. **建立实验与统计基线**：数据生成、候选排序、FFT/GPU 计数、Hardy–Littlewood 背景、条件零模型及残差审计。
2. **研究加法与乘法的关联**：Liouville 符号、双逸度配分函数、反射图、有限域精确计数、递归素数闭包。
3. **寻找逐点存在性机制**：模相位、逐层筛选、平滑振子、导数与谱证书、饱和惩罚、Kalman/图模型，以及最近的几何交点与空洞递推。

**目前最明确的严格成果，是限定模型内的恒等式、若干障碍定理，以及三次函数域的六个矩和相应方差公式。整数强哥德巴赫的逐点正性仍未得到证明。** 另有 GRH 下 Liouville 类比问题的证明草稿，必须与无条件结果、整数素数对结果分别看待。

各路线反复暴露同一缺口：**能预测平均数量、解释周期结构或保留已有合法点，不等于能证明每一个指定偶数都有合法点。**

## 2. 统一目标与记号

对偶数 $N=2M\ge4$，定义

$$
D_M=\{d\in\mathbb Z:0\le d\le M-2,\ M-d,M+d\text{ 均为素数}\}.
$$

强哥德巴赫就是对每个这样的 $N$，均有 $D_M\ne\varnothing$。若该集合非空，则

$$
d_{\min}(M)=\min D_M,\qquad p^*(N)=M-d_{\min}(M)
$$

分别表示最近素数对的中心距离及较小端点。选择“最大较小素数”能把答案唯一化，但不能保证集合非空。

不同研究线使用的计数口径如下，数字不能直接混用：

| 记号或对象 | 含义 | 需要注意 |
|---|---|---|
| $\vert D_M\vert $ | 无序素数对数量，包含 $d=0$ | 一个非对角素数对只算一次 |
| $r(N)$ | 有序素数对数量 | $r(N)=2\vert D_M\vert -\mathbf{1}_{\mathbb P}(M)$ |
| $R(N)$ | 有序、以 $\log p\log q$ 加权的表示数 | L 系列常用；不同于未加权计数 |
| 递归链中的 $p^*$ | 中点非素数时的最近非对角对 | 部分实验在中点为素数时直接停止 |
| 振子的物理窗口 | 常要求两个端点都大于筛截止 $z$ | 非空足以推出哥德巴赫；窗口为空不等于完整问题无解 |

## 3. 做过哪些假设、研究与检验

| 研究线 | 最初假设或目标 | 实际做过的事情与进展 | 当前卡点或裁决 |
|---|---|---|---|
| **AI / IGOT** | 神经网络能学到小素数筛法之外的候选排序规律 | 显式筛、残差 MLP、Transformer、深度消融、解析 NULL 对照、评估管线修复 | 概率表现接近解析基线；小幅排序优势尚不足以确立新算术机制，更不能证明全域存在性。[S1], [S2] |
| **L0–L3d：解析与矩方法** | HL 背景解释主项；残差可能近高斯；高阶矩可排除例外 | 圆法主次弧、奇异级数尾项、二/四/六阶矩、GPU 扩展、显式公式与零点响应 | 平均拟合很好；方差对数律未定。所需的统一高阶矩界未证明，二阶矩不足以排除最后一个例外。[S3], [S4] |
| **Q1–Q8：配分函数** | 用素因子个数 $\Omega$ 的扇区统一理解素数、半素数和奇偶性 | 双变量欧拉乘积、背景修订、零点与负逸度方向、Mellin 次级项；Q8 得到新样本预测成功 | 主要成功发生在含半素数的扇区；不能将其当作“素数＋素数”涨落已被解释。[S3], [S4] |
| **E1 / B1–B3：纠缠、群与相位** | 熵、反射及相位刚性可能提供超出局部筛的约束 | 纠缠熵、随机相位替身、保留筛结构的假素数对照、统一中心化审计 | 信号很大部分来自已有局部结构；部分“刚性份额”已撤回。尚无独立的逐点下界。[S3], [S4] |
| **O1–O24：漂移、局部因子与噪声** | 找出 HL 误差、带符号二点量及协方差的来源 | 大素因子修正、素数计数一阶响应、剩余类赛跑、整数/函数域对照、Liouville 纤维和 | 得到多项可复验预测；残差并非已证明独立噪声，最坏负尾仍未控制。[S3], [S4] |
| **R14–R16：三次函数域** | 将观测方差与 $q\bmod3$ 的两支现象化为公式 | 五个分解型一阶矩及总二阶矩 $M_2$ 的证明，交叉审阅与精确方差合成 | 在奇素数 $q\ne3$、三次模型和指定背景下闭合；尚无到整数问题的迁移。[S5] |
| **M1–M3：Liouville 阶梯与反射证书** | 从 Liouville 加法相关逐步逼近素数对；用乘法刚性传播约束 | 粗糙集合、GF(2) 证书、反射图、超边与多尺度方案、Thue 树、负载和预算估计 | M2 暂停；M3 有 GRH 下证明草稿。向粗糙限制及真实素数对迁移仍有结构性缺口。[S6]–[S9] |
| **递归生成与模相位** | 从种子递归生成素数；最近对的递降链存在稳定规律 | $r+s-1$ 闭包、最近对递降、模 210 至 510510、跨层转移、十亿至百亿级档案 | 已解释禁带与半周期偏移；闭包完备、下一步总存在、合法格亮度规律均未普遍证明。[S10]–[S13] |
| **平滑/指数/饱和振子** | 每个振子删除非法位置，最终至少保留一座合法峰 | 精确整数插值、曲率与能量、谱矩阵、取整证书、饱和惩罚、尾段删除预算 | 表示层面已精确；全截止实际窗口的非空下界仍缺。若干受限证书路线有反例或渐近障碍。[S14]–[S17] |
| **Kalman / 图模型** | 相关更新或协方差能阻止全部状态被消灭 | 多种光滑族、Schur 补、图拉普拉斯正性、秩与迹界、有限范围图审计 | 秩正好等于幸存数；均值正性以存在幸存点为前提。最近邻图在奇偶筛后完全退化。[S18], [S19] |
| **支持集演化与几何** | 邻近偶数之间可传递见证；直线交点或空洞递推能给出覆盖机制 | 跨 $N$ 重叠、条件零模型、中心空洞、三簇直线、素数间隔矩阵、序号渐近曲线 | 局部兼容不等于见证传递；候选覆盖不等于合法点覆盖。永久空洞的排除不变量尚未证明。[S20]–[S25] |

## 4. 目前最有分量的进展

### 4.1 数值解释：已经能说明不少“为什么”

**AI 排序已建立可运行基线，但增益尚待严格归因。** 在早期同一验证集上，解析 NULL-0 的 top1/top5 为 42.91%/87.19%，筛选出的 Transformer 最优点为 44.63%/87.71%；BCE 分别为 0.1259 与 0.1258。最优点在同一验证集反复选择，小幅增益还混有选点与排序噪声，不能据此认定发现了新数论规律。F-4a 修复后重训消除了小数桶病理，但大数桶一致性判据仍有未通过项。[S1], [S2]

**背景漂移有了可检验的来源。** O5 中，窗口漂移与素数计数一阶响应的相关为 0.995、斜率为 0.999；O9 将相关检验推进至约 $3.65\times10^{10}$ 的窗口。O17/O18/O21 的剩余类差也与相应响应高度吻合。它们解释窗口平均，并未给每个 $N$ 的表示数下界。[S3], [S4]

**部分跨 $N$ 波动可由遗漏的局部因子解释。** O1 的简单模型失败后，O6/O11 加入 $p\mid N, p>z$ 的局部因子，在所测整数样本中得到约 0.60–0.69 的 $R^2$。这是“模型原来漏了信息”的正面修正，不是剩余部分已经独立随机的证明。[S3], [S4]

**Q8 有预注册新样本成功。** 在 $[10^9,1.1\times10^9)$ 的 80 个新偶数上，二阶局部 Mellin 项对 $m=3$ 扇区残差的预测为：相关 0.957、幅度比 0.861、预测 $R^2=0.907$。这里 $m=3$ 是素数与半素数相关扇区；不能把“91% 可预测”转述为哥德巴赫误差的 91% 已解决。[S3], [S4]

**模图的主要几何有精确公式。** 对 $x=M_k\bmod P, y=M_{k+1}\bmod P$，若 $a=\lfloor M_k/P\rfloor$，则

$$
y\equiv x/2+1-d_k+(a\bmod2)P/2\pmod P.
$$

两支相差 $P/2$ 是坐标恒等式，不是拟合发现。因此模 510510 的 255255 是相位偏移，**不是**最近素数对距离的误差上界。小素数产生的水平/斜向禁带也已用 CRT 精确刻画；格子的亮度和最近对选择还需要更高阶信息。[S11], [S12]

### 4.2 严格结果：有限域模型已经有一段闭合证明链

R14 的五个一阶矩和一个二阶矩，在奇素数 $q\ne3$ 上完成证明，并有仓库内交叉审阅记录。这足以在原来“背景截到次数 3”的定义下写出精确方差，并推出两类 $q\bmod3$ 的渐近展开，均满足 $q c^2\to1$。[S5]

这是本项目从数值猜测推进到解析证明的明确实例，但有三个边界：

- 研究对象是三次函数域模型，不是整数素数。
- 特征 3、一般素数幂和更高次数不在该证明范围内。
- 有限域方差公式没有给出整数哥德巴赫残差的单侧下界；其文献新颖性也尚未完成判定。

本地另有未跟踪的阶段收口稿 `docs/research/cubic_variance_theorem.md`，进一步区分了严格展开、约 0.998 的数值低谷与连续延拓的驻点。本文以已提交的交叉审阅作为主要证据，不把该本地稿视为一次新的独立审定。

### 4.3 条件性理论：Liouville 类比有证明草稿，但离素数仍有桥梁缺失

仓库的定理 Q 草稿声称：在 GRH 下，对充分大的**素数** $N$，

$$
\left|\sum_{1\le n<N}\lambda(n)\lambda(N-n)\right|
\le N-N\exp\{-C(\log\log N)^2\}.
$$

它使用 Thue 树与连分数结构控制证书深度和负载，并接入文献中的条件性输入。文件明确标注“尚未经独立复核”，自查不能代替独立复核。[S6]

后续 Q⁺ / P 方案试图获得更强节省，但还依赖未证的实际脊柱负载、混合进制整除或祖先数条件。具体缺口包括：松弛测度到实际测度的转移、变化模数下模逆平均、深层头部条件的归纳、交叉项和素数幂处理。[S7]

更关键的是：**Liouville 只记录素因子个数的奇偶性，不直接判定素数。** M1 已发现，加入粗糙/奇数限制会破坏原有伸缩结构；在 $z=2$ 这一级就出现异类刚性函数。因此，不能从无粗糙限制的 Liouville 结论直接走到整数素数对。[S8]

## 5. 最近的振子、递归和几何路线走到了哪里

### 5.1 递归与模相位：规律清楚了，存在性没有自动获得

素数闭包定义为

$$
S_0=\{2,3\},\quad
S_{k+1}=S_k\cup\{r+s-1\in\mathbb P:r,s\in S_k\}.
$$

档案记录：$10^7$ 以内 664579 个素数全部可达。但计算使用了独立素性判定；它不是免素性判定的素数生成公式。闭包完备性相当于一个特殊偶数族 $p+1$（奇素数 $p\ge5$）的哥德巴赫命题，反推全部偶数的逻辑尚未建立。[S10]

最近对递降在“每步找到合法对”的前提下有对数深度；难点恰好是每步都有解。模 2310 的 84 个“允许但未出现”格子，说明局部可容许不等于会被最近对规则选中。跨层末端的随机切分拟合很好，但按根大小划分训练/测试时出现支持集完全分离，不能据此宣布普遍递归定律。[S11]–[S13]

### 5.2 指数振子：已经解决精确表达，尚未解决共同零点

对每个筛素数 $r$，采用光滑非负核 $K_r$，使整数点上 $K_r(n)=\mathbf{1}_{r\mid n}$，然后定义

$$
E_k(d)=\sum_{r\le r_k}\bigl(K_r(M-d)+K_r(M+d)\bigr),
\qquad F_k(d)=e^{-\lambda E_k(d)}.
$$

这样，合法整数点始终取 $F_k=1$，非法点被压低；连乘变为指数中的相加。**有限 $\lambda$ 时所有点都满足 $F_k>0$**，所以目标必须是存在 $E_k=0$ 或 $F_k=1$，不能只证明函数非零。[S15]

已研究的导数、曲率、子水平集、标量多项式和空间谱证书，提供了若干精确关系与受限充分条件；部分固定阶数、带宽或特定基空间方案被反例/渐近障碍否定。这些结论约束具体方法，不意味着全部平滑方法不可能成功。[S14]

饱和设计进一步做到“已经删除的位置不再重复计罚”，并用固定形状谷底保持面积可比。但固定谷底总面积恰好正比于幸存点数；若面积下界仍需要假设有幸存点，就没有新增证明力量。[S16]

末端三角预算能更精确地界定新增删除，并证明某些窄尾段在平方壳内对密度趋于 1 的输入没有删除。它仍不能排除单个例外，也没有提供近末端前缀的独立下界。记录中的焦点已返回“饱和系统的独立结构机制”，直接末端预算比较暂缓。[S14], [S17]

### 5.3 Kalman：存在条件正性，但没有独立的存活保证

图模型在幸存集合 $U$ 上给出条件均值正性；但精确协方差恒等式为

$$
\operatorname{rank}P=|U|.
$$

因此“协方差还有正秩”本身就是“仍有幸存点”，不能用它证明后者。最近邻路径图在筛去偶数后，幸存点之间不再有边，条件相关立即消失。有限范围图也受到模 6 的强限制。[S18], [S19]

这条路线的收获是明确排除了“调协方差就能保峰”的一般论证。下一步若继续，需要新的算术输入或能给出独立下界的图结构。

### 5.4 支持集与几何：新的精确表述已经建立

支持集实验发现，计数高相关不代表同一见证能延续：例如某些滞后下计数相关很高，固定中心距离的重叠却恒为零。条件零模型比较也尚未显示能推出统一存活的额外正重叠。[S20], [S21]

中心空洞还有严格的尺度限制：连续素数 $a<b$ 的中点 $M=(a+b)/2$ 满足 $d_{\min}(M)=(b-a)/2$。ROUND05 将已知素数大间隔结果转移到这里，排除了统一的 $O(\log M)$ 最近对搜索半径；不能因有限样本里 $d$ 小，就设定这种普遍上界。[S22]

最新几何分支将素数对表示为两簇直线的交点，再研究条纹、矩形与和集。辅助候选集合覆盖每个偶数可以证明，但同时要求两个坐标都是素数，仍然是待解决的部分。[S23]

更具体的新目标是“空洞的截止期限”。令 $p_n$ 为第 $n$ 个奇素数，

$$
U_n=\{p_i+p_j:i,j\le n\},\quad
E_n=\{6,8,\ldots,2p_n\}\setminus U_n.
$$

新增一行和集 $V_{n+1}=\{p_{n+1}+p_i:i\le n+1\}$，新增待覆盖偶数 $W_{n+1}$，则

$$
E_{n+1}=(E_n\cup W_{n+1})\setminus V_{n+1}.
$$

若某个空洞 $N<p_{n+1}+3$，后续更大素数已经无法填它。**尚缺的正是不允许空洞越过这条边界的独立不变量。** 递推式本身不会保证按时填洞。[S24]

序号坐标 $p_m+p_n=N$ 与 $m\log m+n\log n\approx N$ 的曲线，以及加入 $\log\log n-1$ 的修正，也完成了小范围对照。它们是趋势近似，不能保证精确整数和有格点。[S25]

## 6. 哪些结论已经撤回或应降级

| 旧说法或易误读点 | 当前应采用的结论 |
|---|---|
| L1 显示“亚二项刚性” | 原条件零模型不合适；改正后存在过度离散，旧解释撤回 |
| 方差已经确定是 $x\log^3x$ 或 $x\log^{2.5}x$ | 有限范围有效指数变化，不能确立渐近对数律 |
| HL 四元组主项已解释方差，剩余可直接归于 GUE | 预测曾有约两倍偏差；相关解释撤回，所需误差精度不足 |
| B3 能将刚性分成“80% 筛法＋42% 额外部分” | 两侧中心化不一致；统一口径后原份额分解撤回 |
| 去背景后剩余是与局部结构无关的随机噪声 | 不成立：条件方差、协方差与跨尺度相关仍有算术依赖 |
| 配分函数能稳定预测负逸度附近的零点 | 部分早期成功与选根有关；奇偶性方向仍由未控涨落主导 |
| 全周期 CRT 有解，实际区间也一定有解 | 缺少有限区间迁移；周期长度可能远大于目标窗口 |
| 合法点不会被任何振子删除，所以必有合法点 | 前半句是正确保留性质；没有证明初始候选中必有完整合法点 |
| 窄尾段通常无删除，所以全系统必存活 | 密度一冗余不排除单个例外；前缀也可能为空 |
| 几何候选覆盖、渐近曲线靠近散点就证明合法覆盖 | 仍缺同时素性与精确格点相交保证 |

前六项依据阶段报告的后置勘误和台账修订；引用旧文时应连同修订阅读。[S3], [S4] 后四项的边界见各自近期研究文件。[S12], [S15]–[S17], [S23]–[S25]

## 7. 数据做到多大：需要区分全量、窗口与抽样

| 工作 | 仓库记录的范围 | 可以说明什么 |
|---|---|---|
| AI 初期数据 | 约 10 万条，按数量级分桶，设计覆盖至 $4\times10^{18}$ | 是跨数量级样本，不是该上界以下全体偶数验证 |
| 递归素数闭包 | 素数 $\le10^7$，664579 个全部可达 | 有限闭包覆盖成立；无限完备性未证 |
| 最近对/模相位档案 | $4\le N\le10^{10}$ 的全部偶数，共 4,999,999,999 个根；记录无缺失 | 原运行日志、矩阵和哈希的归档结论；大中点搜索设有 $d\le100000$ 的实验上限，本次没有重跑 |
| O 系列 GPU 检验 | 选定窗口推进至约 $3.65\times10^{10}$ | 是统计窗口扩展，不代表连续全域覆盖到该值 |
| 近期支持集实验 | 全量至 $N=100000$，部分后续条件检验使用抽样带 | 给出有限几何、重叠与极值数据 |
| 近期几何复算 | $4\le N\le10000$，4999 个偶数全部找到最近对 | 最大最近距离为 228，发生在 $7102=3323+3779$；无无限外推 |
| M3 大数探针 | 含 1024 位输入场景的抽样/数字模型检验 | 支持负载机制的探索，不是该位数全部整数的证明 |

来源依次为早期实验文档及 [S10]–[S13]、[S3], [S4]、[S20]、[S23]、[S7]。本地 O25 仅见分段 Liouville 筛脚本和测试产物；不能将它列作已完成的 $10^{10}$ 研究结果。

## 8. 卡点的层次与后续取舍

**第一层：局部可容许到真实区间非空。** CRT、欧拉乘积和小素数筛解释哪些剩余类允许出现，但缺少能一直用到平方根截止的实际区间下界。这是模相位、振子、Kalman 和尾预算共同遇到的墙。

**第二层：一侧素性到两侧同时素性。** 单侧密度、总熵、谱幅度、Liouville 奇偶性或低阶统计，尚未提供足以排除反射两侧完全错开的信息。已有一些精确反模型说明，某类粗统计仍允许缺失指定总和；这些反模型不是哥德巴赫反例。[S14]

**第三层：平均或密度一到每个目标。** 高相关、近高斯、成功比例趋于 1、平均删除很小，都容许极少数坏输入。设一个正背景分解为 $r(N)=B(N)+e(N)$，真正需要的是每个目标的单侧界 $e(N)>-B(N)$；没有必要要求更强的双侧界，但当前连所需单侧界也未证明。[S3]

**第四层：避免把目标藏进辅助条件。** “面积始终为正”“秩始终非零”“新增行及时填洞”“前缀大于尾部预算”，只有在独立证明这些条件后才推进根目标。若条件本身只是重新计算最终素数对数，就仍然是等价表达。

基于现有材料，建议后续按以下顺序收敛；这是研究建议，不表示本次启动这些工作：

1. **先收口已有理论成果。** 将三次函数域定理、适用条件、勘误与文献定位整理成稳定入口；对定理 Q 安排真正独立的证明审阅。不要把二者的证据等级混合。
2. **每条活跃路线只保留一个精确缺失命题。** 振子路线要的是实际区间的独立存活界；几何路线要的是防止空洞越过截止边界的不变量。新构造必须说明具体新增了哪条估计。
3. **把统计发现保留为统计发现。** Q8、O 系列和模相位很适合形成可复验报告；若目标是证明，继续扩大规模或增加振子形状的收益有限，除非先提出能被证明或证伪的新机制。
4. **统一研究入口。** `main` 仍主要是初始工程内容；`gb/hub` 汇总较早研究，近期振子与几何在独立分支。研究树 v1.39 也明确不覆盖全部历史。后续应维护一个跨分支索引，避免将一个分支的“当前焦点”误认为整个仓库的唯一进展。

## 9. 本次采用的分支快照

| 分支 | 读取时 HEAD | 主要内容 |
|---|---|---|
| `gb/hub` | `4aa03fc` | 统计、勘误、台账、M3 汇总 |
| `gb/R14-cubic-moments` | `b93f5c5` | 三次函数域证明与交叉审阅 |
| `gb/M1-liouville-ladder` | `b6cdf11` | M1–M3 详细研究记录 |
| `gb/prime-recursive-generation` | `4283397` | 递归、模相位与原三角振子路线 |
| `gb/smooth-exponential-oscillators` | `ccbeab7` | 指数/饱和振子与研究树 |
| `gb/kalman-oscillator-inverse-design` | `a8d6529` | Kalman 与图结构 |
| `gb/prime-pair-empirical-structure` | `b666cc2` | 支持集演化、中心空洞与素数间隔 |
| `gb/geometric-intersection-20261204` | `944a858` | 几何交点、空洞动力学、素数序号 |

本次核对了远端 55 个分支的清单，并按上述主题读取主要报告、证明状态和后续修订。没有逐个复算所有脚本。原工作区的其他未提交内容未纳入本总结的提交。

## 10. 证据索引

以下为仓库一手记录；统计数据按原报告口径引用，证明状态按相应审阅或草稿的明确标注引用。

| 编号 | 文件与内容 |
|---|---|
| S1 | [AI 基线与 NULL 对照](https://github.com/FanYangGenAI/goldbach/blob/4aa03fc0a49d692fa1fb5c1714ea3c456b79df25/docs/null_model_verification.md) |
| S2 | [修复后重训与未通过项](https://github.com/FanYangGenAI/goldbach/blob/4aa03fc0a49d692fa1fb5c1714ea3c456b79df25/docs/wpf_f4a_report.md) |
| S3 | [L/Q/B/O 阶段总报告与勘误](https://github.com/FanYangGenAI/goldbach/blob/4aa03fc0a49d692fa1fb5c1714ea3c456b79df25/docs/research/stage_report_2026-11-24.md) |
| S4 | [研究台账，包含 M1–M3 后续](https://github.com/FanYangGenAI/goldbach/blob/4aa03fc0a49d692fa1fb5c1714ea3c456b79df25/docs/research/lessons_ledger.md) |
| S5 | [三次函数域六个矩的交叉审阅](https://github.com/FanYangGenAI/goldbach/blob/b93f5c51771c30b9b82e3b39b2a3ef849dfa5528/research/R14_cubic_moments/crossreview_M2.md) |
| S6 | [GRH 下定理 Q 的证明草稿](https://github.com/FanYangGenAI/goldbach/blob/4aa03fc0a49d692fa1fb5c1714ea3c456b79df25/docs/research/M3_theorem_Q_full_proof.md) |
| S7 | [Q⁺ / P 的条件与缺口](https://github.com/FanYangGenAI/goldbach/blob/4aa03fc0a49d692fa1fb5c1714ea3c456b79df25/docs/research/M3_conditional_results_2026-11-28.md) |
| S8 | [Liouville 阶梯与 z=2 障碍](https://github.com/FanYangGenAI/goldbach/blob/b6cdf11ae45dece92e690b78792824877c597137/research/M1_liouville_ladder/RESULTS.md) |
| S9 | [反射图、多尺度方案与暂停原因](https://github.com/FanYangGenAI/goldbach/blob/b6cdf11ae45dece92e690b78792824877c597137/research/M2_reflection_recursion/RESULTS.md) |
| S10 | [递归素数闭包的定义与有限验证](https://github.com/FanYangGenAI/goldbach/blob/4283397a2053fec77833a3596c8e2aa70456ba1a/research/prime_recursive_generation/README.md) |
| S11 | [递归链、模 210 与一百亿档案](https://github.com/FanYangGenAI/goldbach/blob/4283397a2053fec77833a3596c8e2aa70456ba1a/research/prime_recursive_generation/recursive_phase/MEMO.md) |
| S12 | [更大模数、半周期偏移与 84 个空格](https://github.com/FanYangGenAI/goldbach/blob/4283397a2053fec77833a3596c8e2aa70456ba1a/research/prime_recursive_generation/recursive_phase/larger_moduli/MEMO.md) |
| S13 | [跨层统计与外推检验](https://github.com/FanYangGenAI/goldbach/blob/4283397a2053fec77833a3596c8e2aa70456ba1a/research/prime_recursive_generation/recursive_phase/depth_joint/MEMO.md) |
| S14 | [振子研究树 v1.39 与搁置记录](https://github.com/FanYangGenAI/goldbach/blob/ccbeab705e1cd748a1a9f1d4014686af9d131c05/research/prime_recursive_generation/recursive_phase/RESEARCH_TREE.md) |
| S15 | [Fejér 指数振子精确构造](https://github.com/FanYangGenAI/goldbach/blob/ccbeab705e1cd748a1a9f1d4014686af9d131c05/research/prime_recursive_generation/recursive_phase/SMOOTH_EXPONENTIAL_OSCILLATORS.md) |
| S16 | [饱和惩罚与固定谷底](https://github.com/FanYangGenAI/goldbach/blob/ccbeab705e1cd748a1a9f1d4014686af9d131c05/research/prime_recursive_generation/recursive_phase/SATURATING_OSCILLATOR_DESIGN.md) |
| S17 | [末端三角预算及单点边界](https://github.com/FanYangGenAI/goldbach/blob/ccbeab705e1cd748a1a9f1d4014686af9d131c05/research/prime_recursive_generation/recursive_phase/SATURATING_OSCILLATOR_TRIANGULAR_TERMINAL_BUDGET.md) |
| S18 | [Kalman 均值正性、秩恒等式与早期筛界](https://github.com/FanYangGenAI/goldbach/blob/a8d65296360e78e530652544ba404588e30b32af/research/kalman_oscillator_inverse_design/ROUND01.md) |
| S19 | [邻接图退化与有限作用范围障碍](https://github.com/FanYangGenAI/goldbach/blob/a8d65296360e78e530652544ba404588e30b32af/research/kalman_oscillator_inverse_design/ROUND02.md) |
| S20 | [跨偶数支持集、相关与重叠](https://github.com/FanYangGenAI/goldbach/blob/b666cc217caf479aa7d64c488919fbf2f4705be7/research/prime_pair_empirical_structure/ROUND02.md) |
| S21 | [条件零模型与局部可容许性](https://github.com/FanYangGenAI/goldbach/blob/b666cc217caf479aa7d64c488919fbf2f4705be7/research/prime_pair_empirical_structure/ROUND03.md) |
| S22 | [素数大间隔向中心空洞的转移](https://github.com/FanYangGenAI/goldbach/blob/b666cc217caf479aa7d64c488919fbf2f4705be7/research/prime_pair_empirical_structure/ROUND05.md) |
| S23 | [三簇直线与有限复算](https://github.com/FanYangGenAI/goldbach/blob/944a85848aa33b95ad31417b35d75b88be5f2e31/docs/research/20261204_geometric_intersections.md) |
| S24 | [临时空洞、永久空洞与精确递推](https://github.com/FanYangGenAI/goldbach/blob/944a85848aa33b95ad31417b35d75b88be5f2e31/docs/research/20261205_hole_dynamics.md) |
| S25 | [素数序号坐标与渐近曲线](https://github.com/FanYangGenAI/goldbach/blob/944a85848aa33b95ad31417b35d75b88be5f2e31/docs/research/20261205_prime_index_asymptotics.md) |

[S1]: https://github.com/FanYangGenAI/goldbach/blob/4aa03fc0a49d692fa1fb5c1714ea3c456b79df25/docs/null_model_verification.md

[S2]: https://github.com/FanYangGenAI/goldbach/blob/4aa03fc0a49d692fa1fb5c1714ea3c456b79df25/docs/wpf_f4a_report.md

[S3]: https://github.com/FanYangGenAI/goldbach/blob/4aa03fc0a49d692fa1fb5c1714ea3c456b79df25/docs/research/stage_report_2026-11-24.md

[S4]: https://github.com/FanYangGenAI/goldbach/blob/4aa03fc0a49d692fa1fb5c1714ea3c456b79df25/docs/research/lessons_ledger.md

[S5]: https://github.com/FanYangGenAI/goldbach/blob/b93f5c51771c30b9b82e3b39b2a3ef849dfa5528/research/R14_cubic_moments/crossreview_M2.md

[S6]: https://github.com/FanYangGenAI/goldbach/blob/4aa03fc0a49d692fa1fb5c1714ea3c456b79df25/docs/research/M3_theorem_Q_full_proof.md

[S7]: https://github.com/FanYangGenAI/goldbach/blob/4aa03fc0a49d692fa1fb5c1714ea3c456b79df25/docs/research/M3_conditional_results_2026-11-28.md

[S8]: https://github.com/FanYangGenAI/goldbach/blob/b6cdf11ae45dece92e690b78792824877c597137/research/M1_liouville_ladder/RESULTS.md

[S9]: https://github.com/FanYangGenAI/goldbach/blob/b6cdf11ae45dece92e690b78792824877c597137/research/M2_reflection_recursion/RESULTS.md

[S10]: https://github.com/FanYangGenAI/goldbach/blob/4283397a2053fec77833a3596c8e2aa70456ba1a/research/prime_recursive_generation/README.md

[S11]: https://github.com/FanYangGenAI/goldbach/blob/4283397a2053fec77833a3596c8e2aa70456ba1a/research/prime_recursive_generation/recursive_phase/MEMO.md

[S12]: https://github.com/FanYangGenAI/goldbach/blob/4283397a2053fec77833a3596c8e2aa70456ba1a/research/prime_recursive_generation/recursive_phase/larger_moduli/MEMO.md

[S13]: https://github.com/FanYangGenAI/goldbach/blob/4283397a2053fec77833a3596c8e2aa70456ba1a/research/prime_recursive_generation/recursive_phase/depth_joint/MEMO.md

[S14]: https://github.com/FanYangGenAI/goldbach/blob/ccbeab705e1cd748a1a9f1d4014686af9d131c05/research/prime_recursive_generation/recursive_phase/RESEARCH_TREE.md

[S15]: https://github.com/FanYangGenAI/goldbach/blob/ccbeab705e1cd748a1a9f1d4014686af9d131c05/research/prime_recursive_generation/recursive_phase/SMOOTH_EXPONENTIAL_OSCILLATORS.md

[S16]: https://github.com/FanYangGenAI/goldbach/blob/ccbeab705e1cd748a1a9f1d4014686af9d131c05/research/prime_recursive_generation/recursive_phase/SATURATING_OSCILLATOR_DESIGN.md

[S17]: https://github.com/FanYangGenAI/goldbach/blob/ccbeab705e1cd748a1a9f1d4014686af9d131c05/research/prime_recursive_generation/recursive_phase/SATURATING_OSCILLATOR_TRIANGULAR_TERMINAL_BUDGET.md

[S18]: https://github.com/FanYangGenAI/goldbach/blob/a8d65296360e78e530652544ba404588e30b32af/research/kalman_oscillator_inverse_design/ROUND01.md

[S19]: https://github.com/FanYangGenAI/goldbach/blob/a8d65296360e78e530652544ba404588e30b32af/research/kalman_oscillator_inverse_design/ROUND02.md

[S20]: https://github.com/FanYangGenAI/goldbach/blob/b666cc217caf479aa7d64c488919fbf2f4705be7/research/prime_pair_empirical_structure/ROUND02.md

[S21]: https://github.com/FanYangGenAI/goldbach/blob/b666cc217caf479aa7d64c488919fbf2f4705be7/research/prime_pair_empirical_structure/ROUND03.md

[S22]: https://github.com/FanYangGenAI/goldbach/blob/b666cc217caf479aa7d64c488919fbf2f4705be7/research/prime_pair_empirical_structure/ROUND05.md

[S23]: https://github.com/FanYangGenAI/goldbach/blob/944a85848aa33b95ad31417b35d75b88be5f2e31/docs/research/20261204_geometric_intersections.md

[S24]: https://github.com/FanYangGenAI/goldbach/blob/944a85848aa33b95ad31417b35d75b88be5f2e31/docs/research/20261205_hole_dynamics.md

[S25]: https://github.com/FanYangGenAI/goldbach/blob/944a85848aa33b95ad31417b35d75b88be5f2e31/docs/research/20261205_prime_index_asymptotics.md
