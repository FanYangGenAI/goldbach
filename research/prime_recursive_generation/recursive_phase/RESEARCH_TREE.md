# Goldbach Research Tree — v1.89

- 更新日期：2026-12-14
- 状态：用户已确认层级编码方案；本文件为当前递归/振子研究主线的长期导航入口。
- 当前焦点：**R.2.5.8.5.4.1 — 按最小素因子统计合数端点**
- 根目标：**R — 证明强哥德巴赫猜想**
- 基线：93731e39827479a03b6575939f87083f74e1c605
- 范围：覆盖当前递归、振子、傅里叶及相关搁置路线。更早期的圆法、二点关联、量子/群模型等历史研究尚未完整审计纳入；不得将本树理解为整个仓库的历史成果清单。

## 1. 编码与维护原则

1. 根节点永久编号 R；第一级 R.1、R.2……；子节点依次追加 .1、.2……。
2. 删除最后一段编号即得到直接父节点。例如 R.2.5.4.4.4 的直接父节点为 R.2.5.4.4。
3. 每个节点 ID 唯一且永久，不因新节点、暂停、失败或完成而重排或复用。
4. 新方向按直接父节点的下一个未使用子编号追加。例如 R.2.5.4 下的新路线为 R.2.5.4.5。
5. 如发现研究节点原有归属不妥，保留旧 ID 与历史记录，通过交叉引用或新节点说明修订，不静默重编号。
6. 研究树表达研究分解与探索路径；数学证明依赖另行标明。兄弟节点之间可以有证明依赖。并非所有子节点都必须成功，亦非所有子节点成功就自动证明父节点。
7. 研究节点 ID 与 Git branch 名称无必然对应关系；不为每个节点自动创建 Git branch。
8. 每次恢复研究先读取本文件，明确根目标、当前焦点和返回路径。每次进入新子问题、改变焦点、发现反例、取得成果或提交新的研究结果时同步更新本文件。
9. 任何结论均注明假设、适用范围与证据类型；反例与无效路线永久保留。
10. 当前焦点与数学状态分开：正在研究不意味着已有证明，暂停不意味着已否定。
11. 用户授权自主选择技术细节与研究分支；对用户的日常汇报以 GO/NO-GO/待定、关键证据、父目标进展、调整方案和 commit 为主，完整数学细节保存在仓库。无需逐次请求用户审阅技术推导。此约定不表示后台持续执行。

### 状态词汇

- OPEN：数学目标尚未解决。
- EXACT：定义、恒等式或等价建模已完成，不代表存在性已经证明。
- PROVED：指定范围内的局部定理已证明；须保留全部假设。
- EXPERIMENT：有限数值验证已完成，不能替代普遍定理。
- PARKED：暂缓；记录恢复条件。
- REFUTED：所声明的具体假设已被反例否定；并不自动否定父路线。
- ACTIVE：当前研究焦点标记，与上述数学状态并列使用。

## 2. 研究树总览

```text
R 证明强哥德巴赫猜想 [OPEN]
├── R.1 素数对与级联递归框架 [OPEN]
│   ├── R.1.1 最大合法素数 p* 的定义 [EXACT]
│   ├── R.1.2 中心距离 d* 的坐标变换 [EXACT]
│   ├── R.1.3 递归层级之间的数学关系 [PARKED]
│   └── R.1.4 不同模数下的递归分布规律 [PARKED]
├── R.2 振子叠加系统的非空性证明 [OPEN]
    ├── R.2.1 单振子的数学定义及例外处理 [EXACT]
    ├── R.2.2 CRT 与完整周期正密度 [EXACT]
    ├── R.2.3 集合覆盖与希尔伯特空间投影 [EXACT]
    ├── R.2.4 素数与半素数比较 [PARKED]
    │   ├── R.2.4.1 C_PP > C_SS 的充分条件 [EXACT]
    │   └── R.2.4.2 Liouville 函数负偏差 [PARKED]
    ├── R.2.5 有限区间傅里叶分析 [OPEN]
        ├── R.2.5.1 对称振子的实数傅里叶系数 [EXACT]
        ├── R.2.5.2 Fejér 核与正权重 [EXACT]
        ├── R.2.5.3 正负频谱自动补偿假设 [REFUTED]
        ├── R.2.5.4 逐层振子非空性证明 [OPEN, PARKED]
            ├── R.2.5.4.1 Parseval 能量充分条件 [PROVED]
            ├── R.2.5.4.2 余数桶集中度与数值验证 [EXPERIMENT]
            ├── R.2.5.4.3 单频率消灭指纹 [PROVED]
            ├── R.2.5.4.4 振子的新增排除能力 [OPEN, PARKED]
                ├── R.2.5.4.4.1 特殊振子的冗余性证明 [PROVED]
                ├── R.2.5.4.4.2 大振子的新增排除上界 [PROVED]
                ├── R.2.5.4.4.3 剩余振子的整体排除预算 [EXPERIMENT]
                ├── R.2.5.4.4.4 普遍成立的解析不等式 [OPEN, PARKED]
                    ├── R.2.5.4.4.4.1 小振子幸存数量下界 f(N) [OPEN, PARKED]
                    │   ├── R.2.5.4.4.4.1.1 完整 CRT 周期下界 [PROVED, restricted]
                    │   ├── R.2.5.4.4.4.1.2 经典二维下界筛及可达阈值 [PROVED, restricted]
                    │   └── R.2.5.4.4.4.1.3 立方根尺度 CRT 背景数值审计 [EXPERIMENT]
                    ├── R.2.5.4.4.4.2 大振子排除数量上界 g(N) [OPEN, PARKED]
                    │   ├── R.2.5.4.4.4.2.1 固定辅助阈值渐近失效 [PROVED]
                    │   ├── R.2.5.4.4.4.2.2 增长阈值下的正确数量级上界 [PROVED]
                    │   └── R.2.5.4.4.4.2.3 前缀预算与 PP/SS 判据的恒等关系 [EXACT]
                    └── R.2.5.4.4.4.3 证明 f(N) > g(N) [OPEN, PARKED]
                └── R.2.5.4.4.5 幸存位置的平方差结构 [OPEN, PARKED]
                    ├── R.2.5.4.4.5.1 单层平方差 gcd 判据 [PROVED]
                    ├── R.2.5.4.4.5.2 无限周期集合的精确 gcd [PROVED]
                    ├── R.2.5.4.4.5.3 有限候选区间逐层审计 [EXPERIMENT]
                    ├── R.2.5.4.4.5.4 平方差结构的有限区间迁移 [OPEN, PARKED]
                    │   ├── R.2.5.4.4.5.4.1 余数桶容量约束 [PROVED]
                    │   ├── R.2.5.4.4.5.4.2 标准筛法范围内的有限gcd精确不变量 [PROVED, restricted]
                    │   └── R.2.5.4.4.5.4.3 终态见证单调性及百亿范围抽样 [EXPERIMENT]
                    └── R.2.5.4.4.5.5 局部幸存位置的构造 [OPEN, PARKED]
                        ├── R.2.5.4.4.5.5.1 固定半径局部修复假设 [REFUTED]
                        ├── R.2.5.4.4.5.5.2 平方半径修复蕴含孪生素数猜想 [PROVED]
                        └── R.2.5.4.4.5.5.3 CRT 对抗构造实例 [EXPERIMENT]
            ├── R.2.5.4.5 跨偶数振子系统的联合研究 [OPEN, PARKED: common-endpoint transport]
                ├── R.2.5.4.5.1 共同端点的 CRT 障碍 [PROVED]
                ├── R.2.5.4.5.2 固定间隔传递蕴含素数对问题 [PROVED]
                └── R.2.5.4.5.3 相邻偶数共同端点审计 [EXPERIMENT]
            └── R.2.5.4.6 反例传播机制 [OPEN, PARKED]
                ├── R.2.5.4.6.1 固定截止周期性不等于反例传播 [PROVED]
                ├── R.2.5.4.6.2 保持素数边缘分布的稀疏删减反模型 [PROVED]
                └── R.2.5.4.6.3 密度一覆盖与无限稀疏空洞相容 [PROVED]
        ├── R.2.5.5 全局频谱轨道及统计量约束 [OPEN, PARKED: summaries only]
            ├── R.2.5.5.1 相同gcd类型的全频谱置换不变量 [PROVED]
            └── R.2.5.5.2 仅凭无序频谱与窗口长度决定非空 [REFUTED]
        ├── R.2.5.6 按分母分组的频谱消去 [OPEN, PARKED]
            ├── R.2.5.6.1 低分母块一致误差界 [PROVED]
            └── R.2.5.6.2 高分母尾项固定符号假设 [REFUTED]
        ├── R.2.5.7 光滑三角多项式振子重设计 [OPEN]
            ├── R.2.5.7.1 保持整数零点的解析振子 [PROVED]
            ├── R.2.5.7.2 五模频谱与符号 [EXACT]
            └── R.2.5.7.3 全截止乘积的有限整数和正性 [OPEN]
                ├── R.2.5.7.3.1 Dirichlet-Poincaré 导数能量充分条件 [PROVED]
                ├── R.2.5.7.3.2 完整周期精确能量及一致上界 [PROVED]
                ├── R.2.5.7.3.3 实际区间及单位区间能量验算 [EXPERIMENT]
                ├── R.2.5.7.3.4 局部导数能量非空证书 [OPEN]
                └── R.2.5.7.3.5 逐点导数与位移对数曲率 [OPEN, PARKED]
                    ├── R.2.5.7.3.5.1 整数点一阶导数代数分类 [PROVED]
                    ├── R.2.5.7.3.5.2 严格对数凹性与导数集合恒等式 [PROVED]
                    ├── R.2.5.7.3.5.3 位移对数曲率充分条件 [PROVED]
                    ├── R.2.5.7.3.5.4 整数点及位移曲率数值审计 [EXPERIMENT]
                    └── R.2.5.7.3.5.5 位移对数曲率最小值的一致上界 [OPEN, PARKED]
                        ├── R.2.5.7.3.5.5.1 曲率极点求和分解 [PROVED]
                        ├── R.2.5.7.3.5.5.2 大振子非局部曲率一致上界 [PROVED]
                        ├── R.2.5.7.3.5.5.3 固定位移平均值路线障碍 [PROVED]
                        ├── R.2.5.7.3.5.5.4 百万范围曲率数值审计 [EXPERIMENT]
                        └── R.2.5.7.3.5.5.5 低曲率位置的独立选择机制 [OPEN, PARKED]
                            ├── R.2.5.7.3.5.5.5.1 完整周期最小值可分离恒等式 [PROVED]
                            ├── R.2.5.7.3.5.5.5.2 固定位移完整周期最小值统一上界 [PROVED]
                            ├── R.2.5.7.3.5.5.5.3 最大前缀逐振子最优选择策略 [REFUTED]
                            ├── R.2.5.7.3.5.5.5.4 最大前缀最优选择有限实验 [EXPERIMENT]
                            └── R.2.5.7.3.5.5.5.5 有限区间整体曲率超额预算 [OPEN, PARKED]
                                ├── R.2.5.7.3.5.5.5.5.1 统一0.083超额预算假设 [REFUTED]
                                ├── R.2.5.7.3.5.5.5.5.2 自适应位移全振子残差界与重数恢复 [PROVED]
                                └── R.2.5.7.3.5.5.5.5.3 整体预算及自适应位移数值审计 [EXPERIMENT]
        └── R.2.5.8 光滑指数振子与加法惩罚系统 [OPEN]
            ├── R.2.5.8.1 Fejér核精确整除指示插值 [PROVED]
            ├── R.2.5.8.2 指数连乘与光滑惩罚连加等价 [PROVED]
            ├── R.2.5.8.3 N=100逐层叠加示例 [EXACT]
            ├── R.2.5.8.4 光滑加法系统的有限区间零点证书 [OPEN, PARKED]
                ├── R.2.5.8.4.1 加法系统精确频谱 [PROVED]
                ├── R.2.5.8.4.2 连续阈值1与整数合法性取整定理 [PROVED]
                ├── R.2.5.8.4.3 与旧位移曲率的精确关系 [PROVED]
                ├── R.2.5.8.4.4 四分之一位移数值审计 [EXPERIMENT]
                ├── R.2.5.8.4.5 有限区间低能量子水平集的独立存在性 [OPEN, PARKED]
                    ├── R.2.5.8.4.5.1 sinc平方插值与整数点曲率 [PROVED]
                    ├── R.2.5.8.4.5.2 低能量连通分量与单谷底结构 [PROVED]
                    ├── R.2.5.8.4.5.3 谷底宽度及面积的双边界 [PROVED]
                    ├── R.2.5.8.4.5.4 谷底面积数值审计 [EXPERIMENT]
                    └── R.2.5.8.4.5.5 低能量面积的独立谱下界 [OPEN]
                        ├── R.2.5.8.4.5.5.1 多项式Rayleigh加权充分条件 [PROVED]
                        ├── R.2.5.8.4.5.5.2 真实区间固定次数多项式障碍 [PROVED]
                        ├── R.2.5.8.4.5.5.3 多项式滤波数值审计 [EXPERIMENT]
                        └── R.2.5.8.4.5.5.4 增长阶滤波或独立空间证书 [OPEN, PARKED]
                            ├── R.2.5.8.4.5.5.4.1 精确整数容斥滤波 [PROVED]
                            ├── R.2.5.8.4.5.5.4.2 精确整数审计 [EXPERIMENT]
                            └── R.2.5.8.4.5.5.4.3 条件性连续次数上界 [PROVED]
                └── R.2.5.8.4.6 空间依赖的傅里叶谱矩阵 [OPEN]
                    ├── R.2.5.8.4.6.1 空间Rayleigh矩阵与半正定累加 [PROVED]
                    ├── R.2.5.8.4.6.2 有限区间低带宽网格基障碍 [PROVED]
                    ├── R.2.5.8.4.6.3 小素数单体谐波空间障碍 [PROVED]
                    ├── R.2.5.8.4.6.4 空间谱矩阵数值审计 [EXPERIMENT]
                    └── R.2.5.8.4.6.5 多振子联合频率空间证书 [OPEN]
                        ├── R.2.5.8.4.6.5.1 CRT条件联合空间与分块三对角结构 [PROVED]
                        ├── R.2.5.8.4.6.5.2 全周期关联阶数能量下界 [PROVED]
                        ├── R.2.5.8.4.6.5.3 真实区间固定及缓慢增长阶前缀障碍 [PROVED]
                        ├── R.2.5.8.4.6.5.4 联合频率数值审计 [EXPERIMENT]
                        └── R.2.5.8.4.6.5.5 全截止相位敏感空间证书 [OPEN]
                            ├── R.2.5.8.4.6.5.5.1 二频广义特征值精确公式 [PROVED]
                            ├── R.2.5.8.4.6.5.5.2 素数首谐波统一Gram界 [PROVED]
                            ├── R.2.5.8.4.6.5.5.3 大素数首谐波带宽渐近平坦性 [PROVED]
                            ├── R.2.5.8.4.6.5.5.4 全截止首谐波空间障碍 [PROVED]
                            ├── R.2.5.8.4.6.5.5.5 近频对与Gram数值审计 [EXPERIMENT]
                            └── R.2.5.8.4.6.5.5.6 高次谐波共振与独立空间证书 [OPEN]
                                ├── R.2.5.8.4.6.5.5.6.1 高次谐波差频CRT精确构造 [PROVED]
                                ├── R.2.5.8.4.6.5.5.6.2 二频共振降能渐近式 [PROVED]
                                ├── R.2.5.8.4.6.5.5.6.3 有限共振簇实际区间障碍 [PROVED]
                                ├── R.2.5.8.4.6.5.5.6.4 共振对及六维联合数值审计 [EXPERIMENT]
                                └── R.2.5.8.4.6.5.5.6.5 全截止分布式高次谐波空间 [OPEN, PARKED]
                                    ├── R.2.5.8.4.6.5.5.6.5.1 全截止整数单体空间及整数谱矩阵 [PROVED]
                                    ├── R.2.5.8.4.6.5.5.6.5.2 六例精确负二次型证书 [EXPERIMENT]
                                    └── R.2.5.8.4.6.5.5.6.5.3 全截止整数单体空间普遍成功 [REFUTED]
            └── R.2.5.8.5 指数惩罚重设计与独立幸存不变量 [OPEN]
                ├── R.2.5.8.5.1 光滑饱和惩罚递推 [PROVED]
                ├── R.2.5.8.5.2 固定谷底光滑插值 [PROVED]
                ├── R.2.5.8.5.3 固定谷底逐层幸存不变量 [OPEN, PARKED]
                    ├── R.2.5.8.5.3.1 固定谷底面积精确记账 [PROVED]
                    ├── R.2.5.8.5.3.2 局部几何泛函局限 [PROVED]
                    ├── R.2.5.8.5.3.3 仅凭形状及局部密度的普遍幸存 [REFUTED]
                    ├── R.2.5.8.5.3.4 相位轨道鲁棒裕度 [PROVED]
                    ├── R.2.5.8.5.3.5 非局部相关与平方余数轨道能量 [PROVED]
                    ├── R.2.5.8.5.3.6 真实前缀相位裕度审计 [EXPERIMENT]
                    └── R.2.5.8.5.3.7 真实相位与物理区间耦合不变量 [OPEN]
                        ├── R.2.5.8.5.3.7.1 真实相位乘积刚性 [PROVED]
                        ├── R.2.5.8.5.3.7.2 同截止区间早期前缀单射 [PROVED]
                        ├── R.2.5.8.5.3.7.3 大素数相位分离 [PROVED]
                        ├── R.2.5.8.5.3.7.4 同前缀前向平移幸存 [PROVED, restricted]
                        ├── R.2.5.8.5.3.7.5 同截止区间相位审计 [EXPERIMENT]
                        └── R.2.5.8.5.3.7.6 真实全灭的同步因子结构 [OPEN]
                            ├── R.2.5.8.5.3.7.6.1 末端新增删除精确因子公式 [PROVED]
                            ├── R.2.5.8.5.3.7.6.2 素数截止平方壳单删除定理 [PROVED]
                            ├── R.2.5.8.5.3.7.6.3 窄尾部确定性删除容量 [PROVED, restricted]
                            ├── R.2.5.8.5.3.7.6.4 窄尾部壳内密度一冗余 [PROVED, restricted]
                            ├── R.2.5.8.5.3.7.6.5 末端删除精确审计 [EXPERIMENT]
                            └── R.2.5.8.5.3.7.6.6 末端单点全灭与独立前缀下界 [OPEN, PARKED]
                                ├── R.2.5.8.5.3.7.6.6.1 单点末端等价边界 [EXACT]
                                ├── R.2.5.8.5.3.7.6.6.2 三角形因子域及确定性容量 [PROVED, restricted]
                                ├── R.2.5.8.5.3.7.6.6.3 短区间素数界改进壳内冗余 [PROVED, restricted]
                                └── R.2.5.8.5.3.7.6.6.4 三角域与删除预算审计 [EXPERIMENT]
                └── R.2.5.8.5.4 饱和系统的独立结构机制 [OPEN]
                    └── R.2.5.8.5.4.1 按最小素因子统计合数端点 [OPEN, ACTIVE]
                        ├── R.2.5.8.5.4.1.1 首次删除计数 [EXACT]
                        ├── R.2.5.8.5.4.1.2 总体及余数类的必要条件 [PROVED, restricted]
                        ├── R.2.5.8.5.4.1.3 短位移的几乎处处基准 [PROVED, restricted]
                        ├── R.2.5.8.5.4.1.4 指定端点的中心传递假设 [REFUTED]
                        ├── R.2.5.8.5.4.1.5 有限计数审计 [EXPERIMENT]
                        ├── R.2.5.8.5.4.1.6 联合余数类的离散度 [PROVED, restricted]
                        ├── R.2.5.8.5.4.1.7 分段筛选与逐点常数 [PROVED, restricted, review pending]
                        ├── R.2.5.8.5.4.1.8 按素因子个数限制合数尾部 [PROVED, restricted, review pending]
                        ├── R.2.5.8.5.4.1.9 单端分布与分层上界足以排除空窗 [REFUTED, restricted, review pending]
                        ├── R.2.5.8.5.4.1.10 双端奇偶偏差的充分阈值 [PROVED, restricted, review pending]
                        ├── R.2.5.8.5.4.1.11 带符号充分阈值的有理参数改进 [PROVED, restricted, review pending]
                        ├── R.2.5.8.5.4.1.12 粗数端点的单位 Möbius 转移 [PROVED, restricted, review pending]
                        ├── R.2.5.8.5.4.1.13 单位 Möbius 逐点构造的支持障碍 [REFUTED, restricted, review pending]
                        ├── R.2.5.8.5.4.1.14 单位 Möbius 带符号目标的有限审计 [EXPERIMENT]
                        ├── R.2.5.8.5.4.1.15 Chen 线性权重的斜率障碍 [PROVED, restricted, review pending]
                        ├── R.2.5.8.5.4.1.16 第二交换区域的斜率障碍 [PROVED, restricted, review pending]
                        ├── R.2.5.8.5.4.1.17 Chen 权非线性截断及独立目标审计 [CORRECTED, restricted + EXPERIMENT]
                        ├── R.2.5.8.5.4.1.18 Chen 截断权独立量的分解审计 [PROVED correction]
                        ├── R.2.5.8.5.4.1.19 Chen 截断权半权系数的正主项障碍 [PROVED, restricted]
                        ├── R.2.5.8.5.4.1.20 Chen 截断权参数族的端点优化审计 [PROVED lemma + EXPERIMENT]
                        ├── R.2.5.8.5.4.1.21 Chen 分扇区截断权的局部主项障碍 [PROVED, restricted]
                        ├── R.2.5.8.5.4.1.22 Chen 分扇区权的定量降权预算 [PROVED, restricted]
                        ├── R.2.5.8.5.4.1.23 Chen 分扇区坏贡献集中性的乐观审计 [EXPERIMENT]
                        ├── R.2.5.8.5.4.1.24 交换合数端点的四层精确恒等式 [PROVED]
                        ├── R.2.5.8.5.4.1.25 五因子交换端点的几何非稀薄性 [PROVED, restricted]
                        ├── R.2.5.8.5.4.1.26 五因子交换端点的分布水平障碍 [PROVED, restricted]
                        ├── R.2.5.8.5.4.1.27 超平方根分布结果对五因子层的适用性审计 [CORRECTED audit]
                        ├── R.2.5.8.5.4.1.28 五因子层的 Type II 系数覆盖与剩余假设 [PROVED decomposition / OPEN application]
                        ├── R.2.5.8.5.4.1.29 五因子层模权的可因子化支持障碍与一致水平缺口 [PROVED, restricted]
                        ├── R.2.5.8.5.4.1.30 增长余类水平缺口的精确五因子几何 [PROVED geometry + EXPERIMENT]
                        ├── R.2.5.8.5.4.1.31 最后水平缺口内五因子交换端点的独立上界 [PROVED, restricted]
                        ├── R.2.5.8.5.4.1.32 五因子主体的显式三卷积分解：可用核心与反例 [PROVED applicability audit]
                        ├── R.2.5.8.5.4.1.33 直接三卷积分组的全域窗口与覆盖审计 [PROVED necessary window + EXPERIMENT]
                        ├── R.2.5.8.5.4.1.34 直接三卷积分组的精确投影与三候选归约 [PROVED]
                        ├── R.2.5.8.5.4.1.35 直接三卷积分组的双多面体精确归约 [PROVED]
                        ├── R.2.5.8.5.4.1.36 双多面体的精确 rho 纤维消元 [PROVED analytic reduction + EXPERIMENT]
                        ├── R.2.5.8.5.4.1.37 全部五因子交换端点的独立逐偶数上界 [PROVED]
                        ├── R.2.5.8.5.4.1.38 奇数因子层的精确线性筛常数上界 [PROVED]
                        ├── R.2.5.8.5.4.1.39 三因子层的完整上界与朴素 switching 障碍 [PROVED]
                        ├── R.2.5.8.5.4.1.40 三因子层对 weighted switching 文献的适用性审计 [PROVED applicability audit]
                        ├── R.2.5.8.5.4.1.41 偶数因子层的总量减法障碍 [PROVED]
                        ├── R.2.5.8.5.4.1.42 消去偶数层后的联合端点充分目标 [PROVED equivalence / CONDITIONAL target]
                        ├── R.2.5.8.5.4.1.43 联合端点充分目标的有限审计 [EXPERIMENT]
                        ├── R.2.5.8.5.4.1.44 半素数端点的条件性主常数障碍 [CONDITIONAL theorem]
                        ├── R.2.5.8.5.4.1.45 整个截断权族的条件性半素数障碍 [CONDITIONAL route closure]
                        ├── R.2.5.8.5.4.1.46 新移位素数结果的适用性审计 [PROVED applicability audit]
                        ├── R.2.5.8.5.4.1.47 二次 Chen 占用项的半素数支撑障碍 [PROVED]
                        ├── R.2.5.8.5.4.1.48 半素数跨带二次权的 level-one 障碍 [PROVED, restricted]
                        ├── R.2.5.8.5.4.1.49 二次 Chen 权形式化的依赖边界 [PROVED audit]
                        ├── R.2.5.8.5.4.1.50 完整二次 marked expansion 的半素数零支撑 [PROVED]
                        ├── R.2.5.8.5.4.1.51 二次 Chen 权在中央半素数层的精确线性退化 [PROVED]
                        ├── R.2.5.8.5.4.1.52 短带占用统计的素数—半素数零型碰撞 [PROVED]
                        └── R.2.5.8.5.4.1.53 素数—半素数占用碰撞的尖锐平方根边界 [PROVED]
    └── R.2.6 低阶联合分布的非空性证书 [OPEN, PARKED]
        ├── R.2.6.1 精确低阶联合边缘推出共同幸存的抽象命题 [REFUTED]
        └── R.2.6.2 反模型阶数可增长至 c log log z [PROVED]
├── R.3 二点算术关联 [OPEN, PARKED]
    ├── R.3.1 差关联决定和关联正性假设 [REFUTED, generic sets]
    ├── R.3.2 三点关联与双谱的独立证书 [OPEN, PARKED]
        ├── R.3.2.1 素数阶循环群双谱重构 [PROVED]
        ├── R.3.2.2 高阶关联全局误差反模型 [PROVED]
        └── R.3.2.3 有限精确检查 [EXPERIMENT]
    ├── R.3.3 Möbius 除数截断 [OPEN, PARKED]
        ├── R.3.3.1 逐项非负尾项 [REFUTED]
        └── R.3.3.2 负部绝对质量下界 [PROVED]
    └── R.3.4 有符号除数尾项抵消 [OPEN, PARKED]
        └── R.3.4.1 偶数平均有符号抵消 [PROVED]
└── R.4 加法组合结构 [OPEN, PARKED]
    ├── R.4.1 最大加法扩张推出单点覆盖 [REFUTED, generic cyclic sets]
    └── R.4.2 缺失单点迫使大频谱系数 [REFUTED, generic cyclic sets]
```

R.1 与 R.2 是根目标下的兄弟研究方向：振子存在性证明不依赖递归跨层关系成立。R.2 使用 R.1.2 的坐标定义，但这是交叉依赖，不改变树的父子关系。

## 3. 文档索引与证据级别

| 简称 | 研究文档 | 对应历史提交 |
|---|---|---|
| MID | [MIDPOINT_SYMMETRIC_OSCILLATORS.md](MIDPOINT_SYMMETRIC_OSCILLATORS.md) | c169c3b |
| PAR | [PARSEVAL_SURVIVAL_CRITERION.md](PARSEVAL_SURVIVAL_CRITERION.md) | 3120ddd |
| COL | [PARSEVAL_COLLISION_EXPERIMENT.md](PARSEVAL_COLLISION_EXPERIMENT.md) | a28bde3 |
| TAIL | [TAIL_OSCILLATOR_BUDGET.md](TAIL_OSCILLATOR_BUDGET.md) | 93731e3 |
| PREFIX | [PREFIX_SURVIVAL_LOWER_BOUND.md](PREFIX_SURVIVAL_LOWER_BOUND.md) | 27f3227 |
| BUDGET | [TAIL_BUDGET_ASYMPTOTIC_AUDIT.md](TAIL_BUDGET_ASYMPTOTIC_AUDIT.md) | 2ef9cf9 |
| GEOM | [SQUARE_DIFFERENCE_GEOMETRY.md](SQUARE_DIFFERENCE_GEOMETRY.md) | 06ad3d0 |
| TRANSFER | [FINITE_SQUARE_GCD_TRANSFER.md](FINITE_SQUARE_GCD_TRANSFER.md) | 986408b |
| REPAIR | [LOCAL_WITNESS_REPAIR_OBSTRUCTION.md](LOCAL_WITNESS_REPAIR_OBSTRUCTION.md) | 78185ca |
| CROSS | [CROSS_EVEN_TRANSPORT_AUDIT.md](CROSS_EVEN_TRANSPORT_AUDIT.md) | 7b5f97d |
| PROP | [EXCEPTION_PROPAGATION_AUDIT.md](EXCEPTION_PROPAGATION_AUDIT.md) | 1f7970e |
| ORBIT | [GLOBAL_SPECTRAL_ORBIT_AUDIT.md](GLOBAL_SPECTRAL_ORBIT_AUDIT.md) | 603d773 |
| DENOM | [DENOMINATOR_GROUPED_FOURIER.md](DENOMINATOR_GROUPED_FOURIER.md) | ae109e9 |
| JOINT | [JOINT_MARGINAL_OBSTRUCTION.md](JOINT_MARGINAL_OBSTRUCTION.md) | 9150194 |
| SMOOTH | [SMOOTH_TRIGONOMETRIC_OSCILLATORS.md](SMOOTH_TRIGONOMETRIC_OSCILLATORS.md) | ecd744f |
| EXPOSC | [SMOOTH_EXPONENTIAL_OSCILLATORS.md](SMOOTH_EXPONENTIAL_OSCILLATORS.md) | 8bd2c09 |
| ROUND | [EXPONENTIAL_OSCILLATOR_SPECTRUM_AND_ROUNDING.md](EXPONENTIAL_OSCILLATOR_SPECTRUM_AND_ROUNDING.md) | 1f97288 |
| SUBLEVEL | [EXPONENTIAL_OSCILLATOR_SUBLEVEL_GEOMETRY.md](EXPONENTIAL_OSCILLATOR_SUBLEVEL_GEOMETRY.md) | 1258ffb |
| POLYFILTER | [EXPONENTIAL_OSCILLATOR_POLYNOMIAL_FILTERS.md](EXPONENTIAL_OSCILLATOR_POLYNOMIAL_FILTERS.md) | 150d17d |
| INTFILTER | [EXPONENTIAL_OSCILLATOR_INTEGER_FILTERS.md](EXPONENTIAL_OSCILLATOR_INTEGER_FILTERS.md) | 34e1cfe |
| SPATIAL | [EXPONENTIAL_OSCILLATOR_SPATIAL_SPECTRUM.md](EXPONENTIAL_OSCILLATOR_SPATIAL_SPECTRUM.md) | 4e15775 |
| JOINTFREQ | [EXPONENTIAL_OSCILLATOR_JOINT_FREQUENCIES.md](EXPONENTIAL_OSCILLATOR_JOINT_FREQUENCIES.md) | 5ca1eff |
| NEARFREQ | [EXPONENTIAL_OSCILLATOR_NEAR_FREQUENCY_OBSTRUCTION.md](EXPONENTIAL_OSCILLATOR_NEAR_FREQUENCY_OBSTRUCTION.md) | 87d520c |
| HIGHRES | [EXPONENTIAL_OSCILLATOR_HIGH_HARMONIC_RESONANCE.md](EXPONENTIAL_OSCILLATOR_HIGH_HARMONIC_RESONANCE.md) | 6281b49 |
| INTSPEC | [EXPONENTIAL_OSCILLATOR_INTEGER_SPECTRUM.md](EXPONENTIAL_OSCILLATOR_INTEGER_SPECTRUM.md) | b34b8bf |
| SATDES | [SATURATING_OSCILLATOR_DESIGN.md](SATURATING_OSCILLATOR_DESIGN.md) | b5a281d |
| SATPHASE | [SATURATING_OSCILLATOR_AREA_AND_PHASE.md](SATURATING_OSCILLATOR_AREA_AND_PHASE.md) | 1c27856 |
| RIGID | [SATURATING_OSCILLATOR_COHERENT_PHASE_RIGIDITY.md](SATURATING_OSCILLATOR_COHERENT_PHASE_RIGIDITY.md) | 087759a |
| TERMFACTOR | [SATURATING_OSCILLATOR_TERMINAL_FACTOR_STRUCTURE.md](SATURATING_OSCILLATOR_TERMINAL_FACTOR_STRUCTURE.md) | d3e57dd |
| TRIBUDGET | [SATURATING_OSCILLATOR_TRIANGULAR_TERMINAL_BUDGET.md](SATURATING_OSCILLATOR_TRIANGULAR_TERMINAL_BUDGET.md) | 839066e |
| JOINTRES | [联合余数类的离散度](joint_residue_dispersion.md) | 7ae50b9 |
| STAGED | [分段筛选](staged_sieve.md) · [常数复算](staged_sieve_bounds.py) | e320da2 |
| SECTORS | [合数分层](factor_sectors.md) · [常数及枚举](factor_sectors.py) | 6d52457 |
| PARITYBLOCK | [跨尺度奇偶反模型](parity_blocks.md) | 8ab366e |
| PARITYBOUND | [双端奇偶偏差阈值](parity_threshold.md) · [常数与逐项复算](parity_threshold.py) | 1ec4184 |
| PARITYOPT | [有理参数改进](parity_threshold_optimized.md) · [向外取整复算](parity_threshold_optimized.py) | 0b69d27 |
| UNITARY | [粗数端点的单位 Möbius 转移](unitary_mobius_transfer.md) | e314e7d |
| UNITARYNO | [单位 Möbius 逐点构造的支持障碍](unitary_support_obstruction.md) | 71f4f6c |
| UNITARYAUDIT | [单位 Möbius 带符号目标的有限审计](unitary_signed_sum_audit.md) · [复算](unitary_signed_sum_audit.cpp) | 92333e8 |
| CHENSLOPE | [Chen 线性权重的斜率障碍](chen_linear_slope_barrier.md) | 5715c4d |
| CHENSECTOR2 | [第二交换区域的斜率障碍](chen_two_sector_barrier.md) · [有理复算](chen_two_sector_barrier.py) | 4f82baf |
| CHENTRUNC | [Chen 权非线性截断及独立目标审计](chen_truncated_weight.md) · [有限复算](unitary_signed_sum_audit.cpp) | 本次提交 |
| CHENTRUNCAUDIT | [Chen 截断权独立量的分解审计](chen_truncated_decomposition_audit.md) · [逐项复算](unitary_signed_sum_audit.cpp) | 本次提交 |
| CHENTRUNCPARAM | [Chen 截断权半权系数的正主项障碍](chen_truncated_parameter_barrier.md) · [有理区间](chen_truncated_parameter_barrier.py) | 本次提交 |
| CHENTRUNCAUDIT2 | [Chen 截断权参数族的端点优化审计](chen_truncated_parameter_audit.md) · [有限复算](unitary_signed_sum_audit.cpp) | 本次提交 |
| CHENSECTORWEIGHT | [Chen 分扇区截断权的局部主项障碍](chen_sector_weight_barrier.md) | 本次提交 |
| CHENSECTORBUDGET | [Chen 分扇区权的定量降权预算](chen_sector_weight_budget.md) | 本次提交 |
| CHENSECTORAUDIT | [Chen 分扇区坏贡献集中性的乐观审计](chen_sector_concentration_audit.md) · [有限复算](unitary_signed_sum_audit.cpp) | 本次提交 |
| CHEN4LAYERS | [交换合数端点的四层精确恒等式](chen_endpoint_layer_identity.md) · [逐项复算](unitary_signed_sum_audit.cpp) | 本次提交 |
| CHENV5GEOM | [五因子交换端点的几何非稀薄性](chen_v5_geometry_barrier.md) | 本次提交 |
| CHENV5LEVEL | [五因子交换端点的分布水平障碍](chen_v5_level_barrier.md) | 本次提交 |
| CHENV5LIT | [超平方根分布结果对五因子层的适用性审计](chen_v5_superlevel_literature_audit.md) | 本次提交 |
| CHENV5TYPEII | [五因子层的 Type II 系数覆盖与剩余假设](chen_v5_typeii_partial_coverage.md) | 本次提交 |
| CHENV5FACT | [五因子层模权的可因子化支持障碍与一致水平缺口](chen_v5_factorability_obstruction.md) | 本次提交 |
| CHENV5GAP | [增长余类水平缺口的精确五因子几何](chen_v5_uniform_gap_geometry.md) · [精确体积与积分复算](chen_v5_uniform_gap_geometry.py) | 本次提交 |
| CHENV5GAPBOUND | [最后水平缺口内五因子交换端点的独立上界](chen_v5_gap_endpoint_bound.md) | 本次提交 |
| CHENV5CORE | [五因子主体的显式三卷积分解：可用核心与反例](chen_v5_explicit_factorization_core.md) | 本次提交 |
| CHENV5COVER | [直接三卷积分组的全域窗口与覆盖审计](chen_v5_factorization_coverage_audit.md) · [QMC 复算](chen_v5_factorization_coverage.py) | 本次提交 |
| CHENV5REDUCE | [直接三卷积分组的精确投影与三候选归约](chen_v5_factorization_exact_projection.md) · [等价性复算](chen_v5_factorization_coverage.py) | 本次提交 |
| CHENV5POLY2 | [直接三卷积分组的双多面体精确归约](chen_v5_two_polytope_reduction.md) · [双算法复算](chen_v5_factorization_coverage.py) | 本次提交 |
| CHENV5FIBER | [双多面体的精确 rho 纤维消元](chen_v5_rho_fiber_reduction.md) · [解析纤维复算](chen_v5_fiber_integral.py) | 本次提交 |
| CHENV5GLOBAL | [全部五因子交换端点的独立逐偶数上界](chen_v5_global_endpoint_bound.md) · [有向舍入常数](chen_v5_global_bound.py) | 本次提交 |
| CHENODDGLOBAL | [奇数因子层的精确线性筛常数上界](chen_odd_layers_sharp_sieve_bound.md) · [有向舍入复算](chen_odd_layers_global_bound.py) | 本次提交 |
| CHENV3SWITCH1 | [三因子层的完整上界与朴素 switching 障碍](chen_v3_naive_switching_barrier.md) · [有理复算](chen_v3_naive_switching_audit.py) | 本次提交 |
| CHENV3SWITCHLIT | [三因子层对 weighted switching 文献的适用性审计](chen_v3_switching_literature_audit.md) | 本次提交 |
| CHENEVENSUB | [偶数因子层的总量减法障碍](chen_even_layers_subtraction_barrier.md) · [有向积分复算](chen_even_layers_subtraction_audit.py) | 本次提交 |
| CHENCOMBINED | [消去偶数层后的联合端点充分目标](chen_combined_endpoint_target.md) · [有理预算复算](chen_combined_endpoint_target.py) | 本次提交 |
| CHENCOMBINEDAUDIT | [联合端点充分目标的有限审计](chen_combined_target_finite_audit.md) · [复算程序](unitary_signed_sum_audit.cpp) | 本次提交 |
| CHENSEMIHL | [半素数端点的条件性主常数障碍](chen_semiprime_hl_barrier.md) · [有理常数认证](chen_semiprime_hl_barrier.py) | 本次提交 |
| CHENFAMILYHL | [整个截断权族的条件性半素数障碍](chen_weight_family_hl_barrier.md) · [一致缺口认证](chen_weight_family_hl_barrier.py) | 本次提交 |
| CHENSHIFTLIT | [新移位素数乘法函数结果的适用性审计](chen_shifted_prime_literature_audit.md) | 本次提交 |
| CHENQUADSUPPORT | [二次 Chen 占用项在半素数端点上的支撑障碍](chen_quadratic_weight_support_obstruction.md) · [有理指数复算](chen_quadratic_weight_support.py) | 本次提交 |
| CHENCROSSLEVEL | [命中半素数层的跨带二次权与 level-one 障碍](chen_semiprime_cross_band_level_barrier.md) · [有理指数复算](chen_semiprime_cross_band_level.py) | 本次提交 |
| CHENQUADFORMAL | [二次 Chen 权形式化证明的依赖边界审计](chen_quadratic_weight_formalization_audit.md) | 本次提交 |
| CHENFULLQUAD | [完整二次 Chen 标记展开在中央半素数层的零支撑](chen_full_quadratic_mark_support.md) · [有理指数复算](chen_full_quadratic_mark_support.py) | 本次提交 |
| CHENP2COLLAPSE | [二次 Chen 权在中央半素数层的精确线性退化](chen_semiprime_weight_collapse.md) · [秩二占用型精确枚举](chen_semiprime_weight_collapse.py) | 本次提交 |
| CHENZEROCOLLIDE | [短带占用统计的素数—半素数零型碰撞](chen_zero_occupancy_collision.md) · [精确常数与有限见证](chen_zero_occupancy_collision.py) | 本次提交 |
| CHENCUTOFFSHARP | [素数—半素数占用碰撞的尖锐平方根边界](chen_subsqrt_cutoff_sharp.md) · [有理指数阈值复算](chen_subsqrt_cutoff_sharp.py) | 本次提交 |
| ROUGHSHIFT | [合数端点与短位移](goldbach_rough_shifts.md) · [复算](goldbach_audit.py) | 69a796d |
| ENERGY | [SMOOTH_OSCILLATOR_DERIVATIVE_ENERGY.md](SMOOTH_OSCILLATOR_DERIVATIVE_ENERGY.md) | 893341b |
| CURV | [SMOOTH_OSCILLATOR_POINTWISE_DERIVATIVES.md](SMOOTH_OSCILLATOR_POINTWISE_DERIVATIVES.md) | c9a69e1 |
| POLES | [CURVATURE_POLE_SUM_AND_TAIL_BOUND.md](CURVATURE_POLE_SUM_AND_TAIL_BOUND.md) | 1a32bae |
| MINCRT | [CURVATURE_CRT_MINIMUM_AUDIT.md](CURVATURE_CRT_MINIMUM_AUDIT.md) | 41edbc6 |
| ADAPT | [CURVATURE_ADAPTIVE_SHIFT_AND_BUDGET_AUDIT.md](CURVATURE_ADAPTIVE_SHIFT_AND_BUDGET_AUDIT.md) | 6b1544f |

证据以具体文档、证明、可复现实验和对应 commit 为准。早期讨论中尚无可追溯证据的实验数字不作为已验证成果登记。

## 4. 节点档案

每条记录均包含 ID、父节点（由 ID 唯一确定）、状态、动机/目标、对父目标的贡献、证据/障碍、成功与退出条件。以下为现有节点的精简档案，活跃节点另有详细档案。

| ID / 状态 | 动机、精确目标与对父节点的贡献 | 证据、当前障碍与成功/退出条件 |
|---|---|---|
| R / OPEN | 证明每个偶数 N>=4 均为两素数之和；整个项目唯一根目标。 | 目前未解决。成功须给出覆盖全部输入的严格证明；有限验证不足。根节点不可被局部目标替换。 |
| R.1 / OPEN | 寻找规范素数对及跨层递归关系，尝试为根目标提供归纳或构造证明。 | MID。现有递归是以素数对存在为前提的下降，不能循环论证。只有建立独立的存在性构造才能解决父目标；否则回 R 寻找其他路线。 |
| R.1.1 / EXACT | 对非终止偶数在合法严格素数对存在时定义最大 p*<N/2，并令下一递归状态为 p*+1；中点为素数时直接终止。 | MID；定义与条件性下降完成。无条件存在仍属 R.1/R；不能把规范化当作证明。 |
| R.1.2 / EXACT | 引入 M=N/2、p=M-d、q=M+d；合法距离非空与 Goldbach 等价。非终止时 d*=min D_M、p*=M-d*。 | MID；坐标等价完成，提供给 R.2。没有降低存在性难度的定理。 |
| R.1.3 / PARKED | 研究相邻递归层级的关系，寻找由已知小状态推出大状态的非循环构造。 | 尚无一般关系可用。恢复条件：提出可证的跨层关系并明确其不假设目标素数对存在。否则保留搁置。 |
| R.1.4 / PARKED | 研究不同模数下的递归分布、纹理与允许位置，尝试提取跨层约束。 | 早期讨论，历史文档与实验范围需重新审计。恢复条件：提出与 R.1.3 或根目标相关的明确数学命题；仅拟合图案不足。 |
| R.2 / OPEN | 证明全截止振子乘积在合法有限区间存在非零值，从而得到素数对。 | MID。须处理小素数例外及有限区间；完整周期正密度不是证明。成功须覆盖所有偶数或证明充分大范围并处理剩余有限输入。 |
| R.2.1 / EXACT | 以 G_r(d) 排除 d≡±M mod r；正确处理候选数本身等于 r 的例外。 | MID。全区间使用修正掩码可与素性精确等价；纯周期掩码在两候选均大于 sqrt(N) 时安全。后续证明不得混用二者。 |
| R.2.2 / EXACT | 用 CRT 证明全周期合法余数数目为各局部合法余数数目的乘积，建立正的零频密度。 | MID。完整周期成立；有限区间误差未知，交给 R.2.5。 |
| R.2.3 / EXACT | 以排除集合的并集、交换正交投影的共同像表示非空性。 | MID。等价表示完成；投影交换性并不保证共同像非零。若发现独立的非覆盖不变量，可回此方向。 |
| R.2.4 / PARKED | 立方根筛选后比较素数与半素数，寻找强于 Goldbach 的充分条件。 | 用户决定跳过直接的奇偶性敏感路线；重启须有真正的新工具或可独立估计的奇偶信息。 |
| R.2.4.1 / EXACT | 在 p,q>N^(1/3) 且无小素因子时，幸存类型为 PP/PS/SP/SS；C_PP>C_SS 足以证明存在 PP。 | 代数恒等式 C-|A|-|B|=C_PP-C_SS。条件本身成立与否尚未证明，不登记早期未经复核的实验数字。 |
| R.2.4.2 / PARKED | 把 C_PP-C_SS 写成 -1/2 倍幸存集上两端 Liouville 函数之和，试图证明负偏差。 | 恒等式成立，但所需负偏差正是奇偶敏感量。待出现非循环的奇偶信息时恢复。 |
| R.2.5 / OPEN | 控制实际有限候选区间的傅里叶非零频率贡献，证明加权和为正。 | MID/PAR。正零频可被有限区间的误差抵消。成功须得出真实的非空结论；若频谱界不可用，返回 R.2 研究其他等价结构。 |
| R.2.5.1 / EXACT | 利用中点对称性，将局部振子系数化为实数并用 CRT 因子化全频谱。 | MID；包括 r=2、奇数 M 的重合余数情况。实系数不保证正系数或非空。 |
| R.2.5.2 / EXACT | 使用正三角形权重，得到非负 Fejér 核；同一区间内加权正性与非空等价。 | PAR。权重不改变存在性；缩小区间则只得充分条件。非负核不能自动压制所有负系数。 |
| R.2.5.3 / REFUTED | 假设新增负频谱分量必有新增正分量补偿，企图建立逐层不变量。 | PAR：M=15，r=2 后加入 r=3，新增频率系数均为负。该具体自动补偿假设已否定；回 R.2.5 寻找总量或结构约束。 |
| R.2.5.4 / OPEN, PARKED | 从初始非空出发，证明任意合法筛选阶段不会消灭全部幸存位置，或提供整段统一非空保证。 | PAR/COL/TAIL。所需的普遍不变量尚未证明；短区间确有全灭反例 N=40,L=1。失败则回 R.2.5。 |
| R.2.5.4.1 / PROVED | 用 Parseval 和 Cauchy–Schwarz 证明 eta<r/nu-1 蕴含下一层非空；给出定量保留下界。 | PAR。需要当前权重和 W>0、非负权重。充分条件本身已证明，但不是普遍成立的必要条件。 |
| R.2.5.4.2 / EXPERIMENT | 将能量化为余数桶集中度 rho=nu*sum x_b^2；检查严格 rho<1 的适用性。 | COL：N=8..20000 的 8770 个非终止偶数、214314 次精确比较，仅 N=28,r=5 达等号仍存活。普遍严格不等式已被该例否定，保留实验节点。 |
| R.2.5.4.3 / PROVED | 对素数模 r、偶对称有理非负权重，刻画完全消灭的单频指纹 U_1/U_0=cos(2πM/r)。 | TAIL §2；分圆多项式证明充要性。并未证明这种指纹不可能形成。下一层方向是独立排除该分布。 |
| R.2.5.4.4 / OPEN, PARKED | 独立限制新增删除数 Delta_r，避免完全消灭的频谱；也允许一次认证整组后续振子。 | TAIL。成功须覆盖相关阶段及输入范围；现有尾部证书仍缺前缀和尾部统一界。若受阻则回 R.2.5.4，开兄弟路线。 |
| R.2.5.4.4.1 / PROVED | 证明某些晚期振子所有可能删除位置已被小振子删除。 | TAIL §3：r>3、N<min(r*s_next,r^3)、N≡1 mod3 时冗余；N=10^6,r=997。仅为特殊情形，不推广为所有振子冗余。 |
| R.2.5.4.4.2 / PROVED | 在 r^3>N 时，每个新删除对至少一端为 r*s（s 为素数且 s>=r）；用辅助筛选建立 Delta_r<=B_r(y)。 | TAIL §3；无独立性假设，重复计数允许。上界已证明；上界小于幸存数尚待证明。 |
| R.2.5.4.4.3 / EXPERIMENT | 累计尾部预算 B_tail，验证 C_r0>B_tail 的有限证书。 | TAIL §4–5；四个样本得到下界 78、54、1326、3322。y 为探索性选择，弱辅助筛失败案例保留。数学累计界已证明，但本节点的普遍成功未证明。 |
| R.2.5.4.4.4 / OPEN, PARKED | 建立独立、普遍适用的前缀幸存下界 f(N) 和尾部删除上界 g(N)，证明 f(N)>g(N)。 | TAIL/PREFIX/BUDGET；直接解析比较暂缓，详见 §5。 |
| R.2.5.4.4.4.1 / OPEN, PARKED | 为第一颗超过立方根的素数 r0 之前的幸存数 C_r0 建立统一解析下界。 | PREFIX：完整周期法及经典二维筛的直接应用无法给出目标尺度的正下界；已证明较早阈值的部分结果。暂缓直接方法，返回 .4.4；若有更强有限区间误差控制或额外算术结构，则重启。 |
| R.2.5.4.4.4.1.1 / PROVED | CRT 完整周期计数 C(N,z)≥floor(X/Q)A，提供独立的早期幸存证书。 | PREFIX §1；已证，适用 Q≤X 的正下界；立方根时 Q≫X，不能作为父目标所需下界。 |
| R.2.5.4.4.4.1.2 / PROVED | 以标准二维下界筛证明 C(N,N^(1/5))≫N/log²N；更一般固定 alpha<1/4.2665 时成立。 | PREFIX §2–3；引用 Ford 讲义及 DHR 阈值。立方根对应 s→3，低于该方法的正下界阈值。非所有筛法不可能的定理。更早阈值不兼容现有半素数尾部引理。 |
| R.2.5.4.4.4.1.3 / EXPERIMENT | 比较真实立方根幸存数与 CRT 背景 XV，寻找误差规律及反例。 | PREFIX §4，8770 个非终止偶数比值 2/3 至 1.2；四个十幂样本约 1.004 至 1.011。N=28 否定普遍 C≥XV；未证明统一正比例。 |
| R.2.5.4.4.4.2 / OPEN, PARKED | 对既定 r0 与辅助筛 y(N) 建立足以支持严格正差的统一解析上界。 | BUDGET 已证数量级但无足够小的常数，且 y<=立方根的最佳预算回到 PP/SS 判据；暂缓。 |
| R.2.5.4.4.4.2.1 / PROVED | 固定 y 时 B(N,y)=(delta_y(N)log2+o_y(1))N/log N，最终超过前缀计数。 | BUDGET §2；固定模 PNT 与上界筛。否定固定辅助阈值的普遍证书，不是否定 Goldbach。 |
| R.2.5.4.4.4.2.2 / PROVED | y=N^(1/20) 时 B(N,y)≪S(N)N/log²N。 | BUDGET §3；经典筛法基本引理及 CRT 余项。仅数量级，不能比较常数。 |
| R.2.5.4.4.4.2.3 / EXACT | y=N^(1/3) 时 C-B=P-S+e，e 为半素数对角修正；任何 y 不超过立方根的预算不小于该值。 | BUDGET §4；返回 R.2.4 的奇偶性敏感判据，y 更大时另论。不能以等价转换当作证明。 |
| R.2.5.4.4.4.3 / OPEN, PARKED | 比较 .1 和 .2 的界，证明差值对所有充分大偶数严格为正，明确阈值及剩余输入处理。 | 依赖 .1 AND .2 且两者假设一致；没有独立比较定理。若差值非正，分析哪个界不足，不宣称父节点成功。 |

| R.2.5.4.4.5 / OPEN, PARKED | 通过幸存距离的平方差而非排除总数约束新增振子。 | GEOM：单层判据及无限周期不变量已证；有限迁移未证。若不能构造有限见证，返回 .4.4。 |
| R.2.5.4.4.5.1 / PROVED | H=gcd(d²-d0²)，r不整除H保证下一层非空；加入M²-d0²的gcd得到充要条件。 | GEOM §2；当前集合须非空，纯周期掩码；充要条件仍是旧消灭指纹的等价形式。 |
| R.2.5.4.4.5.2 / PROVED | 含2、3的无限周期合法集合平方差gcd严格为h2(M)h3(M)∈{12,24,36,72}，不含更大素因子。 | GEOM §3；CRT证明；不能直接迁移有限区间。 |
| R.2.5.4.4.5.3 / EXPERIMENT | 有限区间检验平方差gcd、最近两/三个见证及无限预测。 | GEOM §4；196775层中196774层通过全gcd判据，196770层等于无限预测；N=28单点例外，另四个非零偏差。 |
| R.2.5.4.4.5.4 / OPEN, PARKED | 为物理区间内每层构造足够的平方差见证，或排除实际禁止平方。 | GEOM/TRANSFER：仅标准二维筛可达范围已证，完整截止仍无独立证明，暂缓直接迁移，返回 .5。 |
| R.2.5.4.4.5.4.1 / PROVED | 若素数ell整除平方差gcd，则幸存数至多2ceil(X/ell)。 | TRANSFER §2；可用幸存数下界限制额外素因子，不能自行提供幸存下界。 |
| R.2.5.4.4.5.4.2 / PROVED | 固定0<alpha<1/4.2665，充分大偶数N，在3<=z<=N^alpha时有限gcd恰等于h(M)。 | TRANSFER §3；余数容量与算术级数上的二维下界筛。不是新的筛法指数；不覆盖立方根或平方根。 |
| R.2.5.4.4.5.4.3 / EXPERIMENT | 利用终态见证gcd的单调性验证此前所有含2、3的前缀。 | TRANSFER §4；442个抽样输入（百万至百亿）全部通过，固定中心距离窗口10000，最大见证端点5022；依赖最终素数对，不是独立存在性证明。 |

| R.2.5.4.4.5.5 / OPEN, PARKED | 由被新增振子删除的当前幸存点构造附近替代点，不依赖全局幸存数下界。 | REPAIR；固定半径被否定，r²-2 半径的统一修复蕴含孪生素数猜想；全局构造未否定。暂缓直接修复。 |
| R.2.5.4.4.5.5.1 / REFUTED | 假设存在与r无关的固定修复半径。 | REPAIR §2：对任意素数r≥5，CRT构造M≡1 mod Q、M≡0 mod r，物理区间内[-r,r]在新增振子前仅0幸存，新增后全灭。否定固定半径，不否定全区间非空。 |
| R.2.5.4.4.5.5.2 / PROVED | 对上述构造，证明半径r²-2的统一修复定理将蕴含任意大的孪生素数。 | REPAIR §3：局部剩余位置对应d±1同时为素数，且r不整除d。只证明逻辑蕴含，不宣称所有构造方法等价于孪生素数猜想。 |
| R.2.5.4.4.5.5.3 / EXPERIMENT | 检验CRT对抗构造、最早局部幸存点及孪生素数联系。 | REPAIR §4，11个r（5至97）精确模运算及BigInt构造，非最终Goldbach验证。 |

| R.2.5.4.5 / OPEN, PARKED | 利用不同偶数的共享结构建立解的跨N传递。本轮只审计共同素数端点。 | CROSS：相邻偶数共同端点传递存在模3反例；一般跨N方法未否定。暂缓共同端点路线，返回父节点。 |
| R.2.5.4.5.1 / PROVED | 多个偶数的共同端点在模p下不得属于{0,N1,…,Nk}，CRT给出精确合法类数量。 | CROSS §2：N≡2 mod3时相邻N,N+2无共同端点（所有端点>3）；三连续偶数始终有模3障碍。 |
| R.2.5.4.5.2 / PROVED | 固定间隔2h的共同端点传递在无界输入上成立，将蕴含无限多间隔2h的素数对。 | CROSS §3；h=1蕴含孪生素数猜想。仅限保留一个端点的传递。 |
| R.2.5.4.5.3 / EXPERIMENT | 审计N=100至20000相邻偶数共同端点。 | CROSS §4；9951组中3317组模3障碍无共同端点，其余6634组有；后者仅有限证据。 |

| R.2.5.4.6 / OPEN, PARKED | 尝试从单个真实反例推出大量真实反例，以与已知例外集上界矛盾。 | PROP：固定截止周期性不能传播实际反例；稀疏删减反模型否定仅凭边缘分布与密度一覆盖推普遍非空。未否定更深算术传播。 |
| R.2.5.4.6.1 / PROVED | 固定截止时M,d的CRT周期性与物理区间随M增长的关系。 | PROP §2；平移足够远后原截止存在完整周期，因而非空；新截止未受此结论控制。 |
| R.2.5.4.6.2 / PROVED | 构造实际素数的子集A，删减O(x/log²x)个素数，保留PNT及固定模数AP渐近，却遗漏无限多个指定偶数。 | PROP §3；以N_j=2^(2^j)为目标，删除每对的较大端点；平均表示数损失O(x/log³x)。反模型不等于真实素数。 |
| R.2.5.4.6.3 / PROVED | 结合经典almost-all表示数下界，证明A仍覆盖密度一偶数。 | PROP §4；未证明A的例外集有幂次节省，也未保留全部真实素数算术定理。 |

| R.2.5.5 / OPEN, PARKED | 审计整周期全局频谱统计量是否能单独决定有限窗口非空性。 | ORBIT：无序频谱统计路线NO-GO；保留频率标签、窗口与实际M的联合研究仍开放。 |
| R.2.5.5.1 / PROVED | gcd(M,Q)=gcd(M',Q)时存在单位a使M'=aM mod Q，c_M'(k)=c_M(ak mod Q)。 | ORBIT §1；零频、全体有符号系数多重集及任意阶绝对矩不区分同gcd轨道。 |
| R.2.5.5.2 / REFUTED | 假设相同有符号频谱多重集与窗口长度足以决定一般中心窗口非空。 | ORBIT §2：Q=30,M=14与22,[0,3]分别有、无幸存点。该反例不否定实际全物理区间非空。 |

| R.2.5.6 / OPEN, PARKED | 按精确频率分母分组，寻求全局有限窗口正性。 | DENOM：低分母块已控制，高分母尾项无独立下界；返回 R.2。 |
| R.2.5.6.1 / PROVED | 归一化低分母和为 X+O(D(1+log D)^7)，D=N^(1-epsilon) 时误差 o(X)。 | DENOM §1–2；CRT 余项及中心化乘积；未控制高分母。 |
| R.2.5.6.2 / REFUTED | 假设 D=floor(sqrt(N)) 的高分母尾项总有固定符号。 | DENOM §3：N=68、58 的精确有理反例；987例浮点探索。未否定固定正裕量的渐近下界。 |

| R.2.6 / OPEN, PARKED | 审计仅凭有限阶联合余数分布能否保证全体振子共同幸存。 | JOINT：构造精确匹配低阶联合余数边缘但全局无幸存的概率反模型；不等于真实整数区间。 |
| R.2.6.1 / REFUTED | 在可分成 k+1 个各自幸存概率不超过1/2的块时，假设全部至k阶CRT联合边缘足以推出正幸存概率。 | JOINT §2：交替扰动精确保留所有真子块边缘，消去全幸存事件。 |
| R.2.6.2 / PROVED | 对任意固定 c<1/log6，充分大 z 下可精确匹配至 floor(c log log z) 阶联合边缘而无幸存。 | JOINT §3：贪心分块及素数倒数和，关于M一致；非真实区间的反模型。 |

| R.3 / OPEN, PARKED | 利用真实素数相位敏感关联建立单点下界。 | 历史摘要 gb/hub docs/research/current_conclusions.md；不复用撤回的刚性假设。 |
| R.3.1 / REFUTED | 通用有限集合的全部带标签差关联及有限模边缘能否决定和关联正性。 | [TWO_POINT_PHASE_OBSTRUCTION.md](TWO_POINT_PHASE_OBSTRUCTION.md) (027c35d)：同谱异和集反例；不否定真实素数特有约束。 |

| R.3.2 / OPEN, PARKED | 双谱独立证书。 | [BISPECTRUM_FEASIBILITY.md](BISPECTRUM_FEASIBILITY.md) (364ae4a)：重构不提供独立下界，全局平均误差不足。 |
| R.3.2.1 / PROVED | 素数阶循环群非恒定有理非负函数双谱唯一确定至平移。 | 分圆多项式及群特征标；锚定可恢复原序列。 |
| R.3.2.2 / PROVED | 稀疏删减反模型保留至 r=o(log X) 阶关联的相对全局L1误差 o(1)。 | 依赖 PROP；不保留逐点相对误差或全部素数算术性质。 |
| R.3.2.3 / EXPERIMENT | 五素数集合删去7的精确检查。 | 三点总损失61，目标12表示数2变0。 |

| R.3.3 / OPEN, PARKED | 审计乘法恒等式的直接截断是否给出独立单点正性。 | [MOBIUS_TRUNCATION_AUDIT.md](MOBIUS_TRUNCATION_AUDIT.md) (ab1f986)：负部质量 Omega(x)，反射加权负项总质量 Omega(x²)，不排除有符号抵消。 |
| R.3.3.1 / REFUTED | 截断尾项逐项非负。 | x=100,m=65 的精确反例。 |
| R.3.3.2 / PROVED | 平方根截断负部质量 Omega(x)。 | PNT 与唯一分解；不是有符号尾项下界。 |

| R.3.4 / OPEN, PARKED | 独立控制有符号尾项，寻求单点下界。 | [SIGNED_TAIL_AVERAGING.md](SIGNED_TAIL_AVERAGING.md) (e2b60c3)：平均抵消已证，单点加权Möbius估计仍缺。 |
| R.3.4.1 / PROVED | 固定U=floor(sqrt(x))，偶数N<=x的有符号反射尾项总和为o(x²)。 | 定量PNT、奇偶分解及换序；不推出单点或绝对平均界。 |

| R.4 / OPEN, PARKED | 寻找真实素数敏感的加法组合单点覆盖证书。 | 不以平均覆盖代替单点；R.4.1 已否定通用扩张证书。 |
| R.4.1 / REFUTED | 素数级稀疏度、完整差集与近最大和集能否保证指定和。 | [ADDITIVE_EXPANSION_OBSTRUCTION.md](ADDITIVE_EXPANSION_OBSTRUCTION.md) (470871d)：概率构造严格证明和集恰缺一个点、差集完整；不适用于直接否定真实素数。 |

| R.4.2 / REFUTED | 缺失单点是否迫使非零傅里叶系数达到密度的固定幂，从而应用逆定理。 | [INVERSE_UNIFORMITY_OBSTRUCTION.md](INVERSE_UNIFORMITY_OBSTRUCTION.md) (19bf784)：R.4.1 同一概率空间经 Hoeffding 与联合界得到所有非零系数及 U² 小于密度任意固定幂；不保留真实素数主弧。 |

| R.2.5.7 / OPEN | 重新设计振子而非仅修改窗口，研究光滑性与低阶频谱。 | SMOOTH；整数支撑保持，尚无全截止正性证明。 |
| R.2.5.7.1 / PROVED | 正弦平方乘积构造实解析、偶对称、周期振子，精确保留整数合法/非法位置。 | SMOOTH §2；纯掩码例外处理不变。 |
| R.2.5.7.2 / EXACT | 展开为五个可能非零连续傅里叶模式，确定系数符号。 | SMOOTH §3；r=2,3 的离散频谱需合并混叠，仍可能有负频率贡献。 |
| R.2.5.7.3 / OPEN | 研究全截止乘积在实际有限整数区间的正性。 | ENERGY：导数能量充分条件及完整周期一致界已证；物理区间迁移尚未解决。 |
| R.2.5.7.3.1 / PROVED | 写 F=H²；若整数端点区间的归一化导数能量比<1则有整数幸存点。 | ENERGY §1；逐单位区间 Dirichlet-Poincaré 不等式，严格充分条件。 |
| R.2.5.7.3.2 / PROVED | 完整周期归一化能量比=4sum 1/[r²(1+2a_r²)]<0.996355。 | ENERGY §2；连续频率唯一性、Parseval、平方倒数轮筛上界。完整周期非空已由CRT可知，不能直接迁移。 |
| R.2.5.7.3.3 / EXPERIMENT | 全部N=8..2000及选定更大N验算整体和局部能量。 | ENERGY §3；997例整体693通过，304未通过；单位区间最小值997全通过，最差约0.584。浮点积分非严格认证。 |
| R.2.5.7.3.4 / OPEN | 独立证明物理区间中至少一个单位区间的能量差为负，或建立相容局部权重界。 | ENERGY §4；禁止先找到素数对再选择见证作为存在证明；若仅重述旧有限误差障碍则回 .7.3 或 .7。 |

| R.2.5.7.3.5 / OPEN, PARKED | 用户建议逐点一阶二阶导数和凹凸性。 | CURV；精确分类与新位移判据成立，尚无普遍非空证明。 |
| R.2.5.7.3.5.1 / PROVED | 在合法整数点，F'=0 iff 每个奇素数振子r整除d。 | CURV §2；分圆域独立共轭与CRT；条件性分类不是存在性证明。 |
| R.2.5.7.3.5.2 / PROVED | 非零区间严格对数凹，整数点正值集合A恰等于非零一阶导数集合B与负二阶导数集合C的并集。 | CURV §3；等价式不降低存在性难度；sin²(πx)说明凹性本身不足。 |
| R.2.5.7.3.5.3 / PROVED | 固定0<δ<1，Tδ(d)=−δ²(log F)''(d+δ)/2<1蕴含F(d)>0。 | CURV §4；正项加法证书，非法点至少有一项≥1。 |
| R.2.5.7.3.5.4 / EXPERIMENT | 验算997个偶数471151位置及选定更大输入。 | CURV §5；δ=1/4全部997例有见证，最坏最小值.894768；δ=1/8亦全通过。浮点未严格认证。 |
| R.2.5.7.3.5.5 / OPEN, PARKED | 独立证明真实整数候选区间内存在Tδ(d)<1。 | POLES：已证非局部尾项一致控制；中心计数未消除，平均值路线不够。 |
| R.2.5.7.3.5.5.1 / PROVED | 精确分解Tδ=m+R，R为其他整数位置排除重数的平方反比核加权和。 | POLES §1；中心计数与原始整除问题相同。 |
| R.2.5.7.3.5.5.2 / PROVED | 对N^(1/3)<r<=sqrt(N)，非局部R≤4Sδ+Oδ(N^-1/2)，给出显式有限误差界。 | POLES §2；δ=1/8的渐近上界.212117；所有物理位置成立，不包含中心直接排除。 |
| R.2.5.7.3.5.5.3 / PROVED | 固定位移时实际奇偶预筛平均及完整周期全筛幸存平均均发散。 | POLES §3；固定有限前缀同样不足；不证明真实区间最小值发散或无解。 |
| R.2.5.7.3.5.5.4 / EXPERIMENT | 选定十幂N至百万，扫描完整候选区间。 | POLES §4；百万例T最小值.756134，704个证书；δ=1/8大振子非局部最大值.156353。浮点未认证。 |
| R.2.5.7.3.5.5.5 / OPEN, PARKED | 寻找同时满足中心重数为零及剩余曲率小的独立选择机制。 | MINCRT：完整周期最小值有统一界，最大前缀最优策略失败，有限区间仍开放。 |
| R.2.5.7.3.5.5.5.1 / PROVED | 完整周期整数最小曲率恰等于各振子的整数余数最小值之和。 | MINCRT §1，CRT；不可直接迁移物理区间。 |
| R.2.5.7.3.5.5.5.2 / PROVED | 固定δ=1/4，完整周期最小值统一小于0.917。 | MINCRT §2，最长弧中点和平方倒数级数；不是实际区间的界。 |
| R.2.5.7.3.5.5.5.3 / REFUTED | 最大初始素数前缀分别取最小值并只搜索其CRT同余类。 | MINCRT §3，N=100唯一候选d=27被7排除，d=3为实际见证；仅否定该选择策略。 |
| R.2.5.7.3.5.5.5.4 / EXPERIMENT | N=8至20000全部9997例检验前缀最优选择。 | MINCRT §4；5826通过，4171失败；浮点未认证。 |
| R.2.5.7.3.5.5.5.5 / OPEN, PARKED | 研究实际区间内相对完整周期最小值的整体曲率超额预算。 | ADAPT：0.083普遍预算有反例；自适应位移可精确恢复原始排除重数，未证中心重数为零，暂缓直接预算。 |
| R.2.5.7.3.5.5.5.5.1 / REFUTED | 对全部N证明min E<0.083。 | ADAPT §1，N=30的精确反例；仅否定该统一保守预算，不否定充分大N或输入相关预算。 |
| R.2.5.7.3.5.5.5.5.2 / PROVED | 取δ_N=1/(8√log₂(2N))，全部振子非局部残差R<1/4，floor(T)=m，min T<1当且仅当min m=0。 | ADAPT §2；独立于实际素数对存在，适用全部N≥8及物理整数区间；只是原始计数的精确光滑化。 |
| R.2.5.7.3.5.5.5.5.3 / EXPERIMENT | 997个偶数及选定至百万输入验算超额及自适应位移。 | ADAPT §3；0.083预算800通过、197失败；471151个位置重数恢复无失配；浮点未认证。 |

| R.2.5.8 / OPEN | 依据用户提出的光滑非负指数惩罚重设计振子。 | EXPOSC；在独立Git分支gb/smooth-exponential-oscillators推进，原分支不变。 |
| R.2.5.8.1 / PROVED | 归一化Fejér核精确恢复整数整除指示值，实解析、非负、周期。 | EXPOSC §2。 |
| R.2.5.8.2 / PROVED | 指数连乘化为光滑非负惩罚连加，合法整数点统一F=1，整数E=排除重数。 | EXPOSC §3；E=0与受限区间合法性等价，不是独立存在性证明。 |
| R.2.5.8.3 / EXACT | N=100逐层幸存数20、7、6、5，记录绘图复现代码。 | EXPOSC §4；有限示例，非普遍结论。 |
| R.2.5.8.4 / OPEN, PARKED | 研究加法频谱、逐层极值与真实区间整数零点的独立证书。 | ROUND；连续min E<1与整数min E=0等价，实际区间独立上界仍缺。 |
| R.2.5.8.4.1 / PROVED | E的连续频谱为各r的j/r，绝对频率<1，无乘积混频，整数导数全零。 | ROUND §2。 |
| R.2.5.8.4.2 / PROVED | 对含振子2的系统，E(x)<1蕴含最近整数合法；真实区间连续min E<1 iff 整数min E=0。 | ROUND §3；奇偶惩罚和Fejér核下界，独立于素数对存在。 |
| R.2.5.8.4.3 / PROVED | E(d+δ)=sinc²(δ) Tδ(d)，δ=1/4新阈值对应T<π²/8。 | ROUND §4；保留旧曲率路线障碍。 |
| R.2.5.8.4.4 / EXPERIMENT | 997例及至百万选定输入的四分之一位移验算，边界向内取样。 | ROUND §5；新证书23801/24029，旧16375/24029，997例均有新见证，浮点未认证。 |
| R.2.5.8.4.5 / OPEN, PARKED | 独立证明实际区间低能量子水平集具有正测度。 | SUBLEVEL；精确几何与面积双边界已证，独立正面积下界仍缺。 |
| R.2.5.8.4.5.1 / PROVED | E是全整数排除重数的sinc²凸组合；整数点二阶导数精确表达，奇偶合法且重数1亦为严格局部极小。 | SUBLEVEL §1。 |
| R.2.5.8.4.5.2 / PROVED | 每个合法整数恰对应一个低于1的连通谷底，向两侧到阈值前严格递增，无伪谷底。 | SUBLEVEL §2；分离振子2及正项比值单调性。 |
| R.2.5.8.4.5.3 / PROVED | 合法半单位区间面积介于1/(3√S)与π/(2√S)，S=E''(d)/2；全区间面积介于C/(3√(8log₂(2N)))与C。 | SUBLEVEL §3；C为合法整数个数，不能由条件面积界直接证C>0。 |
| R.2.5.8.4.5.4 / EXPERIMENT | 997例24029个合法整数与选定至百万输入，计算谷底宽度和面积。 | SUBLEVEL §4；数值检查无违反；依赖已知合法位置，浮点未认证。 |
| R.2.5.8.4.5.5 / OPEN | 尝试用加法频谱构造可积的低能量面积下界，独立证明其为正。 | POLYFILTER；固定次数已严格排除，增长阶/空间依赖仍开放。 |
| R.2.5.8.4.5.5.1 / PROVED | 最小多项式加权Rayleigh商<1足以证明整数幸存。 | POLYFILTER §1；矩矩阵广义特征值，非独立存在性证明。 |
| R.2.5.8.4.5.5.2 / PROVED | 固定k时真实区间Lambda_k(N)→∞；固定次数标量多项式面积下逼近最终均不能给出正积分。 | POLYFILTER §2；小素数有限区间固定阶矩、高素数一致尾界及高斯求积；不排除增长阶或空间依赖方法。 |
| R.2.5.8.4.5.5.3 / EXPERIMENT | 997例及至百万输入的中点求积与Lanczos审计。 | POLYFILTER §3；997例均在k<=3数值通过，百万例k=4；浮点未认证。 |
| R.2.5.8.4.5.5.4 / OPEN, PARKED | 增长阶标量滤波。 | INTFILTER；整数容斥与条件性次数界未独立证明存在性，空间路线迁至.8.4.6。 |
| R.2.5.8.4.5.5.4.1 / PROVED | 奇数阶二项式截断精确容斥下界。 | INTFILTER §1；经典Bonferroni，不消除筛法障碍。 |
| R.2.5.8.4.5.5.4.2 / EXPERIMENT | 997例及至百万的整数审计，前三个十幂样例独立CRT复核。 | INTFILTER §2；997例h<=5，百万h=7，精确整数。 |
| R.2.5.8.4.5.5.4.3 / PROVED | 若已有合法点，Chebyshev滤波有显式次数上界。 | INTFILTER §3；条件性，不可用于证明非空。 |
| R.2.5.8.4.6 / OPEN, PARKED | 研究空间Fourier权重的Rayleigh商及逐振子矩阵演化。 | SPATIAL；精确矩阵成立，低带宽与小素数单体基障碍已证。 |
| R.2.5.8.4.6.1 / PROVED | 精确广义谱矩阵，逐振子PSD累加及最小特征值单调。 | SPATIAL §1；无限维局部化仅是等价重述。 |
| R.2.5.8.4.6.2 / PROVED | 网格基D=O(N^(1-epsilon))时真实区间最小特征值趋于无穷。 | SPATIAL §2；周期原函数统一界与带宽估计。 |
| R.2.5.8.4.6.3 / PROVED | y=N^alpha,0<alpha<1/6时，含全部r<=y单体谐波的空间真实区间最小特征值趋于无穷。 | SPATIAL §3；完整周期箭头矩阵下界及有限区间误差迁移。不覆盖全截止或多体频率。 |
| R.2.5.8.4.6.4 / EXPERIMENT | N=100,1000,10000的网格/单体基比较及100的逐层谱变化。 | SPATIAL §4；只有100的65维网格通过，浮点未认证。 |
| R.2.5.8.4.6.5 / OPEN | 研究多素数联合频率的块结构与独立有限区间上界。 | JOINTFREQ；受控前缀低阶及缓慢增长阶障碍已证，全截止仍开放。 |
| R.2.5.8.4.6.5.1 / PROVED | 条件于小数位s，CRT字符按涉及素数数分层，能量矩阵分块三对角。 | JOINTFREQ §1；完整余数平均，非真实区间精确结构。 |
| R.2.5.8.4.6.5.2 / PROVED | beta(y,k)=(sqrt((mu_y−2log(k+1))_+)−sqrt(2k))_+²为完整余数空间能量下界。 | JOINTFREQ §2；坐标投影及反三角不等式。 |
| R.2.5.8.4.6.5.3 / PROVED | 固定k、y=N^alpha且alpha<1/(4k+2)时，真实区间最小能量趋于无穷；k<=(1−epsilon)loglog N、y=N^(1/(8k+4))亦然。 | JOINTFREQ §3；含小数位依赖系数和整数频率别名；不覆盖全截止。 |
| R.2.5.8.4.6.5.4 / EXPERIMENT | y=7的0至4体、y=11的1至2体比较。 | JOINTFREQ §4；接受的数值结果均>1，N=100高维Gram病态拒绝；复核旧网格及一阶基结果。 |
| R.2.5.8.4.6.5.5 / OPEN | 全截止稀疏相位敏感空间或其他独立空间证书。 | NEARFREQ；全截止首谐波已排除，高次谐波及多体仍开放。 |
| R.2.5.8.4.6.5.5.1 / PROVED | 二频广义特征值显式公式。 | NEARFREQ §1。 |
| R.2.5.8.4.6.5.5.2 / PROVED | 任意r>=5的正负首谐波子集在实际区间具有一致Gram谱界。 | NEARFREQ §2；三角权窗、模6平方反比求和。 |
| R.2.5.8.4.6.5.5.3 / PROVED | z/2<=r<=z的首谐波空间所有Rayleigh商均为mu_z+o(1)。 | NEARFREQ §3；统一Gram界、原函数估计、素数密度趋零。 |
| R.2.5.8.4.6.5.5.4 / PROVED | S={0,±1/r:r<=sqrt N}在实际区间最小特征值趋于无穷。 | NEARFREQ §4；固定小前缀/大素数分块与跨块误差，不覆盖高次谐波及联合基。 |
| R.2.5.8.4.6.5.5.5 / EXPERIMENT | N=100至百万相邻大素数对与三角Gram界验算。 | NEARFREQ §5；能量下降极小，浮点未认证。 |
| R.2.5.8.4.6.5.5.6 / OPEN | 高次谐波共振及独立空间证书。 | HIGHRES；稳定O(1)降能已证，有限簇已排除，分布式空间仍开放。 |
| R.2.5.8.4.6.5.5.6.1 / PROVED | CRT构造两个大素数的高次谐波差频1/q+δ，误差≤1/(2rs)。 | HIGHRES §1；非素数对存在证明。 |
| R.2.5.8.4.6.5.5.6.2 / PROVED | 二频降能为2/q(1−1/q)|cos(2πM/q)sinc(Lδ)|+O_q(log z/z)。 | HIGHRES §2；q=2且r/z,s/z→1时趋于√2/π，非全N最优性。 |
| R.2.5.8.4.6.5.5.6.3 / PROVED | 固定数量收缩频率簇且D/(Lλmin(B))→0时，真实区间最小能量趋于无穷。 | HIGHRES §3；簇中心可变化；不覆盖全部分布式频率或病态Gram。 |
| R.2.5.8.4.6.5.5.6.4 / EXPERIMENT | 至百万的高次共振对及六维联合空间比较。 | HIGHRES §4；高次共振降能约.45，六维改善很小，浮点未认证。 |
| R.2.5.8.4.6.5.5.6.5 / OPEN, PARKED | 全截止分布式高次谐波或独立结构化联合空间。 | INTSPEC；全截止整数单体基有严格反例；连续高次与多体一般情形仍开放。 |
| R.2.5.8.4.6.5.5.6.5.1 / PROVED | 奇偶预筛后全单体谐波等价于模素数剩余类加法空间，H与B均为整数矩阵。 | INTSPEC §1；J>=D时Vandermonde保证满秩。 |
| R.2.5.8.4.6.5.5.6.5.2 / EXPERIMENT | N=100至30000六个输入，整数向量精确认证负二次型。 | INTSPEC §2；另三大输入迭代未收敛，不作失败证明。 |
| R.2.5.8.4.6.5.5.6.5.3 / REFUTED | 全截止整数单体空间对任意N均存在Rayleigh商<1。 | INTSPEC §3–4；N=50000的H−B严格正定，有理数残差下界>0.000167。 |
| R.2.5.8.5 / OPEN | 返回振子定义层，探索其他光滑非负指数惩罚与逐层幸存不变量。 | SATDES；用户确认饱和惩罚设计。 |
| R.2.5.8.5.1 / PROVED | H_k=(1−E_{k−1})h_k，整数总惩罚0或1，实数总惩罚在[0,1]。 | SATDES §2；失去振子独立性。 |
| R.2.5.8.5.2 / PROVED | 紧支撑光滑固定谷底，逐层只填平新增非法谷底。 | SATDES §3；固定面积与扩展半单位边界。 |
| R.2.5.8.5.3 / OPEN, PARKED | 独立控制新增排除面积及幸存不变量。 | SATPHASE；固定面积已证、局部几何不足；真实相位耦合仍开放。 |
| R.2.5.8.5.3.1 / PROVED | 扩展半单位的记账区间上，面积=c_phi·幸存数，新增惩罚面积=c_phi·新增删除数。 | SATPHASE §1；非独立下界。 |
| R.2.5.8.5.3.2 / PROVED | 任意平移不变的点态有限阶局部导数泛函积分仅为幸存数的仿射函数。 | SATPHASE §2；不覆盖非局部或相位依赖泛函。 |
| R.2.5.8.5.3.3 / REFUTED | 固定谷底形状、前缀函数、局部禁止数和完整周期密度足以保证幸存。 | SATPHASE §3；N=28改模5相位全灭反模型，真实N=28不全灭。 |
| R.2.5.8.5.3.4 / PROVED | 以±余数轨道最大删除质量定义最坏相位裕度，至多一个相位可使非空前缀全灭。 | SATPHASE §4；与旧GEOM等价；随机相位概率不能用于实际M。 |
| R.2.5.8.5.3.5 / PROVED | 平移与反射相关精确恢复差/和计数，从而恢复平方余数轨道能量。 | SATPHASE §5；并未独立控制相关。 |
| R.2.5.8.5.3.6 / EXPERIMENT | 997例7884个r>=5真实前缀，7883个对同禁止数的任意下一相位鲁棒。 | SATPHASE §6；唯一N=28,r=5例外；至百万选定输入，非普遍证明。 |
| R.2.5.8.5.3.7 / OPEN | 利用真实相位M mod r与物理区间的耦合，排除实际全灭。 | RIGID；刚性、相位分离及受限平移幸存已证，原区间非空未证。 |
| R.2.5.8.5.3.7.1 / PROVED | 相位一致当且仅当对应素数乘积整除两中心平方差。 | RIGID §1；不推出存在全坐标相异的候选。 |
| R.2.5.8.5.3.7.2 / PROVED | 固定z的真实中心，由素数至O(log z loglog z)的前缀相位唯一确定（充分大z）。 | RIGID §2；允许省略固定数量的坐标，非筛下界。 |
| R.2.5.8.5.3.7.3 / PROVED | z>=10时同截止不同中心在[z/2,z]至多三个相位相同。 | RIGID §3；不能推出候选全无碰撞。 |
| R.2.5.8.5.3.7.4 / PROVED, restricted | 固定前缀及下一素数，有前缀见证时，同前缀中心前向平移序列至多两次可全灭，第三次平移后必幸存。 | RIGID §4；尺度Q，不覆盖原中心或新截止。 |
| R.2.5.8.5.3.7.5 / EXPERIMENT | z=10,31,100,316,1000全部中心对相位一致性及前缀单射审计。 | RIGID §5；精确整数，不使用素数对，不是非空验证。 |
| R.2.5.8.5.3.7.6 / OPEN | 研究假设全灭时所有前缀候选的同步最小素因子约束。 | TERMFACTOR；末端精确删除及受限冗余已证，独立前缀下界仍缺。 |
| R.2.5.8.5.3.7.6.1 / PROVED | r>sqrt(M)时新增删除恰为大端rs、小端素数N−rs，唯一最小素因子r；r|N时零删除。 | TERMFACTOR §1；窄于旧TAIL适用区间，消除双计数。 |
| R.2.5.8.5.3.7.6.2 / PROVED | 素数z截止壳内最后振子至多删除一对，非零当且仅当N−z²>z为素数；冗余比例趋于1。 | TERMFACTOR §2；仅素数截止壳，单点前缀风险未排除。 |
| R.2.5.8.5.3.7.6.3 / PROVED, restricted | 充分大z及0<=w<=sqrt(z)/2时，末端[z−w,z]总删除至多2(w+1)²，独立于幸存位置。 | TERMFACTOR §3；仍需前缀数大于预算。 |
| R.2.5.8.5.3.7.6.4 / PROVED, restricted | w=o((log z)^(1/3))时每壳内比例1−o(1)的输入整个窄末端冗余。 | TERMFACTOR §4；非逐输入证明，不覆盖广尾部。 |
| R.2.5.8.5.3.7.6.5 / EXPERIMENT | 301素数壳277045输入乘积公式审计；1156输入独立逐层集合复核，另687窄尾部集合复核。 | TERMFACTOR §5；精确整数，无不一致。 |
| R.2.5.8.5.3.7.6.6 / OPEN, PARKED | 排除素数截止末端单点全灭，或取得独立近末端前缀下界。 | TRIBUDGET；尾部上界改进，前缀独立下界仍缺，暂缓直接比较。 |
| R.2.5.8.5.3.7.6.6.1 / EXACT | N=z²+p特殊族C_<z=1+C_final；第二点与该族物理区间非空等价。 | TRIBUDGET §1；非辅助存在性证明。 |
| R.2.5.8.5.3.7.6.6.2 / PROVED, restricted | 充分大z,w<=sqrt(z)/2时末端素数因子域精确为r<=s<=2z−r；奇偶容量约w²/4。 | TRIBUDGET §2；只限制新增删除。 |
| R.2.5.8.5.3.7.6.6.3 / PROVED, restricted | 利用经典Brun–Titchmarsh，壳内新增删除比例≪(w+1)²/(log²(w+2)log z)，w=o(sqrt(log z)loglog z)时趋零。 | TRIBUDGET §3；非逐输入、非前缀下界。 |
| R.2.5.8.5.3.7.6.6.4 / EXPERIMENT | 40组因子域（奇偶各20）一致，20组奇z壳删除审计；z=99991,w=100预算60、最大实际删除31。 | TRIBUDGET §4；不枚举最终素数对。 |
| R.2.5.8.5.4 / OPEN | 返回饱和系统设计层，寻找独立下界机制，优先审计真实输入变化下删除历史的结构。 | TRIBUDGET §5；避免重复旧PROP/GEOM/TAIL和奇偶障碍，未证传播或修复。 |
| R.2.5.8.5.4.1 / OPEN + ACTIVE | 检验固定素数端点时，合数删除量能否独立压到前缀下界以下。 | SECTORS §4，二、三因子合计仍缺足够强的上界。 |
| R.2.5.8.5.4.1.1 / EXACT | 固定素数端点后按最小素因子扣除。 | ROUGHSHIFT §1，有序中心窗口。 |
| R.2.5.8.5.4.1.2 / PROVED, restricted | 充分大反例要求总体超额大于 26%，且对几乎所有所选模数的全部允许类超额大于 20%。 | ROUGHSHIFT §2–3，线性筛和粗数定理的推导，待独立复核。 |
| R.2.5.8.5.4.1.3 / PROVED, restricted | 每个大起点附近几乎所有位移的合数计数与基准渐近相符。 | ROUGHSHIFT §4，不能指定零位移。 |
| R.2.5.8.5.4.1.4 / REFUTED | 大量对称位移共享指定素数且中心通过前缀，就可保留该素数。 | ROUGHSHIFT §5，有限反例及一般构造。 |
| R.2.5.8.5.4.1.5 / EXPERIMENT | 五个输入的最小素因子计数与逐层删除结果相同。 | ROUGHSHIFT §7，有限复算。 |
| R.2.5.8.5.4.1.6 / PROVED, restricted | 至多 19 个给定范围素数的乘积，典型联合类重复全局比值。 | JOINTRES §1–2，不含所有类。 |
| R.2.5.8.5.4.1.7 / PROVED, restricted, review pending | 采用 Lichtman 定理 1.7 (1.7)，充分大中心空窗的必要范围为 1.275 < R_N < 1.333。 | STAGED §2–4。需独立复核筛权条件，尚未排除空窗。 |
| R.2.5.8.5.4.1.8 / PROVED, restricted, review pending | 截止改为 N^(5/32) 时，充分大中心空窗要求 C₂+C₃ > 1.0894(Z₂+Z₃)。 | SECTORS §1–4。独立控制四因子及以上的尾部。 |
| R.2.5.8.5.4.1.9 / REFUTED, restricted, review pending | 仅凭单端分布加分层上界能推出中心真素数搭档。 | PARITYBLOCK §1–6。固定整数集合反模型，未否定真素数的猜想。 |
| R.2.5.8.5.4.1.10 / PROVED, restricted, review pending | 对充分大偶数，2G_N + H₁ − H₂/2 > 0.369 D_N。 | PARITYBOUND §1–5。未证 H₁ − H₂/2 的逐点上界。 |
| R.2.5.8.5.4.1.11 / PROVED, restricted, review pending | 取 b=8/87 时，充分阈值严格提高为 2G_N + H₁ − H₂/2 > 0.3697 D_N。 | PARITYOPT §1–5。参数扫描不作为最优性证明，逐点上界仍缺。 |
| R.2.5.8.5.4.1.12 / PROVED, restricted, review pending | 在当前粗数支持上，将 Liouville 符号替换为单位 Möbius 符号只产生 o(D_N) 的逐点误差。 | UNITARY §1–5。现有无支持限制的符号模式定理不能直接推出所需上界。 |
| R.2.5.8.5.4.1.13 / REFUTED, restricted, review pending | 把单位 Möbius 论文的逐点四分解直接限制到当前粗数支持，可控制所需带符号和。 | UNITARYNO §1–5。每个构造对都含固定小因子 2 或不超过 $2\log N$ 的素因子，故与支持完全不相交。 |
| R.2.5.8.5.4.1.14 / EXPERIMENT | 逐项计算单位 Möbius 带符号充分目标，检验 0.36 阈值的有限行为。 | UNITARYAUDIT §1–3。穷举至 $2\cdot10^5$ 并作两个固定种子样本；有限数据不外推。 |
| R.2.5.8.5.4.1.15 / PROVED, restricted, review pending | 在当前单交换区域架构中，$W_\theta=1-\theta a$ 的斜率 $\theta=1/2$ 唯一最大化认证常数。 | CHENSLOPE §1–3。$\theta<1/2$ 需新增交换区域；不排除非线性权重。 |
| R.2.5.8.5.4.1.16 / PROVED, restricted, review pending | 加入 $a(q)=2$ 的第二三因子交换区域后，从 $1/2$ 降低线性斜率只会严格削弱充分常数。 | CHENSECTOR2 §1–4。导数严格为正。 |
| R.2.5.8.5.4.1.17 / PROVED, restricted + EXPERIMENT | 非线性截断权保留 0.3697 下界并消去高因子层；显式剥离 $-G_N$ 后得到独立目标。 | CHENTRUNC §1–4。独立目标在全部有限样本中远高于 0.36；不作渐近外推。 |
| R.2.5.8.5.4.1.18 / PROVED correction | 审计发现旧分解漏掉半权半素数层 $E_{1,N}/2$；给出正确恒等式并逐项复算。 | CHENTRUNCAUDIT §1–3。旧程序直接算 $\widetilde H+G_N$，故原数值表未受污染。 |
| R.2.5.8.5.4.1.19 / PROVED, restricted | 对截断权族 $(1,t,0)$，现有筛主项为 $K(t)=A-(1-t)J-4t\beta$；正主项迫使 $t>0.4481564$。 | CHENTRUNCPARAM §1–4。只排除靠把 $E_{1,N}$ 系数降近零的参数修补。 |
| R.2.5.8.5.4.1.20 / PROVED lemma + EXPERIMENT | 对固定 $N$，$K(t)D_N-Q_{t,N}$ 关于 $t$ 仿射，最优参数必在端点；乐观上包络的全部有限样本仍为负。 | CHENTRUNCAUDIT2 §1–3。端点引理严格；跨尺度表格不外推。 |
| R.2.5.8.5.4.1.21 / PROVED, restricted | 分扇区权的主项泛函为 $A-J+\int t(x)(j-4v)$，且局部核 $j(x)-4v(x)$ 在整个中等因子区间严格为正。 | CHENSECTORWEIGHT §1–4。只排除不付主项代价的扇区降权；未控制扇区奇偶差。 |
| R.2.5.8.5.4.1.22 / PROVED, restricted | 局部核统一满足 $j-4v>12$；正主项迫使总降权积分小于 $0.030829$。 | CHENSECTORBUDGET §1–3。最多完全关闭约 $25.55\%$ 的指数区间；仍未证明坏贡献集中。 |
| R.2.5.8.5.4.1.23 / EXPERIMENT | 允许每个 $N$ 选择最优小扇区、免除主项损失并使用主项上包络；$N\ge10^5$ 的固定种子样本仍无成功值。 | CHENSECTORAUDIT §1–3。有限浮点实验，不作渐近否定。 |
| R.2.5.8.5.4.1.24 / PROVED | 交换合数端点严格只有 $\Omega=2,3,4,5$ 四层；独立目标等价于有限层不等式 (5)。 | CHEN4LAYERS §1–4。Newton 矩展开显示低阶矩截断必须保留 $8V_5$ 余项。 |
| R.2.5.8.5.4.1.25 / PROVED, restricted | 中心窗内全部因子大于 $N^{1/6}$ 的五素因子数有 $\gg N/\log N$ 个；指数单纯形不收缩。 | CHENV5GEOM §1–4。只证明单端非稀薄；未给出带三因子另一端条件的 $V_5$ 下界。 |
| R.2.5.8.5.4.1.26 / PROVED, restricted | 直接识别 $V_5$ 的第三次 Buchstab 暴露需要模数至 $N^{3/5}$；当前三因子序列仅有 $\theta<1/2$ 分布。 | CHENV5LEVEL §1–4。只限制当前直接模数法；新 switching 或双端相关仍可能绕过。 |
| R.2.5.8.5.4.1.27 / CORRECTED audit | 最终超平方根主定理不能直接移植到受限 $P_3$；但以单个素数变量长度排除一般卷积命题的理由过强。 | CHENV5LIT §1–4；由下一节点收紧。 |
| R.2.5.8.5.4.1.28 / PROVED decomposition, OPEN application | dyadic $P_3$ 块可写成除数有界双线性卷积；$r\in[N^{1/10},N^{1/3}]$ 匹配 Maynard Prop. 5.1 的系数区间。 | CHENV5TYPEII §1–3。尚缺模权三重良好可因子化与增长余类一致性；小因子带宽为 $7/870$。 |
| R.2.5.8.5.4.1.29 / PROVED, restricted | 平衡三素因子自然模权违反良好可因子化的必要支持条件；增长余类一致水平 $153/256$ 距 $3/5$ 差 $3/1280$。 | CHENV5FACT §1–4。只排除自然权原样调用现成定理；精细 support factorization、switching 或直接带符号估计仍开放。 |
| R.2.5.8.5.4.1.30 / PROVED geometry + EXPERIMENT | 未被 $153/256$ 覆盖的五因子指数全部落在宽 $1/128$ 的平衡壳；相对体积精确为 $2187/2^{29}$，自然对数权积分比例严格小于 $4.075021\cdot10^{-6}$。 | CHENV5GAP §1–4。几何常数严格，QMC 仅复算；尚未转成带 $q=N-p\in P_3$ 条件的相关端点上界。 |
| R.2.5.8.5.4.1.31 / PROVED, restricted | 对每个充分大偶数，最后 $3/1280$ 水平缺口内的交换五因子端点满足 $V_5^{\rm gap}<7.421\cdot10^{-8}D_N$。 | CHENV5GAPBOUND §1–4。乘法大筛加一维粗数上筛；独立于 Goldbach 对。只处理平衡缺口，$V_5$ 主体仍开放。 |
| R.2.5.8.5.4.1.32 / PROVED applicability audit | 对 $x_i\in(1/6,9/50]$、$\rho\in[9/50,1/5]$，自然三卷积块以至少 $23/480$ 余量满足 Lichtman 底层色散条件；主体内另有显式分组反例。 | CHENV5CORE §1–4。证明正体积核心可用及直接分组不全；尚未完成核心的 Buchstab 数量上界或剩余区 switching。 |
| R.2.5.8.5.4.1.33 / PROVED necessary window + EXPERIMENT | 枚举全部 27 种直接分组，证明可行必有 $1/6<\rho<1/4$；按主体自然权的 QMC 覆盖约 $20.36\%$。 | CHENV5COVER §1–4。窗口定理严格；覆盖率仅为有限数值证据。外带 $[8/87,1/6]\cup[1/4,1/3)$ 必须 switching 或重新展开。 |
| R.2.5.8.5.4.1.34 / PROVED | 对固定三因子块，27 种分配严格等价于以最大合格因子作 $u$ 的三个候选；可行域在 $\rho$ 轴上的投影恰为 $(1/6,1/4)$。 | CHENV5REDUCE §1–4。纯线性结构定理并经双算法复算；没有给出整数端点分布或 $V_5$ 主体上界。 |
| R.2.5.8.5.4.1.35 / PROVED | 排除“余下两因子同入 $b$”候选；全部 27 分配精确等价于两个线性多面体，并以有理正余量见证证明二者都必要。 | CHENV5POLY2 §1–5。严格结构化工具适用域；尚缺多面体积分、dyadic 求和和逐偶数 $V_5$ 上界。 |
| R.2.5.8.5.4.1.36 / PROVED analytic reduction + EXPERIMENT | 固定前三个五因子指数后，全部直接可行 $\rho$ 精确化为至多三个显式区间；以 $\operatorname{Li}_2$ 原函数解析积分端点权，将自然积分从五维降至四维。 | CHENV5FIBER §1–5。区间公式与原函数严格；$20.3583\%$ 仍为有限 QMC。尚缺四维认证积分和分布余项求和。 |
| R.2.5.8.5.4.1.37 / PROVED | 将平方根以下乘法大筛和一维粗数上筛直接用于完整五因子权，证明对每个充分大偶数 $V_5<0.019021D_N$。 | CHENV5GLOBAL §1–6。独立于 Goldbach 对；手算界为 $87/3840$，有向舍入改进常数。$V_3$ 与偶数层下界仍开放。 |
| R.2.5.8.5.4.1.38 / PROVED | 认证实际线性筛常数 $C_b<6.109101$，改进完整五因子界为 $V_5<0.005343D_N$，并得完整三因子界 $V_3<4.1767D_N$。 | CHENODDGLOBAL §1–4。均为逐偶数独立上界；$V_3$ 常数仍过大，指向保留两素因子结构的 switching。 |
| R.2.5.8.5.4.1.39 / PROVED | 由 $V_3\le V$ 改进完整界为 $V_3<2.163614D_N$；证明抽出 $q$ 最小因子后的一维 switching 在 $\rho<1/6$ 逐纤维更差，在 $\rho\ge1/6$ 无剩余筛水平。 | CHENV3SWITCH1 §1–4。逐偶数独立上界及路线关闭；下一步需真正双线性 switching 或偶数层联合下界。 |
| R.2.5.8.5.4.1.40 / PROVED applicability audit | Matomäki--Zuniga-Alterman 的框架检测 $(p,P_3)$，并将切换后序列的分布 A4 及主项比较 A5 作为独立假设；当前两个 $P_3$ 边缘水平不能推出这些条件。 | CHENV3SWITCHLIT §1–5。直接移植会把目标双端相关作为 A4 假设而循环论证；需新证固定 $r$ 块的双线性色散。 |
| R.2.5.8.5.4.1.41 / PROVED | 证明交换总量 $V>1.4996D_N$，但素数端点层现有上界 $B<2.163614D_N$ 已大于该下界，故由 $V-B-V_3-V_5$ 直接推出偶数层下界失败。 | CHENEVENSUB §1–5。逐偶数独立常数；需改进 $B,V_3$ 或直接构造偶数奇偶偏向下筛。 |
| R.2.5.8.5.4.1.42 / PROVED equivalence, CONDITIONAL target | 精确消去偶数层，得到 $2Q_N=2E_0+E_1+B+2V_3+2V_5-V$；结合已证 $V,V_5$ 界，将充分目标压成 $2E_0+E_1+B+2V_3\le2.2088D_N$。 | CHENCOMBINED §1–4。等价式与 $0.000114D_N$ 预算严格；联合上界本身仍 OPEN。单独 $V_3$ 常数至少需降至 $1.1044$ 以下。 |
| R.2.5.8.5.4.1.43 / EXPERIMENT | 精确枚举联合目标的四项，检验 $\mathcal C_N\le2.2088D_N$ 的有限行为。 | CHENCOMBINEDAUDIT §1–3。$[10^6,10^7]$ 固定种子 500 个样本全部失败，范围 $[2.408133,3.890452]$；三类恒等式 mismatch 均为零。有限数据不反驳渐近命题，但显示质量主要来自 $2E_0+E_1$。 |
| R.2.5.8.5.4.1.44 / CONDITIONAL theorem | 在显式平均二线性 Hardy--Littlewood 假设 (HL2) 下，证明 $2E_0+E_1\sim\log(79/4)D_N$，故联合目标最终必失败。 | CHENSEMIHL §1–4。常数及 $>0.774D_N$ 缺口由有理级数认证；(HL2) 不是现有 BV/线性筛结论，不能当作无条件输入，也不推出本项目已证明。 |
| R.2.5.8.5.4.1.45 / CONDITIONAL route closure | 对全部 $0\le t\le1/2$ 精确消元，并在 (HL2) 下证明半素数层超过当前认证常数所容许的最乐观非负预算。 | CHENFAMILYHL §1–4。差值仿射且在 $t=1/2$ 仍有 $>0.377178D_N$ 缺口；关闭统一截断权族的非负逐层架构，不排除 signed switching。 |
| R.2.5.8.5.4.1.46 / PROVED applicability audit | 核对 2026 年固定移位素数抵消及二次 Chen 权能否输入当前 signed switching。 | CHENSHIFTLIT §1–6。固定/平均移位结果的量词与 cutoff 不足；二次扇区权绕过统一 $t$ 障碍，但只证 prime+$P_2$，未给当前中央窗的 switched $P_3$--$P_3$ A4/A5。 |
| R.2.5.8.5.4.1.47 / PROVED | 对中央窗内任意半素数，Wang--Zhu--Song 中间带占用数满足 $v_2\le1$，故二次新增项 $\binom{v_2}{2}$ 逐点为零。 | CHENQUADSUPPORT §1–4。因 $2d_0=25/64<1$；结论含重因子且从偶数 $N\ge6$ 成立。原二次项不改变 $E_0,E_1$，改进来自 $\Omega\ge3$ 层。 |
| R.2.5.8.5.4.1.48 / PROVED, restricted | 证明上端点和 $<1$ 的双标记带在中央半素数上恒为零；真正命中半素数的跨带项若直接作除数模数则要求 level $1$。 | CHENCROSSLEVEL §1–4。当前 $3/5$ 与 $153/256$ 输入分别缺 $2/5$、$103/256$；只限制直接 product-modulus 实现，不排除保留双变量的 determinant switching。 |
| R.2.5.8.5.4.1.49 / PROVED audit | 直接检查二次 Chen 权公开 Lean 库，区分已形式化归约与仍显式假设的解析估计。 | CHENQUADFORMAL §1–5。存在性定理接收 `RefinedAnalyticBounds`；signed weight 又接收十一项 `MarkedAsymptoticBounds`。README 明示完整无条件 Lean 证明开放。此结论不否定手写证明。 |
| R.2.5.8.5.4.1.50 / PROVED | 对公开 `MarkedCounts.lean` 的四个二次 pair marks 作完整支撑审计，证明它们在中央窗所有半素数上逐点为零。 | CHENFULLQUAD §1–4。四个最大乘积指数依次为 $31/100,1121/3200,387/1000,25/64$，均小于 $1$；统一结论从偶数 $N\ge6$ 成立。 |
| R.2.5.8.5.4.1.51 / PROVED | 在公开权实际适用的平方自由中央半素数上，证明四个短带总占用至多为一，并把完整点权精确化为 $W=7-5a-4b-3c-2d$。 | CHENP2COLLAPSE §1–4。对偶数 $N\ge10$，唯一可行权值为 $2,3,4,5,7$，故原权在中央 $P_2$ 上严格为正，不能提供当前所需负抵消。 |
| R.2.5.8.5.4.1.52 / PROVED | 用 Nagura 显式短素数区间，对每个偶数 $N\ge2502$ 构造中央素数和中央平方自由半素数，且二者四短带占用都为零。 | CHENZEROCOLLIDE §2–5。任何仅依赖 $(a,b,c,d)$ 的点权都不能逐点给两者异号；这是余项统计的无条件不可分辨定理，不声称左端 $N-m$ 为素数。 |
| R.2.5.8.5.4.1.53 / PROVED | 将零资料碰撞推广到任意固定亚平方根截止 $N^\theta$，并证明 $\theta=1/2$ 恰为完整小因子资料逐点分离素数/合数的尖锐边界。 | CHENCUTOFFSHARP §2–5。对每个 $\theta<1/2$ 及充分大偶数都有 prime/$P_2$ 空 profile 碰撞；到 $1/2$ 则等价于完整试除，不能作为免费筛输入。 |

## 5. 暂缓节点及当前活跃节点的详细档案

### R.2.5.4.4.4 — 普遍成立的解析不等式

**Parent:** R.2.5.4.4 — 振子的新增排除能力。

**Motivation:** 用独立上界排除所有后续振子合计消灭全部候选的可能性，而不是对每个频率或每个阶段逐一猜测。

**Objective and domain:** 对偶数 N=2M，令 z=floor(sqrt(N))、L=M-z-1，并取 r0 为首个严格大于 N^(1/3) 的素数；研究存在有效尾部阶段的充分大 N。C(N)=C_r0 是 d∈[0,L] 中通过所有 r<r0 的候选对数，B(N)=sum_{r0<=r<=z} B_r(y(N))（只取素数 r）。目标为

\[
C(N)\ge f(N),\qquad B(N)\le g(N),\qquad f(N)>g(N).
\]

**Contribution:** 已证明 C_final≥C(N)-B(N)。若三个不等式在同一范围内成立，则该范围内全截止纯周期振子非空，进而得到实际素数对。尾部非空证书同时意味着所有前缀阶段非空（因为筛选只会删除）。这是一条充分路线，不是 Goldbach 的必要条件。

**Evidence:** TAIL 中 N=10^4,10^5,10^6,10^7 的有限证书；对应剩余尾部振子 17、51、143、399。成功的 y 分别为 11、11、31、47，为事后探索性选择。固定弱筛存在证书失败。

**Blocker:** 缺乏一致、独立、普遍有效的解析上下界。尤其须检查现有筛法在立方根级前缀的下界限制，不能用启发式独立性假设替代证明。尾部预算是否随 N 一致足够小也未确定。

**Success criteria:**
- 冻结 r0、y(N) 的定义和使用范围。
- 分别证明 R.2.5.4.4.4.1 和 R.2.5.4.4.4.2，不使用 Goldbach 或目标素数对的存在性。
- 完成 R.2.5.4.4.4.3，给出严格正差及明确阈值。
- 回到父节点检查证书覆盖范围，再处理小 N、终止情形及纯周期区间的适用限制，最后才能判断是否解决 R。

**Exit criteria:** 若所选解析工具给不出正下界、上界过松或出现具体奇偶性障碍，先记录失败命题、适用范围及理由，返回 R.2.5.4.4；若整个排除预算方法无有效改进，则返回 R.2.5.4，并可分配新的 R.2.5.4.5。此时不得把未证明的普遍不等式作为后续引理。

**Next action / return decision:** .1 和 .2 已审计：立方根下界未证，固定 y 必失败，增长 y 上界仅达到正确数量级；y<=立方根的最佳预算精确返回 R.2.4 的 PP/SS 判据（对角修正）。因此暂缓 .4.4.4 及 .3 的直接比较，返回 R.2.5.4.4。重新启动条件：独立的常数级正差、非循环的结构约束，或相容的新分界点。不能拼接不相容的前缀与尾部界。

**References:** TAIL，PAR，COL，PREFIX，BUDGET；历史提交见 §3。

### R.2.5.4.4 — 当前子树的父节点

**Parent:** R.2.5.4，逐层振子非空性。

**Objective:** 寻找不依赖于已搁置 PP/SS 比较的新增删除约束；如果没有明确非循环改进，返回 R.2.5.4 开启新的兄弟节点 R.2.5.4.5。

**Next action:** .5.4 已取得有限尺度定理，但标准筛法仍未覆盖目标范围。已返回 .5，评估不依赖大量幸存点下界的其他有限见证构造。

**Success / exit:** 提出并证明可覆盖目标阶段的独立约束；如只能重写最终素数对存在性，记录并返回父节点。

### R.2.5.4.4.5.4 — 暂缓直接迁移

**Parent:** R.2.5.4.4.5，幸存位置的平方差结构。

**Motivation:** 无限周期平方差gcd没有大素因子，有限样本几乎总是保留这一结构，尝试以有限见证代替总数估计。

**Objective:** 对物理候选区间 [0,M-floor(sqrt(N))-1] 中的非空前缀集合 S_r，独立证明下一素数 r≥5 不整除其平方差gcd，或在例外时证明 r 不整除 gcd(H,M²-d0²)。不要求有限 H 恒等于无限 H；该更强命题已有反例。

**Contribution:** 若从独立非空的早期前缀出发，逐层覆盖所有后续 r，便可归纳得到非空。只对一个固定前缀同时排除单层全灭，不足以保证所有后续掩码的交集非空。

**Evidence:** GEOM §2–4，精确CRT定理及196775层审计。短窗口反例及完整周期平移限制见§5。

**Blocker:** CRT见证可能远离物理区间；有限窗口可引入额外gcd因子。尚无普遍有限见证构造。

**Success / exit:** 获得独立可证的逐层有限见证或持久不变量；若只能依赖超长周期或重新假设所求解存在，记录限制并返回 .5、.4.4、必要时 .4。

**Return decision:** TRANSFER 已证余数桶容量约束与标准二维筛范围内有限gcd精确不变量，抽样至百亿442例均通过；但直接证明仍依赖前缀幸存数下界，不能超越现有筛法阈值。暂缓直接迁移，返回 .5。恢复条件为独立的有限见证构造或更强的下界。

**References:** GEOM、MID、COL、TRANSFER。

### R.2.5.4.4.5 — 暂缓平方差几何路线

**Objective:** 寻找不依赖已有大幸存数下界的平方差见证构造，保持与逐层非空的父目标联系。

**Return decision:** REPAIR 已证局部修复的固定半径反例及平方半径与孪生素数的蕴含关系。全局有限见证未否定，但现有直接构造无独立进展。暂缓 .5 以及已审计的 .4.4 路线，经父节点返回 .4。恢复条件：不依赖短窗口、最终解或既有不足的筛法下界的全局构造。

### R.2.5.4 — 暂缓逐层非空性路线

**Objective:** 证明全物理区间中逐层或分组振子不会使候选集合变空；不要求每个幸存位置均可局部修复。

**Return decision:** PROP 已完成反例传播审计。固定截止周期性不足，稀疏删减反模型表明边缘渐近与密度一覆盖不足；真实算术传播仍开放。暂缓 .6 及逐层路线，返回 R.2.5。

**Success / exit:** 获得可覆盖全部阶段的非循环证明；若只是在新语言中重述有限区间非空性，则返回 R.2.5，必要时 R.2 或 R。

### R.2.5 — 全局傅里叶路线（重新开启）

**Objective:** 重新评估全局、非逐层有限区间傅里叶机制；要求独立控制单个N的非空性，不能将平均结果或新等价表达视为突破。

**Return decision:** DENOM 已严格控制低分母块，但高分母尾项仍缺独立估计，且固定符号假设被实际物理窗口反例否定。暂缓本节点，返回 R.2。恢复条件为独立的高分母有符号下界或其他真实素数敏感结构。

### R.2 — 振子覆盖路线（重新开启）

**Return decision:** JOINT 给出低阶联合边缘反模型，已探索的振子机制均缺独立全截止证明。暂缓 R.2，返回根 R。恢复条件为可独立证明的区间特有高阶约束或真正素数敏感的新工具。

### R.3 — 暂缓算术关联路线

**Objective:** 利用真实素数的相位敏感算术结构独立控制单个偶数的反射关联。

**Evidence:** 已读 gb/hub 历史有效摘要；R.3.1 证明一般集合全部差关联仍不足以决定和关联正性。

**Return decision:** R.3.4 已证有符号平均抵消，但无法控制单点。暂缓 R.3，返回根 R；恢复条件为独立单点加权Möbius估计或其他真实素数敏感约束。

### R.4 — 暂缓加法组合路线

**Parent:** R。

**Objective:** 寻找利用真实素数算术结构的单点加法覆盖证书。

**Evidence:** R.4.1 严格构造素数级稀疏集合，差集完整、和集恰缺指定一点；通用扩张路线 NO-GO。

**Return decision:** R.4.2 否定通用大频谱逆证书；暂缓 R.4，返回 R。恢复条件为真正素数敏感的逆定理。下一候选为相对转移的单点误差证书，须先审计所需估计是否独立于 Goldbach；尚未登记新节点。

**Success / exit:** 单点非空证书必须非循环且覆盖实际整数区间；一般循环群反模型不否定素数特有结构。

### R.2.5.7 — 当前研究子树

**Parent:** R.2.5。

**Objective:** 用户要求改变振子定义，保持整数支撑且实现连续可微，降低频谱复杂性。

**Evidence:** SMOOTH；解析构造与五模展开已严格建立；此前 NO-GO 路线及反例保留。

**Next action:** ENERGY 已给出新的导数能量充分条件；全物理区间直接判据数值不普遍成立，转向 .7.3.4 的局部证明。

**Success / exit:** 非循环证明全截止整数非空；若无独立估计则回 R.2.5。

### R.2.5.7.3.4 — 并行开放节点

**Parent:** R.2.5.7.3。

**Objective:** 对所有充分大偶数N，在真实物理区间内独立证明 min_k integral_[k,k+1](H'^2-π²H²)<0，或得到其他相容的局部能量充分条件。

**Evidence:** ENERGY §1–3；完整周期负能量差已证，实际整体比值存在数值失败，局部扫描表现良好但未证明普遍性。

**Next action:** ADAPT 已明确点态曲率预算的局限，返回此并行节点。研究 H 在单位区间上的形状、端点零点重数对 Dirichlet 能量的影响，检验能否建立不依赖已知终态素数对的独立能量上界。若只重述非空性则登记障碍并回父节点。

### R.2.5.7.3.5.5 — 当前研究子树

**Parent:** R.2.5.7.3.5。

**Objective:** 对实际候选区间，给出不预设素数对存在的位移对数曲率最小值严格上界1；优先固定δ=1/4。

**Evidence:** CURV §2–5，精确点态导数分类、严格对数凹性及加法证书，997例有限实验。

**Blocker:** POLES 已控制大振子非局部项；固定δ平均值路线不足，中心重数仍未消除。δ趋零只恢复整除计数。

### R.2.5.7.3.5.5.5 — 当前研究子树

**Parent:** R.2.5.7.3.5.5。

**Objective:** 证明真实候选区间存在低曲率位置，须独立控制中心重数和非局部残差；不能使用已知最终素数对选择见证。

**Evidence:** POLES §1–4：极点分解、非局部尾项一致上界、平均值障碍及百万样本验算。

**Next action / exit:** MINCRT 已审计严格逐振子最优策略，存在N=100的精确反例；保留全周期统一最小值定理。改为研究整体超额预算，不要求每个振子达到最优。

### R.2.5.7.3.5.5.5.5 — 暂缓整体曲率预算

**Parent:** R.2.5.7.3.5.5.5。

**Objective:** 研究 E_M(d)=Σ_r(T_r(d)−t_r(M)) 在真实整数区间内的最小值，尝试独立证明其低于1−Σ_r t_r(M)。

**Evidence:** MINCRT；完整周期最小值可分离且δ=1/4时<0.917，但最大前缀最优策略存在精确反例，9997例仅5826通过。

**Return decision:** ADAPT 已严格否定0.083对所有N的预算，证明自适应位移可一致控制全振子残差并恢复中心重数；独立零重数证明仍缺失。暂缓直接曲率选择链，经父级返回 .7.3 并重新开启 .7.3.4。恢复条件：出现独立的有限区间曲率/中心计数约束，而不是继续缩小位移。

### R.2.5.8.4 — 当前研究子树

**Parent:** R.2.5.8（光滑指数振子）。

**Motivation:** 用户希望保持光滑非负性，同时将振子连乘化为指数内部连加，消除合法位置幅度衰减。

**Objective:** 对真实候选区间独立证明min E=0（整数E<1亦可），优先分析加法频谱和逐层形状演化。

**Evidence:** EXPOSC §1–4；精确核构造和目标等价性，N=100有限示例。原三角乘积研究节点保持开放。

**Blocker / exit:** E在整数点等于整除重数，平滑不自动证明零点存在；完整周期CRT与有限物理区间必须区分。若没有独立估计则返回R.2.5，保留所有已证结论。

### R.2.5.8.4.5 — 当前研究子树

**Parent:** R.2.5.8.4。

**Objective:** 对实际闭区间[0,L]独立证明存在E(x)<1，或等价的正测度低能量子水平集（L>=1）。

**Evidence:** ROUND §2–5；加法频谱及连续阈值取整严格成立，位移验算优于旧曲率证书。

**Blocker / exit:** 振子2的整体平均已等于1，其余贡献非负。全周期CRT或已知素数对不能证明物理区间低能量存在。尝试局部低尾和频谱约束；若无独立机制则返回 .8.4 或 .8。

### R.2.5.8.4.5.5 — 当前研究子树

**Parent:** R.2.5.8.4.5。

**Objective:** 构造(1-E)_+的独立可积下界（如多项式下逼近），验证真实有限区间积分严格正，不预设C>0。

**Evidence:** SUBLEVEL §1–4；插值、单谷底与曲率面积界已证；实验验证几何但没有提供独立存在性证书。

**Blocker / exit:** 现有面积下界依赖合法点数；重数1也可为严格局部极小；低阶矩可能不决定零质量。若谱下界仍返回原筛法或旧联合分布障碍，则返回 .8.4 或 .8。

### R.2.5.8.4.5.5.4 — 暂缓节点

**Parent:** R.2.5.8.4.5.5。

**Objective:** 检验增长阶滤波或空间依赖证书能否独立给出真实区间的正低能量面积。

**Evidence:** POLYFILTER §1–3；精确Rayleigh证书，真实区间固定次数渐近障碍，997例浮点验算。

**Blocker / exit:** 固定次数标量多项式已被排除；增长阶矩及混合频率没有独立控制。若仍等价于原始筛计数，返回 .8.4 或 .8。

### R.2.5.8.4.6 — 空间依赖研究子树

**Parent:** R.2.5.8.4。

**Objective:** 构造空间依赖Fourier权重，推导真实区间广义谱矩阵，探索逐振子累加的最小特征值统一上界<1。

**Blocker / exit:** 任意维度局部化可能只等价于已知谷底，须区分结构性非空证书与通用逼近；若无独立估计则返回.8.4。

### R.2.5.8.4.6.5 — 联合频率研究子树

**Parent:** R.2.5.8.4.6。

**Objective:** 研究多振子联合频率空间（至少二体），推导块耦合及真实区间独立特征值上界<1。

**Evidence:** SPATIAL §1–4；精确PSD矩阵，低带宽及小素数单体空间渐近障碍，有限数值实验。

**Blocker / exit:** 全截止单体基尚未排除，联合频率可能重引入高维混频和筛法障碍。若无独立估计则回.8.4.6或.8.4；保留原三角模型分支。

### R.2.5.8.4.6.5.5 — 全截止研究子树

**Parent:** R.2.5.8.4.6.5。

**Objective:** 寻找全截止相位敏感的受控稀疏基或独立空间权重，建立真实区间Rayleigh上界<1。

**Evidence:** JOINTFREQ §1–4；CRT分块、投影下界及有限区间低阶/缓慢增长阶前缀障碍严格成立；有限数值比较未通过。

**Blocker / exit:** 全截止频率接近导致Gram误差迁移失效；不等于已证明全截止失败。若不能独立控制大素数耦合，则回 .8.4.6 或 .8.4，暂缓受控前缀方法。

### R.2.5.8.4.6.5.5.6 — 高次谐波研究子树

**Parent:** R.2.5.8.4.6.5.5。

**Objective:** 检验高次谐波在小分母频率附近的共振结构是否有独立降能机制，控制全截止实际区间Rayleigh上界。

**Evidence:** NEARFREQ §1–5；全截止首谐波障碍及大素数低带宽平坦性严格成立。

**Blocker / exit:** 不能从首谐波失败推出高次谐波或所有联合基失败。禁止用已知素数对选择空间权重；若无独立耦合估计，返回.8.4.6并评估空间路线。

### R.2.5.8.4.6.5.5.6.5 — 暂缓节点

**Parent:** R.2.5.8.4.6.5.5.6。

**Objective:** 检验全截止分布式高次谐波、整数谱矩阵及共振图，寻找非循环真实区间证书。

**Evidence:** HIGHRES §1–4；差频构造、稳定降能公式、有限簇障碍及数值审计。

**Blocker / exit:** 有限簇不足；全分布频率的Gram及耦合未控制，不能借已知合法点局部化。若不能获得独立算术界，返回.8.4.6重新评估空间方法。

### R.2.5.8.5 — 饱和惩罚研究子树

**Parent:** R.2.5.8。

**Objective:** 返回光滑非负指数振子设计层，寻找可独立控制逐层幸存的结构不变量，而非继续任意扩大谱空间。

**Evidence:** INTSPEC §1–4；六例精确证书及N=50000严格反例。已有连续阈值与面积几何等结果保留。

**Blocker / exit:** 尚无普遍有限区间非空性估计；全截止整数单体基失败不能推出所有空间权重失败。新设计须提供独立机制，否则回R.2.5或R.2评估。

### R.2.5.8.5.3 — 固定谷底研究子树

**Parent:** R.2.5.8.5。

**Objective:** 从固定谷底和饱和惩罚推导独立逐层面积下界或幸存不变量；明确形状不变量与算术存在性之间的区别。

**Evidence:** SATDES §2–3。

**Blocker / exit:** 面积等价于幸存数，需独立算术估计，不能循环使用非空性。

### R.2.5.8.5.3.7 — 真实相位研究子树

**Parent:** R.2.5.8.5.3。

**Objective:** 独立控制真实相位和实际有限区间的耦合，证明任一真实前缀不会被下一振子全部消灭。

**Evidence:** SATPHASE §1–6；面积精确记账、局部泛函局限、匹配密度反模型及非局部轨道条件已证；7884层有限审计。

**Blocker / exit:** 轨道条件等价于旧GEOM平方差判据，非普遍鲁棒性证明；必须获得真实M与区间的新算术约束，否则回R.2.5.8或R.2.5.4。

### R.2.5.8.5.3.7.6 — 同步因子结构研究子树

**Parent:** R.2.5.8.5.3.7。

**Objective:** 假设真实全灭，研究所有候选的M²−d²因子结构，寻找独立原区间矛盾或新增删除上界。

**Evidence:** RIGID §1–5；真实相位刚性、早期单射、近截止分离及受限前向平移非空定理。

**Blocker / exit:** 相位码距不能给出零碰撞；平移尺度Q太大且改变全截止。若无独立同步因子约束，不继续等价重述，返回R.2.5.8或R.2.5.4。

### R.2.5.8.5.3.7.6.6 — 暂缓节点

**Parent:** R.2.5.8.5.3.7.6。

**Objective:** 利用末端精确因子公式研究N=z²+p的单点全灭风险，或建立独立近末端前缀下界，探索可否扩大冗余后缀。

**Evidence:** TERMFACTOR §1–5；末端新增删除精确、窄带容量、壳内密度一冗余及整数审计。

**Blocker / exit:** 单点风险与前缀非空仍未证；窄带密度一不是逐输入证明，若仅重复TAIL/BUDGET则返回R.2.5.8或R.2.5.4。

### R.2.5.8.5.4 — 饱和系统的独立结构机制

**Parent:** R.2.5.8.5。

**Objective:** 研究饱和振子系统的独立结构机制，优先检验真实输入变化下的删除历史能否产生独立下界而非仅计数恒等式。

**Evidence:** TRIBUDGET §1–4；末端域和上界已严格加强，但近末端前缀下界仍缺。保留此前所有已证结果。

**Blocker / exit:** 不把密度一冗余当成全输入证明，不重复未解的尾预算与前缀比较；先审计旧PROP/GEOM/TAIL及奇偶障碍，若无法得到新的独立机制则回R.2.5.8或R.2.5.4。

### R.2.5.8.5.4.1 — 当前活跃节点

**父节点** R.2.5.8.5.4。固定一个素数端点，将另一端的每个合数唯一分配给最先删除它的素因子。目标是在不输入最终素数对数量的条件下，比较线性筛的前缀下界和合数计数的逐点上界。检查短位移和同余类是否能排除单个异常值。若只能处理几乎所有位移，保留逐点目标，不将平均外推至中心。

**结果与返回条件** 见 ROUGHSHIFT §2–6。JOINTRES 说明典型类不提供独立放大。STAGED 把充分目标放宽至 C_N ≤ 1.275 Z_N。SECTORS 将另一截止下的问题缩至二、三因子合数。PARITYBLOCK 排除了只靠指定单端分布和分层上界的推理。PARITYOPT 将独立的带符号和目标提高到 0.3697 D_N。UNITARY 证明可在 o(D_N) 误差内改用单位 Möbius 符号。UNITARYNO 证明现有逐点四分解与粗数支持完全不相交。UNITARYAUDIT 说明 0.36 不是有限组合恒等式。CHENSLOPE 与 CHENSECTOR2 排除线性斜率及第二交换区域改进。CHENTRUNC 以非线性截断消去高因子层，但显式剥离隐藏的 $-G_N$ 后，独立目标在全部有限样本中远高于阈值，故不作为独立上界主线。CHENTRUNCAUDIT 修正其独立量分解：必须保留半权层 $E_{1,N}/2$；旧实验直接计算完整量，数值结论不变。CHENTRUNCPARAM 进一步证明在权族 $(1,t,0)$ 中保持正筛主项要求 $t>0.4481564$，故调低半权系数最多约 10.4%，不能消去该层。CHENTRUNCAUDIT2 证明固定 $N$ 的统一参数优化只有端点；即便用主项上包络和扩大参数区间，全部有限样本仍失败。CHENSECTORWEIGHT 允许按中等因子指数分扇区，证明局部主项收益核处处为正，故任何扇区降权都必须支付主项代价。CHENSECTORBUDGET 将核下界量化为 $j-4v>12$，正主项只允许总降权积分小于 $0.030829$。CHENSECTORAUDIT 进一步允许每个 $N$ 自选最优小扇区、免除主项损失并使用主项上包络，但高尺度有限样本仍全部失败。CHEN4LAYERS 将交换端点严格压缩为 $V_2-V_3+V_4-V_5$，当前独立目标等价于四层不等式；低阶矩方法必须显式处理 $V_5$。CHENV5GEOM 证明五因子单端集合有 $\gg N/\log N$ 个，故不能靠指数区域狭窄把 $V_5$ 视为 $o(D_N)$。CHENV5LEVEL 进一步定位直接 Buchstab 法的水平缺口：平衡区第三个因子要求模数约 $N^{3/5}$，超过当前 $\theta<1/2$。CHENV5LIT 排除直接套用最终素数分布主定理，但其以单素数变量长度否定一般卷积工具的理由已修正。CHENV5TYPEII 将 dyadic $P_3$ 块写成 Maynard Proposition 5.1 型双线性系数，并覆盖最小因子指数 $[1/10,1/3]$。CHENV5FACT 证明自然平衡三素因子模权违反良好可因子化的支持必要条件；同时，增长余类一致水平 $153/256$ 仍比 $3/5$ 少 $3/1280$。CHENV5GAP 与 CHENV5GAPBOUND 已将最后平衡缺口压到 $7.421\cdot10^{-8}D_N$。CHENV5CORE 进一步绕过整体良好可因子化要求：固定 dyadic 自然三卷积在 $x_i\le9/50,\rho\in[9/50,1/5]$ 的正体积核心满足 Lichtman 底层条件；显式点 $(9/50,9/50,9/50,23/100,23/100;\rho=1/4)$ 则排除同一直接分组覆盖全部主体。下一步是完整分割可行域并为剩余块设计 switching。 

**本轮续接（CHENV5COVER）**：全部 27 种直接分组可行必有
$1/6<\rho<1/4$；加权 QMC 覆盖主体约 $20.36\%$，但该百分比不是计数
定理。下一步是在中间窗口作严格多面体分割，并对两个完整外带
$[8/87,1/6]\cup[1/4,1/3)$ 设计 switching。

**本轮续接（CHENV5REDUCE）**：27 种分配严格等价于三个支配候选；
$(1/6,1/4)$ 已由必要窗口升级为五因子主体可行支撑的精确 $\rho$ 投影。
下一步只需积分三个有理多面体；两个外带继续转入 switching。

**本轮续接（CHENV5POLY2）**：第三候选由统一不等式严格排除，直接
适用域只剩两个显式线性多面体；两个有理正余量点证明二者都不可删除。
下一步分别作严格积分、dyadic 求和与逐偶数余项控制。

**本轮续接（CHENV5FIBER）**：固定前三因子后，两个多面体的可行
$\rho$ 精确化为至多三个区间，并用 $\operatorname{Li}_2$ 原函数解析消元；
自然积分由五维降至四维。下一步构造四维有向区间界并隔离边界层。

**本轮续接（CHENV5GLOBAL）**：重新审计发现平方根以下上筛可直接用于
完整五因子权，无需先完成超平方根多面体覆盖；已得逐偶数独立界
$V_5<0.019021D_N$。五因子层已受控，下一步主攻 $V_3$ 或偶数层联合下界。

**本轮续接（CHENODDGLOBAL）**：认证实际筛函数常数后，完整五因子界
改进为 $V_5<0.005343D_N$；完整三因子粗筛界为 $V_3<4.1767D_N$，仍不足
以闭合四层目标。下一步对 $V_3$ 保留 $q/r$ 的两素因子结构作 switching。

**本轮续接（CHENV3SWITCH1）**：利用 $V_3\le V$ 改进逐偶数界为
$V_3<2.163614D_N$；抽出 $q$ 最小因子后的一维 switching 在低 $\rho$
逐纤维更差、高 $\rho$ 无筛水平，路线关闭。下一步需真正双线性 switching。

**本轮续接（CHENV3SWITCHLIT）**：现有 weighted switching 文献要求切换后
序列另有 A4 分布和 A5 主项比较；当前两个 $P_3$ 边缘水平不推出这些条件。
直接套用会循环论证，下一步须新证固定 $r$ 块的双线性色散或转向偶数层。

**本轮续接（CHENEVENSUB）**：交换总量有逐偶数下界 $V>1.4996D_N$，
但素数端点层上界 $B<2.163614D_N$ 已耗尽全部余量；由
$V-B-V_3-V_5$ 直接下界偶数层失败。需奇偶偏向权或新双端相关输入。

**本轮续接（CHENCOMBINED）**：不再单独下界偶数层，而由精确分层将其
消去，得到联合充分目标
$2E_{0,N}+E_{1,N}+B+2V_3\le2.2088D_N$，预算余量为
$0.000114D_N$。该联合上界尚未证明；若拆项估计，单独 $V_3$ 常数至少
需从 $2.163614$ 降至 $1.1044$，故下一步应直接估计联合量或取得双端相关节省。

**本轮续接（CHENCOMBINEDAUDIT）**：联合目标的有限审计在
$[10^6,10^7]$ 的固定种子 500 个样本上无一通过；最小值
$2.408133D_N$ 中 $2E_0+E_1$ 已占 $2.184791D_N$。这不是渐近反例，但
否定了“只需继续压低 $V_3$”的经验依据；下一步须改造半素数层系数或
恢复带符号抵消，而非分别上界四个非负层。

**本轮续接（CHENSEMIHL）**：在明确的平均二线性 Hardy--Littlewood
假设下，$2E_0+E_1\sim\log(79/4)D_N>2.9828D_N$，尚未加入非负的
$B+2V_3$ 就已超过 $2.2088D_N$ 预算。该结论是条件性的，但与有限数据
共同关闭了“分别上界四个非负层”作为主线；返回权设计层，要求保留
半素数层与偶数因子层之间的符号抵消。

**本轮续接（CHENFAMILYHL）**：一般参数满足
$Q_t=E_0+tE_1+tB+2tV_3+2tV_5-tV$。在 (HL2) 下，即使用 $K(t)$ 的
乐观上包络，全部 $0\le t\le1/2$ 的半素数主项仍超过可用预算；最有利的
$t=1/2$ 尚差 $0.377178D_N$。统一截断系数路线条件性关闭，下一步只保留
signed switching 或返回父节点。

**本轮续接（CHENSHIFTLIT）**：Hughes 2026 已无条件证明固定移位素数上
的 Möbius/Liouville 抵消，但当前截距 $N$ 与尺度同阶增长，且所需粗数
截止为固定幂，超出其 $x^{o(1)}$ 范围；平均移位定理又不能覆盖每个偶数。
Wang--Zhu--Song 的二次 Chen 权则提供了绕过统一 $t$ 障碍的扇区非线性
模板，但其 prime+$P_2$ 结论未提供当前 switched $P_3$--$P_3$ 的 A4/A5。
可检验的新目标是把 determinant Type II 比较扩展到 $|\nu|\asymp x$、
双端多项式粗数支持及三卷积系数，或把二次占用权嵌入当前带符号中央窗。

**本轮续接（CHENQUADSUPPORT）**：二次权的新增项
$\binom{v_2(q)}2$ 在中央窗全部半素数上逐点为零，因为两个标记因子的
乘积至多 $N^{25/64}=o(N)$。故它不能直接改变 $E_0,E_1$ 主常数；其
prime+$P_2$ 改进来自三因子以上校正层。下一权设计必须在占用数 $0$ 或
$1$ 时已非零，或保留双端符号抵消。

**本轮续接（CHENCROSSLEVEL）**：一般双标记带若上端点和 $<1$，就在
中央半素数上恒为零；要命中 $E_0,E_1$ 必须耦合近互补指数带。但把这种
cross term 直接展开为 $1_{rs\mid q}$ 时，半素数上 $rs=q\asymp N$，
要求 level $1$，远超当前 $3/5$。下一步必须保留 $r,s$ 为独立变量做
determinant/signed switching，不能继续 product-modulus 上筛。

**本轮续接（CHENQUADFORMAL）**：公开 Lean 库严格验证了常数组合、
占用代数和“三项解析估计推出 prime+$P_2$”的终局，但存在性定理显式
接收 `RefinedAnalyticBounds`，其 signed-weight 字段又依赖十一项渐近
估计。完整无条件 Lean 证明仍由仓库标为开放。故这些证书可复用为接口，
不能替代当前缺失的 switched $P_3$--$P_3$ 分布证明。

**本轮续接（CHENFULLQUAD）**：继续展开 `MarkedCounts.lean` 后，除先前
审计的 $B^2$ 项外，$A^2,B\times A,C\times A$ 的乘积指数上界也都小于
$1$；四项统一最大仅为 $25/64$。因此公开权中的全部二次 pair marks 在
中央 $P_2$ 层逐点为零，二次收益严格位于 $\Omega\ge3$ 的校正层。主线
不能再把其中任何一项当作 $E_0,E_1$ 的直接负权；下一可行入口仍是在线性
占用层保留符号，或证明双变量 determinant switching。

**本轮续接（CHENP2COLLAPSE）**：进一步使用 `Weight.lean` 的完整点权公式。
中央平方自由 $P_2$ 不可能含两个小于 $N^{29/100}$ 的因子，故四短带总占用
至多为一；全部二次项消失且指标项线性化，精确得到
$W=7-5a-4b-3c-2d\in\{2,3,4,5,7\}$。所以原权在关键半素数层严格为正，
不能作为当前 $E_0,E_1$ 的负抵消项。下一步若继续权设计，必须修改常数/
线性响应并重新证明主项与高秩校正；否则转入双变量 determinant switching。

**本轮续接（CHENZEROCOLLIDE）**：常数/线性重设计也遇到信息论障碍。
Nagura 的 $(x,6x/5)$ 素数定理给出逐偶数显式构造：对每个偶数
$N\ge2502$，中央窗同时含一个素数和一个平方自由半素数，而两者全部素因子
都超过 $N^{29/100}$，故四短带占用同为零。于是任何仅依赖这四个占用数的
函数——即使非线性且依赖 $N$——都不能逐点分离 prime 与 $P_2$。主线停止
在固定短带上调系数，转向真正双端/双变量信息；实际 $N-p$ 素数约束仍是
未解的二点关联，不能从本构造偷渡。

**本轮续接（CHENCUTOFFSHARP）**：零占用碰撞不依赖 $29/100$ 的特定选择。
对任意固定 $\theta<1/2$，Nagura 构造中的两个半素因子均为
$\asymp N^{1/2}$，最终超过 $N^\theta$，故中央 prime 与 $P_2$ 的完整亚
平方根因子 profile 同为空。$\theta=1/2$ 则由最小素因子不超过平方根而
恰能分离所有中央合数，但这已经等价于读取目标素性。主线据此停止扩充
单端小因子带，转向不逐点解码素性的双变量平均抵消。

## 6. 当前路径与证明依赖

当前路径（breadcrumb）：

R → R.2 → R.2.5 → R.2.5.8 → R.2.5.8.5 → R.2.5.8.5.4 → **R.2.5.8.5.4.1**

父节点返回顺序：

1. R.2.5.8.5.4：饱和系统的独立结构机制。
2. R.2.5.8.5：指数惩罚重设计（含暂缓固定谷底预算）。
3. R.2.5.8：其他指数振子研究方法。
4. R.2.5：有限区间傅里叶分析。
5. R.2：振子覆盖。
6. R：重新评估一级方向。

关键数学依赖（不同于树层级）：

- R.2.1 使用 R.1.2 的中点变换。
- R.2.2 与 R.2.5.1 使用 R.2.1；完整周期结论不能直接推导有限区间结论。
- R.2.5.4.2 使用 R.2.5.4.1；R.2.5.4.3 使用对称性及分圆多项式，并非由能量数值唯一确定。
- R.2.5.4.4.3 使用 R.2.5.4.4.2 的删除上界及简单累计不等式，不依赖能量阈值普遍成立。
- R.2.5.4.4.4.3 需要 .1 与 .2 同时成立且参数相容（AND）。
- R.2.5.4.4.4.2.3 交叉连接 R.2.4.1：前缀预算在 y=h 时 C-B=P-S+e；不能将其当作绕过奇偶性的独立路线。
- R.2.5.4.4.5.1 使用 R.2.1 的纯周期掩码；与 R.2.5.4.3 的全灭指纹交叉等价。
- R.2.5.4.4.5.2 使用 CRT；.5.3 是有限证据，.5.4 需要独立迁移证明，不由 .5.2 或 .5.3 自动推出。
- 若 .4.4.4 的目标最终成立，可沿 R.2.5.4.4 → R.2.5.4 → R.2.5 → R.2 回报非空结论；对 R 的最终关闭仍须检查全输入范围。该路径不要求 R.1.3 或已搁置、已否定的兄弟方法成立。

## 7. 强制更新流程

| 事件 | 操作 |
|---|---|
| 开始/恢复研究 | 读取研究树与当前节点证据，重申根目标和当前路径。 |
| 进入新分支 | 先分配稳定子 ID，登记父目标、动机、数学目标、预期贡献、成功及退出条件。 |
| 得到证明 | 记录精确命题、全部假设、证明文档及 commit；仅修改该命题对应的状态。 |
| 完成实验 | 记录范围、参数选择方式、复现方法、反例及限制；标为 EXPERIMENT 而非普遍证明。 |
| 发现反例 | 保留旧节点和具体被否定命题；明确反例是否影响其他节点。 |
| 遇到障碍或停滞 | 记录障碍，判断是否仍有对父目标的预期贡献；无明确推进时返回父节点。 |
| 完成子节点 | 检查是否真正满足父节点的成功条件，以及尚缺哪些证明依赖。 |
| 研究结果提交 | 同步更新本树、当前焦点、证据链接和变更日志；同批次提交或紧随其后。 |
| 汇报进展 | 至少给出节点 ID、父目标、成果/失败、是否推动父目标、下一步和 commit。 |

新增节点标准模板：

```text
ID:
Parent:
Title:
Status:
Motivation:
Objective (including assumptions and domain):
Contribution to parent:
Proof dependencies (AND/OR where relevant):
Evidence / references / commits:
Blocker:
Success criteria:
Exit / return criteria:
Next action:
Last updated:
```

**科研纪律：** 完成子节点不等于完成父节点。即使所有已登记子节点都完成，也必须验证它们的逻辑组合足以证明父节点。纯等价重写、有限验证、启发式和条件性引理不能自动升级为普遍结论。

## 8. 变更日志

| 日期 | 版本 | 变更 |
|---|---|---|
| 2026-11-29 | v1.0 | 用户确认严格层级编码；建立 R 至 R.2.5.4.4.4.3 的稳定节点；当前焦点 R.2.5.4.4.4；登记 MID/PAR/COL/TAIL 证据、反例、返回机制和研究维护规则。历史研究路线待后续审计补充。 |
| 2026-11-29 | v1.1 | 登记 .4.4.4.1 的三个子节点，提交 PREFIX（27f3227）；明确标准 CRT 与 DHR 下界方法的适用尺度、实验反例及立方根障碍；暂缓直接前缀下界路线，返回父节点 .4.4.4，下一步评估 .2。 |
| 2026-11-29 | v1.2 | 登记 .4.4.4.2 的三个子节点与 BUDGET（2ef9cf9）；证明固定阈值失效、增长阈值数量级上界、PP/SS 精确联系；暂缓直接预算比较，返回 .4.4。 |
| 2026-11-29 | v1.3 | 新增 .4.4.5 平方差几何分支与四个子节点；GEOM（06ad3d0）；精确无限周期gcd与有限实验分开登记；当前焦点 .5.4，保留短区间反例与返回条件。 |
| 2026-11-29 | v1.4 | 新增 .5.4 的三个子节点与 TRANSFER（986408b）；证明受限有限gcd迁移、完成442例抽样，记录标准筛法边界和终态见证依赖；返回 .5。 |
| 2026-11-29 | v1.5 | 新增 .4.4.5.5 局部修复与三个子节点、REPAIR（78185ca）；证明固定半径反例及平方半径修复蕴含孪生素数；暂缓直接构造，返回 R.2.5.4。 |
| 2026-11-29 | v1.6 | 新增跨偶数共同端点传递分支 .5 和三个子节点、CROSS（7b5f97d）；证明模3障碍与固定间隔素数对蕴含，完成9951组有限审计；暂缓共同端点传递，返回 .4，评估反例传播；记录用户授权自主技术决策及简洁汇报约定。 |
| 2026-11-29 | v1.7 | 新增反例传播 .6 及三个子节点、PROP（1f7970e）；证明固定截止周期性不足、稀疏删减反模型及密度一覆盖相容性；不宣称反模型保留幂次例外集上界；暂缓逐层路线，返回 R.2.5。 |
| 2026-11-29 | v1.8 | 新增全局频谱轨道审计 .5.5 及两个子节点、ORBIT（603d773）；证明谱置换不变量，构造同无序频谱但窗口非空性不同的反例；返回 R.2.5，保留带频率位置的分析。夜间定时研究以最新树为准。 |
| 2026-11-29 | v1.9 | 新增 .5.6 分母分组及两个子节点、DENOM（ae109e9）；证明低分母一致误差界，实际窗口反例否定尾项固定符号；暂缓 R.2.5，返回 R.2。 |

| 2026-11-30 | v1.10 | 登记 R.2.6，审计低阶联合余数信息是否足以推出共同幸存。 |
| 2026-11-30 | v1.11 | JOINT（9150194）：低阶联合余数边缘精确反模型及增长阶数定理；暂缓 R.2.6 和 R.2，返回根 R，下一轮审计历史二点关联。 |
| 2026-11-30 | v1.12 | 审计历史有效摘要，登记 R.3 与 R.3.1；同谱异和集反例（027c35d），下一步评估相位敏感三点关联。 |

| 2026-11-30 | v1.13 | 登记 R.3.2 三点关联与双谱审计。 |

| 2026-11-30 | v1.14 | 双谱审计（364ae4a）：精确重构与高阶全局误差反模型，暂缓 R.3.2，返回 R.3，转向乘法恒等式的算术约束。 |
| 2026-11-30 | v1.15 | R.3.3 截断尾项审计（ab1f986）：证明负部绝对质量下界，否定逐项非负，保留有符号双线性路线。 |
| 2026-11-30 | v1.16 | R.3.4 有符号尾项平均抵消（e2b60c3）；定量PNT给出平均界，单点仍缺；暂缓R.3并返回根。 |
| 2026-11-30 | v1.17 | 新增 R.4 与 R.4.1；严格概率构造证明最大差集及恰缺一点的和集与素数级稀疏度相容（470871d）；暂缓通用扩张证书，保留真实算术结构方向。 |
| 2026-11-30 | v1.18 | R.4.2（19bf784）：证明缺失单点与极小非零傅里叶系数及 U² 相容；暂缓 R.4，返回根 R。 |
| 2026-12-02 | v1.19 | 用户重启 R.2.5，新增 .7 光滑三角多项式振子、.7.1–.7.3；SMOOTH；保留旧路线障碍，仅确认精确建模及局部频谱，未证明全截止正性。 |
| 2026-12-02 | v1.20 | 新增 .7.3.1–.7.3.4、ENERGY（893341b）；证明Dirichlet-Poincaré充分条件和完整周期一致能量界；997例浮点验算，整体判据有失败，局部扫描通过；继续局部独立证明，不宣称全截止非空。 |
| 2026-12-02 | v1.21 | 新增 .7.3.5 及五子节点、CURV（c9a69e1）；证明分圆域导数非抵消、严格对数凹性与位移曲率加法证书，完成997例数值审计；转向独立有限区间最小值界，保留并行能量路线。 |
| 2026-12-02 | v1.22 | POLES（1a32bae）：极点求和精确分解、大振子非局部一致界、固定位移平均值障碍、百万样本审计；新增 .5.5.1–.5.5.5，当前焦点为独立低曲率位置选择。中心重数未解决。 |
| 2026-12-02 | v1.23 | MINCRT（41edbc6）：证明完整周期最小值可分离恒等式及统一上界0.917；精确反例否定最大前缀逐振子最优策略，9997例验算；新增 .5.5.5.1–.5.5.5.5，转向整体超额预算，保留有限迁移障碍。 |
| 2026-12-02 | v1.24 | ADAPT（6b1544f）：精确反例否定统一0.083预算，自适应位移全振子残差<1/4及重数恢复定理，997例审计；暂缓直接曲率预算链，返回 .7.3 并重启 .7.3.4。 |
| 2026-12-02 | v1.25 | EXPOSC（8bd2c09）：用户提出光滑非负指数惩罚；新建独立Git分支gb/smooth-exponential-oscillators，新增R.2.5.8及四子节点，记录Fejér核、精确加法目标及N=100示例；保留原三角振子路线。 |
| 2026-12-02 | v1.26 | ROUND（1f97288）：加法频谱、连续阈值1取整定理及旧曲率精确关系，997例位移验算；整体均值路线不足，转向独立低能量子水平集存在性。 |
| 2026-12-02 | v1.27 | SUBLEVEL（1258ffb）：证明sinc²精确插值、低能量单谷底结构及面积曲率双边界，997例及至百万输入数值审计；面积下界依赖合法点数，转向独立谱下界。 |
| 2026-12-02 | v1.28 | POLYFILTER（150d17d）：多项式Rayleigh证书、真实区间固定次数渐近障碍及所有固定次数标量下逼近的求积推论；997例数值审计，转向增长阶或空间依赖证书，不宣称非空性已证。 |
| 2026-12-02 | v1.29 | INTFILTER（34e1cfe）：精确容斥滤波、997例整数审计及条件性Chebyshev次数上界；暂缓标量滤波，用户确认空间谱矩阵新方向。 |
| 2026-12-02 | v1.30 | SPATIAL（4e15775）：精确矩阵、PSD累加、低带宽及小素数单体谐波有限区间障碍；三组数值审计。转向多振子联合频率。 |
| 2026-12-02 | v1.31 | JOINTFREQ（5ca1eff）：CRT联合频率分块、坐标投影能量下界、固定及缓慢增长阶前缀障碍；有限矩阵验算，转向全截止大振子耦合。 |
| 2026-12-02 | v1.32 | NEARFREQ（87d520c）：二频公式、模6统一Gram界、大素数首谐波平坦性与全截止首谐波障碍；近频及Gram数值审计，转向高次谐波共振。 |
| 2026-12-02 | v1.33 | HIGHRES（6281b49）：CRT差频构造、稳定降能渐近式、有限收缩簇障碍及共振审计；转向全截止分布式整数谱空间。 |
| 2026-12-02 | v1.34 | INTSPEC（b34b8bf）：整数谱矩阵、六例精确证书及N=50000正定反例；暂缓已测试空间谱路线，返回指数振子设计层。 |
| 2026-12-02 | v1.35 | SATDES（b5a281d）：记录用户确认的饱和惩罚及固定谷底设计，开启独立面积/幸存不变量研究。 |
| 2026-12-02 | v1.36 | SATPHASE（1c27856）：固定面积、局部泛函局限、匹配密度反模型、非局部轨道条件及7884层相位裕度审计；转向真实相位和区间的耦合。 |
| 2026-12-02 | v1.37 | RIGID（087759a）：真实相位乘积刚性、早期前缀单射、同截止大素数分离与受限前向平移幸存；精确相位枚举，转向全灭同步因子结构。 |
| 2026-12-02 | v1.38 | TERMFACTOR（d3e57dd）：末端精确因子删除、素数平方壳单删除、窄尾容量及壳内密度一冗余；整数审计，转向单点风险与独立前缀下界。 |
| 2026-12-02 | v1.39 | TRIBUDGET（839066e）：三角因子域、Brun–Titchmarsh壳内冗余宽度改进、40组域审计；单点等价边界，暂缓直接末端预算比较，返回饱和设计层。 |

| 2026-12-12 | v1.40 | 开启 .5.4.1，检验合数删除量的逐点上界和真实位移下的传播。 |
| 2026-12-12 | v1.41 | ROUGHSHIFT 记录合数端点下的必要超额、短位移、指定端点传递障碍与复算。单个偶数的上界仍未证明。 |
| 2026-12-12 | v1.42 | JOINTRES 证明典型联合余数类复现整体比值，定义分段筛选检验。 |
| 2026-12-12 | v1.43 | STAGED 用两次 Buchstab 分解及大余数定理收紧候选总量界。新增有理数区间复算。完整猜想仍为 OPEN。 |
| 2026-12-12 | v1.44 | SECTORS 用乘法大筛和交换筛选给出合数分层上界。中心表示仍为 OPEN。 |
| 2026-12-12 | v1.45 | PARITYBLOCK 构造固定集合，在稀疏无穷目标上保留指定余数估计和合数分层界，同时中心允许全空。 |
| 2026-12-12 | v1.46 | PARITYBOUND 用 Chen 权与交换筛选推导带符号和的充分阈值，普遍上界仍为 OPEN。 |
| 2026-12-12 | v1.47 | PARITYOPT 取 b=8/87，把认证的带符号充分阈值由 0.369 提高到 0.3697；普遍上界仍为 OPEN。 |
| 2026-12-12 | v1.48 | UNITARY 证明粗数支持上的 Liouville 符号可逐点转移为单位 Möbius 符号，误差为 o(D_N)；支持受限上界仍为 OPEN。 |
| 2026-12-12 | v1.49 | UNITARYNO 严格排除直接移植单位 Möbius 逐点四分解：构造族全部含固定小因子，100% 落在当前粗数支持之外。 |
| 2026-12-12 | v1.50 | UNITARYAUDIT 精确计算带符号和：0.36 阈值在小范围有反例，固定样本中归一化极值随尺度下降；只登记为有限实验。 |
| 2026-12-12 | v1.51 | CHENSLOPE 证明当前单交换区域下线性权重斜率 $1/2$ 已唯一最优，排除只调斜率的常数改进。 |
| 2026-12-12 | v1.52 | CHENSECTOR2 加入 $a(q)=2$ 三因子交换区域，证明其筛罚项使降低斜率严格变差。 |
| 2026-12-12 | v1.53 | CHENTRUNC 证明非线性截断保留充分常数；同时揭示消去隐藏 $-G_N$ 后的独立目标在有限数据上不可行。 |
| 2026-12-12 | v1.54 | CHENTRUNCAUDIT 修正独立量分解遗漏的 $E_{1,N}/2$，并确认原实验数值计算的是完整量。 |
| 2026-12-12 | v1.55 | CHENTRUNCPARAM 对截断权族作双向有理认证：保持正主项要求半权系数至少约 0.4482。 |
| 2026-12-13 | v1.56 | CHENTRUNCAUDIT2 证明固定目标的参数优化只需检查端点；乐观放宽下跨尺度有限样本仍无成功参数。 |
| 2026-12-13 | v1.57 | CHENSECTORWEIGHT 推导分扇区主项泛函并证明局部收益核处处为正：任何扇区降权都严格损失主项。 |
| 2026-12-13 | v1.58 | CHENSECTORBUDGET 证明局部核统一大于 12，并把保持正主项的总降权预算压到 0.030829。 |
| 2026-12-13 | v1.59 | CHENSECTORAUDIT 在依赖 $N$ 的乐观扇区放宽下复算：高尺度样本仍无成功参数，固定扇区路线缺乏数据支持。 |
| 2026-12-13 | v1.60 | CHEN4LAYERS 将交换端点奇偶和精确归约为 $V_2-V_3+V_4-V_5$，并写出不含 $G_N$ 的等价四层目标。 |
| 2026-12-13 | v1.61 | CHENV5GEOM 证明五因子端点的指数区域具有固定体积且单端计数为 $\gg N/\log N$，排除纯几何的 $o(D_N)$ 处理。 |
| 2026-12-13 | v1.62 | CHENV5LEVEL 定位五因子层的精确水平缺口：第三个因子需 $N^{3/5}$ 模数，而现有输入止于平方根以下。 |
| 2026-12-13 | v1.63 | CHENV5LIT 审计现有 $3/5$、$66/107$ 定理的假设，排除将素数分布结果直接移植到受限三素因子序列。 |
| 2026-12-13 | v1.64 | CHENV5TYPEII 修正上一轮过强结论：一般 Type II 卷积命题覆盖 $r\ge N^{1/10}$ 的系数形状；剩余障碍定位为模权 factorization、增长余类一致性及宽 $7/870$ 的小因子带。 |
| 2026-12-13 | v1.65 | CHENV5FACT 证明自然平衡三素因子模权并非良好可因子化，并量化增长余类一致水平距 $3/5$ 尚差 $3/1280$；直接套用现成超平方根定理的路线关闭。 |
| 2026-12-13 | v1.66 | CHENV5GAP 精确计算最后 $3/1280$ 水平缺口：五因子指数被压入宽 $1/128$ 平衡壳，体积比例 $2187/2^{29}$，自然对数权积分比例严格小于 $4.075021\cdot10^{-6}$。 |
| 2026-12-13 | v1.67 | CHENV5GAPBOUND 将平衡壳几何转成相关端点上界：对每个充分大偶数，$V_5^{\rm gap}<7.421\cdot10^{-8}D_N$，独立于 Goldbach 对存在性。 |
| 2026-12-13 | v1.68 | CHENV5CORE 将自然三素因子 dyadic 块直接代入 Lichtman 底层卷积条件：证明一个正体积可用核心，并给出主体内所有直接分组均失败的显式反例。 |
| 2026-12-13 | v1.69 | CHENV5COVER 枚举全部 27 种自然分组，证明直接底层卷积机制必限于 $1/6<\rho<1/4$；QMC 加权覆盖约 $20.36\%$，将 switching 必须处理的两个完整外带精确定位。 |
| 2026-12-13 | v1.70 | CHENV5REDUCE 将 27 种直接分配无损归约为三个支配候选，并证明 $(1/6,1/4)$ 不仅必要而且是五因子主体可行支撑的精确 $\rho$ 投影。 |
| 2026-12-13 | v1.71 | CHENV5POLY2 严格排除同入 $b$ 的第三候选，将全部直接可行域化为两个显式线性多面体；两个有理正余量见证证明两种排列均不可删除。 |
| 2026-12-13 | v1.72 | CHENV5FIBER 沿 $\rho$ 精确消去两个多面体并解析积分三因子权，将直接覆盖常数的计算从五维降为四维；有限 QMC 更新为 $0.203583355\pm2.14\cdot10^{-6}$。 |
| 2026-12-13 | v1.73 | CHENV5GLOBAL 发现缺口上筛可直接用于完整五因子权，证明逐偶数独立界 $V_5<0.019021D_N$；五因子层不再需要超平方根覆盖即可控制。 |
| 2026-12-13 | v1.74 | CHENODDGLOBAL 认证 $s=87/16$ 处精确线性筛上函数，改进 $V_5<0.005343D_N$，并得 $V_3<4.1767D_N$；主攻点转为保留双端少因子结构的 switching。 |
| 2026-12-13 | v1.75 | CHENV3SWITCH1 由交换集合总上界改进 $V_3<2.163614D_N$，并定量关闭抽出最小因子后再作一维线性筛的朴素 switching。 |
| 2026-12-13 | v1.76 | CHENV3SWITCHLIT 核对 weighted switching 的 A1--A5：现有边缘分布只对应 A1，当前切换后 $P_3$ 序列的 A4/A5 未证，直接引用会循环论证。 |
| 2026-12-13 | v1.77 | CHENEVENSUB 证明交换总量正下界 $V>1.4996D_N$，并量化素数层上界已耗尽余量，关闭用总量减去坏层直接获得 $V_2+V_4$ 下界的路线。 |
| 2026-12-13 | v1.78 | CHENCOMBINED 精确消去偶数层，将剩余证明压成联合上界 $2E_0+E_1+B+2V_3\le2.2088D_N$；预算余量 $0.000114D_N$。 |
| 2026-12-13 | v1.79 | CHENCOMBINEDAUDIT 精确复算联合目标；最高尺度 500 个固定样本全部失败，且主要质量来自 $2E_0+E_1$，故停止把单独改进 $V_3$ 作为下一主攻。 |
| 2026-12-14 | v1.80 | CHENSEMIHL 在显式 (HL2) 假设下算得 $2E_0+E_1\sim\log(79/4)D_N>2.9828D_N$，条件性关闭联合非负逐层上界，主线返回保留符号抵消的权设计。 |
| 2026-12-14 | v1.81 | CHENFAMILYHL 将半素数主常数障碍推广到全部统一截断参数 $0\le t\le1/2$；最乐观端点仍缺 $0.377178D_N$，停止优化统一 $t$。 |
| 2026-12-14 | v1.82 | CHENSHIFTLIT 审计 2026 固定移位素数结果及二次 Chen 权：前者量词/cutoff 不足，后者绕过统一 $t$ 但仍止于 prime+$P_2$；定位 determinant 与二次扇区权的严格扩展目标。 |
| 2026-12-14 | v1.83 | CHENQUADSUPPORT 证明二次 Chen 新增项在中央窗的 $E_0,E_1$ 半素数层恒为零；原样移植不能修复半素数主常数障碍。 |
| 2026-12-14 | v1.84 | CHENCROSSLEVEL 推广支撑障碍：可直接筛的短乘积二次项碰不到半素数，真正命中的互补跨带项直接作模数则需要 level $1$；主攻转为双变量 determinant switching。 |
| 2026-12-14 | v1.85 | CHENQUADFORMAL 审计二次 Chen 权 Lean 库：形式化终局显式假设三项解析界，signed-weight 再假设十一项渐近估计；完整无条件形式化仍开放。 |
| 2026-12-14 | v1.86 | CHENFULLQUAD 完整审计 $A^2,B\times A,C\times A,B^2$ 四个 pair marks：最大乘积指数仅 $25/64$，故全部在中央半素数层逐点为零；二次收益只能来自 $\Omega\ge3$ 校正层。 |
| 2026-12-14 | v1.87 | CHENP2COLLAPSE 证明公开二次 Chen 权在中央平方自由 $P_2$ 上精确退化为 $W=7-5a-4b-3c-2d\in\{2,3,4,5,7\}$；原权无负半素数响应，直接移植路线关闭。 |
| 2026-12-14 | v1.88 | CHENZEROCOLLIDE 用 Nagura 短素数区间逐偶数构造同为零短带占用的中央素数与平方自由半素数；关闭固定四短带上任意点权重设计，转向双端/双变量信息。 |
| 2026-12-14 | v1.89 | CHENCUTOFFSHARP 将碰撞推广到全部固定 $\theta<1/2$ 的小因子 profile，并证明平方根截止是逐点素合分离的尖锐边界；停止扩充单端因子带。 |




