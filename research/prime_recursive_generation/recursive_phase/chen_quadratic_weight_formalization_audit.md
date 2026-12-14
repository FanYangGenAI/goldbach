# 二次 Chen 权形式化证明的依赖边界审计

**R.2.5.8.5.4.1.49 · 2026-12-14 · PROVED formalization audit**

CHENSHIFTLIT 登记了 Wang--Zhu--Song 预印本关于 Lean 4 验证的声明；
CHENQUADSUPPORT 与 CHENCROSSLEVEL 则证明其二次项不能原样命中当前
半素数层。本节点直接检查公开形式化仓库，区分“内核已证明的归约”与
“仍作为参数输入的解析估计”。

审计仓库：`WestriverOfJLU/goldbach-1745928`，默认分支 `main`。本次读取
的关键 blob 为：

- `README.md`: `c66dfc7cf840f9277317f34f597a586f228f1a99`；
- `Goldbach1745928/RefinedBound.lean`:
  `e55aad581cdef28a4cf39c4dcb74a8c9f602a987`；
- `Goldbach1745928/MarkedCounts.lean`:
  `e813d384ebce2dd8c49c5d68a294b0f760e0aeb9`；
- `Goldbach1745928/Audit.lean`:
  `bd70e8d5e3684d3ec1be93fc168d507fb7843625`。

## 1　存在性定理是显式条件命题

`RefinedBound.lean` 定义

```lean
structure RefinedAnalyticBounds (b : ℝ) : Prop where
  signedWeight : AsymptoticLower weightedNormalized refinedL
  highRankCorrection : AsymptoticUpper correctionNormalized (refinedK * refinedJ)
  excludedSemiprimes :
    AsymptoticUpper (excludedNormalizedAt b) (refinedK * Real.log (1 / b))
```

最终存在性定理的类型是

```lean
theorem representation_of_refinedAnalyticBounds
    (h : RefinedAnalyticBounds refinedExponent) :
    EventuallyEven fun N => ∃ p r q : ℕ, ...
```

因此 Lean 内核证明的是

$$
\boxed{
\texttt{RefinedAnalyticBounds}
\Longrightarrow\text{充分大偶数的 prime+}P_2\text{ 表示}.}                \tag{1}
$$

它没有在该定理中构造 `RefinedAnalyticBounds` 的无条件实例。

## 2　signed-weight 下界还分解为十一项解析假设

`MarkedCounts.lean` 对权的逐点代数展开、占用数和归一化恒等式给出了
Lean 证明；但把它升级为渐近下界时，引入结构
`MarkedAsymptoticBounds`，字段为 $S_1,\ldots,S_{10},S_{BB}$ 的十一条
`AsymptoticLower/Upper` 假设。定理

```lean
weightedLower_of_markedBounds
    (h : MarkedAsymptoticBounds) :
    AsymptoticLower weightedNormalized refinedL
```

只证明这些十一项估计按正确符号组合后推出 signed-weight 常数。常数的
有理比较、占用组合和归约均被核验，但十一项筛估计不是由该文件无条件
产生。

## 3　README 对覆盖范围的明确说明

仓库当前 README 明确写道：

1. 当前库证明从三条解析估计到两个定量界和存在性结论的归约；
2. 主定理仍把 `RefinedAnalyticBounds` 作为假设；
3. 完整无条件 Lean 证明仍开放；
4. individual sieve estimates、per-occupation upper bounds、超平方根
   distribution transfer 及 excluded-semiprime upper bound 仍未在 Lean
   中完成。

因此预印本中的“形式验证”应精确理解为：代数归约、若干有限几何/有理
证书及条件性终局已形式化；完整解析证明仍依赖手写论证和外部定理。

## 4　为什么干净的 `#print axioms` 不能消除此条件

`Audit.lean` 对 `representation_of_refinedAnalyticBounds` 执行
`#print axioms`。即使输出只含 Mathlib 的标准逻辑公理，也不表示
`RefinedAnalyticBounds` 已证，因为它是定理的显式参数，而不是全局
`axiom` 声明。Lean 完全可以无新增公理地证明 $A\Rightarrow B$；要得到
无条件 $B$，还必须另给闭合项 `h : A`。

所以本项目不能把“axiom audit 干净”解释为三项解析输入已经机器证明。
这是一条形式逻辑上的严格区分，不是对手写解析证明真假的判断。

## 5　对当前 Goldbach 路线的结论

该审计不反驳 Wang--Zhu--Song 预印本：其论文可能通过手写解析论证建立
上述结构的三个字段。严格结论仅是公开 Lean 库目前不能作为这些解析
字段的独立第二来源，也没有形式化 CHENV3SWITCHLIT 所缺的
switched $P_3$--$P_3$ A4/A5。

即使无条件接受 (1) 的前提，输出仍是 prime+$P_2$，不是强 Goldbach。
结合上一节点，当前可复用的形式化成果主要是：权的代数展开、有限常数
证书和“解析输入蕴含计数结论”的接口。下一步若移植二次权，必须自行
证明中央窗对应的 `MarkedAsymptoticBounds` 类输入，不能只调用现有
`representation_of_refinedAnalyticBounds`。

本轮没有证明新的合数端点上界，也没有证明强哥德巴赫猜想；新增结果是
对形式化覆盖边界及其逻辑量词的可复核审计。

仓库：[WestriverOfJLU/goldbach-1745928](https://github.com/WestriverOfJLU/goldbach-1745928)。
