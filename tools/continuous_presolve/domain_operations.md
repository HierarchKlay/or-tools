# Domain 的类型和数值约定

`operations_research::Domain` 保存整数区间并或实数闭区间并。整数端点是精确的 `int64_t`，实数端点是 binary64，上下无穷分别表示无界。实区间中包含端点之间的所有数学实数。即使两个端点是相邻的浮点数，它们之间也有实数。

| 公共接口 | 语义与调用条件 |
| --- | --- |
| 整数构造函数、`AllValues`、`LowerOrEqual`、`GreaterOrEqual`、`FromValues`、`FromIntervals`、`FromFlatIntervals`、`FromFlatSpanOfIntervals`、`FromVectorIntervals` | 构造整数域，保留原整数精度。 |
| `FromRealIntervals`、`AllReals`、`RealIntervals`、`IsReal` | 创建、读取或识别实数域。实区间仅在重叠或共享端点时合并。 |
| `IsEmpty`、`IsFixed`、`HasTwoValues`、`Size`、`NumIntervals` | 两种类型均适用。`Size` 返回封顶的基数，含非退化实区间时为 INT64_MAX。`HasTwoValues()` 只表示恰有两个值，本身不能证明变量是合法 literal。 |
| `Contains`、`ContainsReal`、`IsIncludedIn`、`OverlapsWith` | 成员、包含和相交判断支持两类域。精确整数查询不会因为超过 2^53 而被舍入为另一个整数。 |
| `Min`、`Max`、`FixedValue`、`SmallestValue`、`ClosestValue`、`ValueAtOrBefore`、`ValueAtOrAfter`、`Distance` | 这些老接口的数值返回类型是 int64，只用于整数域。实数域使用 `RealMin`、`RealMax`、`RealFixedValue`、`ClosestRealValue`、`RealValueAtOrBefore` 和 `RealValueAtOrAfter`。`ClosestRealValue(0)` 给出距离零最近的点。 |
| `BoundsHull`、`RealRelaxation`、`IntegerProjection` | `BoundsHull` 返回包住非空域的实区间。`RealRelaxation` 将每段整数区间外包成实区间。`IntegerProjection` 精确求出当前域中的全部可表示 int64 值。 |
| `IntersectionWith`、`UnionWith`、`Negation`、`PartAroundZero` | 同种域的集合交、并、实域取负及含零区间提取均精确。两类混合取交返回整数域。混合并返回实数域。已包含在实区间内的整数无需枚举，其他整数各自形成一个单点。整数取负沿用 int64 范围约定。 |
| `TryUnionWith(domain, max_new_intervals)` | 求精确并集。若未覆盖的整数单点超过预算（默认 100），或其中有单点无法用 binary64 精确表示，则返回空 optional。同类域的并集不消耗该预算。如果接受外包，可以显式调用 `a.RealRelaxation().UnionWith(b.RealRelaxation())`。 |
| `Complement`、`TryComplement`、`ClosureOfComplement` | 整数补集可精确表示。除空集和全域外，闭实区间并的补集需要开端点，`TryComplement()` 返回空 optional。`ClosureOfComplement()` 显式返回补集的闭包。不能用这个闭包替代严格不等式。 |
| `AdditionWith`、`MultiplicationBy`、`ContinuousMultiplicationBy`、`InverseMultiplicationBy` | 实数参与时采用外向舍入。可以把一个单点域与变量域相加来表示平移。对含洞域逐段计算。`MultiplicationBy` 的可选 `exact` 结果在能证明精确时为真。 |
| `DivisionBy`、`DivisionBySuperset`、`SquareSuperset`、`QuadraticSuperset` | 整数除法保留截断语义，实数域使用实除法。区间除法排除零除数并区分负、正两侧。平方针对跨零区间保留零下界。一般二次式对子表达式做外包，允许结果比精确值域宽。 |
| `PositiveModuloBySuperset` | 对整数取余，要求两个操作数都是整数域。 |
| `RelaxIfTooComplex`、`SimplifyUsingImpliedDomain` | 降低区间片段数时分别保持上包络和给定蕴涵域上的等价性。后者依赖调用方已证明的 implied domain。 |
| `UniqueValueNotIn`、`UniqueRealValueNotIn` | 当前域选用整数返回或实数返回接口。仅当集合差恰有一个值时返回它。 |
| `Values`、`FlattenedIntervals`、`front`、`back`、下标、迭代器、`SumOfKMinValueInDomain` 和 `SumOfKMaxValueInDomain` | 整数枚举、整数区间视图和整数顺序统计。实区间通过 `RealIntervals()` 遍历边界。 |
| `ToString`、输出流、比较、排序、哈希 | 类型属于对象身份。空整数域和空实数域可相互包含，作为键时仍可区分。拷贝和移动保留类型。 |

例如，实数域中 `[1,1].InverseMultiplicationBy(3)` 返回包住 1/3 的相邻 binary64 端点。预处理用它收紧变量域时仍须保留 `3x=1`。如果把等式删除，区间内其他实数就会成为新解。

`ClosedRealInterval` 的算术原语供连续预处理共用。它们要求 IEEE-754 binary64、就近舍入、渐进下溢以及保留舍入余差的编译选项。批量调用这些原语前使用 `SupportsOutwardRounding()` 检查当前线程。公共混合预处理入口会执行这项检查。
