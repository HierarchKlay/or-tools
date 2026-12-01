# CP 整数与连续变量建模及预处理

同一个 `CpModelProto`、变量索引和 C++ `Domain` 支持整数区间并与闭实区间并。预处理会返回仍包含原变量与约束的模型，也可以通过标准求解入口只运行预处理并取得收紧域。整数回归基准为 `b11de38f08fe25dbf7ecbecdaea900872b375e04`。

## 运行第一个模型

在仓库根目录配置 CMake，使用 C++20 编译器、CMake 3.25 以上和 Ninja。有外网的机器首次配置可使用下面的参数。离线环境可以对同名的 FetchContent 依赖预先指定本地源码目录。依赖版本以本分支的 CMake 文件为准。

```bash
cmake -S . -B build-real -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_DEPS=ON -DBUILD_TESTING=ON -DBUILD_MATH_OPT=ON \
  -DBUILD_SAMPLES=OFF -DBUILD_EXAMPLES=OFF -DBUILD_FLATZINC=OFF \
  -DUSE_COINOR=OFF -DUSE_SCIP=OFF -DUSE_HIGHS=OFF -DUSE_PDLP=OFF -DUSE_XPRESS=OFF
cmake --build build-real --parallel 3 --target continuous_presolve sat_continuous_presolve_test
build-real/bin/continuous_presolve < tools/continuous_presolve/mixed_max.textproto
ctest --test-dir build-real --output-on-failure -R '^cxx_sat_continuous_presolve_test$'
```

样例包含 `x + z = 2.5` 和 `peak = max(x,z)`。预期输出将连续变量 `x` 固定到 0.5、整数 `z` 固定到 2、连续变量 `peak` 固定到 2。CLI 从标准输入读取 textproto，成功写出残余模型并返回 0；输入无效或浮点运行模式不满足要求时返回 2；证明不可行返回 3。返回模型只表示尚未证伪。

在远程 CLion 新建 Debug CMake profile，沿用上面的依赖选项。选择 `continuous_presolve` 可执行目标，在 Run/Debug Configuration 的 **Redirect input from** 中选样例文件。在 `CpModelPresolver::Presolve`、`CpConstraintPresolver::PresolveOneConstraint` 或 `PropagateContinuousConstraint` 的函数体内设断点。也可以直接调试 `sat_continuous_presolve_test`，以 `--gtest_filter=ContinuousPresolveTest.MixedRowPropagatesBackToTheRealVariable` 选中单个测试。

## 建模与调用

以下 C++ 示例使用公共 builder 以及 `SolveWithParameters`。状态 `UNKNOWN` 表示预处理结束且尚未证明不可行，收紧后的变量仍按原编号返回。需要实际的残余约束、名称和元数据时，使用 `PresolveContinuousCpModel` 取得 `result.model`。

```cpp
using namespace operations_research;
using namespace operations_research::sat;

CpModelBuilder model;
const RealVar x = model.NewRealVar(0.0, 1.0).WithName("x");
const IntVar z = model.NewIntVar(Domain(0, 3)).WithName("z");
model.AddEquality(x + z, 2.5);
SatParameters params;
params.set_stop_after_presolve(true);
params.set_fill_tightened_domains_in_response(true);
const CpSolverResponse result = SolveWithParameters(model.Build(), params);
// result.tightened_variables(x.index()).real_domain().intervals() = [0.5, 0.5]
// result.tightened_variables(z.index()).domain() = [2, 2]
```

也可向 `sat_runner` 传入 `--params='stop_after_presolve:true fill_tightened_domains_in_response:true'`。常规搜索目前接受整数模型。实数线性行的系数和仿射偏移是 `int64`，实数 RHS 端点和浮点目标系数是 binary64。保留整数类型可精确表达超过 $2^{53}$ 的值。[统一 Domain 的完整运算约定](domain_operations.md)

## 混合模型经过的代码

| 层次 | 入口与实现 | 处理方法 |
|---|---|---|
| 类型和读写 | `cp_model.proto`、`cp_model_utils`、`sorted_interval_list` | 变量的 `real_domain` 有独立 presence，取实值的线性行显式填写实 RHS。类型、空域、区间并中的洞各有独立含义。 |
| 校验和初始复制 | `ValidateCpModel`、`ValidateInputCpModel`、`CopyModel`、`CopyModelAdvanced` | 按参数位置校验。原始混合模型保留变量及约束编号，分数固定值和 hint 避开整数替换。过滤子模型时同步重映射调度约束引用的区间。 |
| 公共调度 | `CpModelPresolver::Presolve`、`CpConstraintPresolver::PresolveOneConstraint`、`PresolveContext::PropagateMixedConstraint` | 混合规则写入 context 的同一份域。关闭 presolve 时保留原约束。预算耗尽可提前返回，重复扫描时一次约束收紧可触发其他约束。 |
| 算子 | `continuous_domain_propagation.cc`、`continuous_lookup_presolve.inc`、`continuous_scheduling_presolve.inc` | 按下表操作，向外舍入，交回原域；条件行只在 guard 成立时用于约束其变量。 |
| 依赖整数格点的旧规则 | `PresolveDiscreteRestrictions` | 对原约束的纯整数子集运行原预处理。临时模型中保留所有原列编号，连续列用未引用的哑列占位，含连续参数或连续区间引用的行整行排除。去掉目标并开启 `keep_all_feasible_solutions_in_presolve`。只传回对整数列有效的域收紧或不可行证明；混合行再次收紧整数列后重新运行。 |
| 输出与恢复 | `WriteVariableDomainsToProto`、`SnapshotVariablesToMappingModel` | 对混合模型保留原变量和行，映射为恒等。暂存模型中的删行、替代和搜索专用整数编码不会写回主模型。 |

| 约束或位置 | 连续域如何参与 |
|---|---|
| `linear`、`lin_max`、`int_prod` | 活动界前向传播，向变量或参数做逆推。最大值保留并列候选，乘积区分跨零和平方。线性 RHS 可由多段闭区间组成。 |
| `element`、`table`、`all_diff` | element 索引离散，候选值与目标可连续。表中列出的符号是精确整数，实表达式也可匹配。删去一个实数内部点需要开区间，无法精确删除时保留原约束。 |
| `interval`、`no_overlap`、`no_overlap_2d`、`cumulative` | 连续时间、时长、需求和容量可参与传播；presence 是离散 literal。处理边界接触、零时长和可选区间。 |
| `reservoir`、布尔约束 | 连续时间与变动量可参与水库规则，同时发生的事件按合计判断。布尔传播可固定其他行的 guard。 |
| `routes` 辅助维度 | 可保留实表达式。线路字面量保持离散，当前未实现针对实数辅助维度的专用收紧规则。 |
| `automaton`、`inverse`、`int_div`、`int_mod`、索引及 literal | 按现有离散语义验证。它们可通过共享整数列影响连续约束。 |
| 目标活动域 | 对整数系数的目标，`CpObjectiveProto.real_domain` 描述原始活动量 $\sum_i c_ix_i$ 的可取集合；显示用的 offset 和 scaling factor 不参与传播。未设置表示无限制，显式空集可证矛盾。浮点系数目标仍可作为优化描述保留。 |
| 元数据 | 满足结构及类型要求的目标、整数／实数 hint、搜索策略、assumptions 和 symmetry 可进入预处理。普通 hint 仅供参考，显式开启固定 hint 后才成为限制。该流程不执行连续目标优化。 |

### 语言入口

| 接口 | 变量、约束与预处理的调用方式 |
|---|---|
| Python | `m.new_real_var(0.0, 1.0, "x")`，`m.add(2*x == 0.5)`，随后 `r = cp_model.CpSolver().presolve(m)`。检查 `r.status` 和 `r.tightened_variables`。 |
| Java | `m.newRealVar(0, 1, "x")`，`m.addRealLinearConstraint(new NumericVariable[]{x}, new long[]{2}, 1, 1)`。在 `CpSolver.getParameters()` 设置 `stopAfterPresolve` 和 `fillTightenedDomainsInResponse`。 |
| C# | `m.NewRealVar(0, 1, "x")`，`m.AddRealLinearConstraint(new INumericVariable[]{x}, new long[]{2}, 1, 1)`。在 `CpSolver.StringParameters` 设置相同的两个原生参数。 |
| Julia 模型文件 | 仓库中的 `ORToolsGenerated.jl` 可使用 `RealDomainProto` 读写连续变量、实线性行、目标活动域和分数 hint。可将模型交给由本分支编译的原生入口。具体构造方法见 [Julia 模型包说明](../../ortools/julia/ORToolsGenerated.jl/README.md)。 |

表中 Python 等式将变量固定为 0.25，Java 和 C# 的等式将变量固定为 0.5。Java、C# 的类型化辅助方法覆盖变量、闭区间并和实线性行。更多原生约束可用相应语言的模型 proto 构造。

## 回归与算例

以下命令从原始提交创建并列工作树，分别构建两个真实的求解器，然后运行验证，保留两个构建目录供复查。已有原始工作树时跳过第一条命令。

```bash
git worktree add --detach ../or-tools-original b11de38f08fe25dbf7ecbecdaea900872b375e04
bash tools/continuous_presolve/check.sh ../or-tools-original ../build-original ../build-candidate native
```

- **原整数路径。** 默认验证当前配置中可运行的 SAT 与 util CTest 套件。末尾加 `native` 可运行该配置全部已启用的 C++ 测试套件，并额外运行上游默认禁用的整模型预处理测试。比较脚本从原始 checkout 的 C++ 测试按名字提取 12 个 textproto，涵盖 Automaton、Table、AllDifferent、Cumulative、仿射、GCD 和目标函数。用同一 seed 和单 worker 运行两次，比对状态、已知目标和界、收紧域，以及产生的 presolved model 和 mapping model。
- **混合 CP。** C++ 测试检查手工边界案例，并生成 200 个混合模型。对这些模型枚举整数选择后，连续取值由等式唯一确定，因此可用独立枚举得到完整解集，检查每个原解在输出中仍然存在，以及没有域扩大或约束丢失。
- **实数算术。** Python 标准库按固定种子生成一元线性模型，用 `Fraction` 计算精确解，再调用真实 CLI 检查返回区间；覆盖次正规数、非二进制有理数和大整数系数。以下命令可导出单个文件供 CLion 复现。
- **跨约束传播。** `check_public_witnesses.py` 组合乘积、最大值、查表、可选区间、资源和实线性行。默认生成 24 个带精确可行点的模型，分别调用公共 `sat_runner` 和独立预处理 CLI，比较各列的收紧域，检查可行点、残余约束编号、目标、hint 和 assumptions。该检查已包含在 `check.sh` 中。

```bash
python3 tools/continuous_presolve/check_real_arithmetic.py \
  --seed 20261201 --random-cases 100 --emit-dir /tmp/cp-real-cases \
  --tool build-real/bin/continuous_presolve
```

## 数值与扩展边界

每类规则都应满足 $\pi_i(F)\subseteq D_i'\subseteq D_i$。对于 `3*x=1`，两个相邻 double 端点可以包住真值 $1/3$，等式仍须保留。严格不等式和删除区间内部的点可能产生开端点；对非整数点不能用加减 1 或移动一个 ULP 来代替。连续搜索、实数解的 postsolve 以及有损舍入后的约束删除都需要另外设计。

新增算子时，先给每个表达式、索引和 guard 写明允许的类型，再提供一个正例、一个会误套整数规则的反例，以及一个通过共享列跨约束传播的测试。验证应同时检查原约束仍存在、所有已知可行点可回代，以及整数基线行为一致。
