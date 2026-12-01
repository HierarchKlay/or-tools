# CP-SAT 连续变量预处理实验

同一个 `CpModelProto` 可以引用整数和连续变量。同一个 C++ `operations_research::Domain` 保存两种域，整数分支保留 `int64_t`。本目录的入口读取模型，收紧变量域，写出保留原约束和变量编号的模型。当前里程碑覆盖 `linear` 和 `lin_max`。基准版本为 `b11de38f08fe25dbf7ecbecdaea900872b375e04`。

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

在远程 CLion 新建 Debug CMake profile，沿用上面的依赖选项。选择 `continuous_presolve` 可执行目标，在 Run/Debug Configuration 的 **Redirect input from** 中选样例文件。在 `PresolveContinuousCpModel`、`Propagate` 或 `PropagateMaximum` 的函数体内设断点。也可以直接调试 `sat_continuous_presolve_test`，以 `--gtest_filter=ContinuousPresolveTest.MixedRowPropagatesBackToTheRealVariable` 选中单个测试。

## 当前能力与约定

| 部件 | 已支持的语义 |
|---|---|
| 变量 | `domain` 保存原整数域。`real_domain.intervals` 保存有序、不相交的闭实区间端点，支持单点、洞、无界端。`double` 仅存储端点，区间包含中间的所有实数。 |
| 域运算 | 同种域的交、并、包含、相交、判空与单点判定。整数枚举、整数补集等 API 需整数域。实闭区间的补集可能有开端点，尚未提供这种表示。 |
| 线性行 | 系数沿用 `int64`。引用连续变量的行显式填写 `real_domain` 作为行活动值集合。通过其他项的活动界反推每个变量，再与其原始区间并求交。 |
| `lin_max` | 目标和参数可含实变量的整数系数仿射表达式。向目标传播上下界，向参数传播目标上界；若只有一个参数可能达到目标下界，也收紧该参数的下界。 |
| 条件约束 | enforcement 引用整数布尔变量。只有全部字面量已为真才传播该行。原始条件完整保留。 |
| 其他 CP 约束 | 纯整数约束可与混合行共享整数变量；混合入口保留这些约束，仅对上述两类行传播。实变量出现在尚未支持的位置会得到校验错误。 |
| 输出 | 原变量索引、域类型、约束均保留。混合满足性模型支持有界轮数的收紧；默认 16 轮，提前停止可能留下继续收紧的空间。混合目标、hint、搜索策略、对称性暂未接入。 |

使用 C++ proto 或 textproto 构造混合模型。原有 C++ builder 和语言绑定继续面向整数求解。旧整数模型仍由原生 `Solve` 和整数预处理处理；本分支的常规 `Solve` 对混合输入返回模型无效。新增字段的二进制模型只应交给识别该版本 schema 的程序。公共 `Domain` 的内存布局有变，链接原生库的 C++ 调用方需重新编译。

## 回归与算例

以下命令从原始提交创建并列工作树，分别构建两个真实的求解器，然后运行验证，保留两个构建目录供复查。已有原始工作树时跳过第一条命令。

```bash
git worktree add --detach ../or-tools-original b11de38f08fe25dbf7ecbecdaea900872b375e04
bash tools/continuous_presolve/check.sh ../or-tools-original ../build-original ../build-candidate
```

- **原整数路径。** 运行原有域、checker、copy、单约束和模型 presolve 测试。比较脚本从原始 checkout 的 C++ 测试按名字提取 12 个 textproto，涵盖 Automaton、Table、AllDifferent、Cumulative、仿射、GCD 和目标函数。用同一 seed 和单 worker 运行两次，比对状态、已知目标和界、收紧域，以及产生的 presolved model 和 mapping model。
- **混合 CP。** C++ 测试检查手工边界案例，并生成 200 个混合模型。对这些模型枚举整数选择后，连续取值由等式唯一确定，因此可用独立枚举得到完整解集，检查每个原解在输出中仍然存在，以及没有域扩大或约束丢失。
- **实数算术。** Python 标准库按固定种子生成一元线性模型，用 `Fraction` 计算精确解，再调用真实 CLI 检查返回区间；覆盖次正规数、非二进制有理数和大整数系数。以下命令可导出单个文件供 CLion 复现。

```bash
python3 tools/continuous_presolve/check_real_arithmetic.py \
  --seed 20261201 --random-cases 100 --emit-dir /tmp/cp-real-cases \
  --tool build-real/bin/continuous_presolve
```

## 后续如何迁入原有 presolve

每扩展一种 `ConstraintProto`，先列出各参数位允许的类型及语义，再检查初始复制、公共规范化、单行算子、模型级简化和写回。为同一个原始模型只切换一个变量的域类型，验证其整数和实数行为；同时加入一个与其他约束共享变量的模型。通过后把已验证的规则接回公共调度，逐步缩小单独入口与正式入口的差异。

优先迁移 `interval` 的 start/size/end 和线性表达式复用，再处理 `no_overlap` 与可选区间；连续时间边界与时长的语义必须一起明确。对于 `element`，索引保留整数语义，值和目标可以独立扩展。对于 `automaton`，标签属于离散字母表；对于实数 `all_diff`，删除单点涉及开端点。跨行消元、目标变换和 postsolve 需要额外的解恢复测试。

当前正确性契约为保持原可行解。例如 `3*x=1` 可以用包住 1/3 的二进制浮点数收紧域，原等式随模型输出。今后删除约束或消元时，需要额外证明新表示能精确替代原关系。
