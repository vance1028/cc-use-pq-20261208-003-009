# 储能设备热扩散试验复核

热工试验人员可以离线回放储能设备平面截面在充能、稳态负载和卸载冷却期间的温度分布。每个阶段结束后可查看热点、局部超温和各条热量路径，保存运行断点，也可以用同一份计划继续已完成部分。示例使用合成材料与工况，供台架软件验证。

## 构建与运行

需要 Linux 上的 Clang 14、CMake、Make 和 C++17 标准库。ASan 构建需要 Clang 14 AddressSanitizer 运行库。

```sh
cmake -S . -B build -DCMAKE_CXX_COMPILER=clang++-14 -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
mkdir -p run-output
build/thermal-replay fixtures/rack.plan --output run-output/ramp --stop-after ramp
build/thermal-replay fixtures/rack.plan --output run-output/full --resume run-output/ramp/checkpoint.txt
```

`--stop-after` 接受阶段名，并在该阶段结束后保存结果。恢复时要使用与断点对应的原计划文件。输出目录必须是新目录，父目录必须存在。多个进程写同一目录会争用同一个暂存位置，先持有者负责发布，后到者会报错。进程被强制终止后，若留下同名 `.pending` 目录，确认没有进程再写入后可清理该暂存目录或另选输出位置。同一套二进制、输入和执行环境下，逐阶段恢复与完整运行生成相同的结果。校验和用于发现截断和意外损坏。

## 计划格式

计划为本地纯文本，记录按空白分词，`#` 起为注释。几何声明在第一个阶段之前。名称区分大小写，可用 ASCII 字母、数字、点、下划线与连字符，最多 48 字符。绝对温度用 K。下表中的起止坐标为左闭右开区间，索引从 0 开始。

| 记录 | 字段（按顺序） |
|---|---|
| `thermal-plan` | 版本号 1 |
| `mesh` | x、y 方向单元数，宽、高、厚度（m） |
| `step` | 每个阶段内的步长（整数 ms） |
| `zone` | 名称，x 起止、y 起止，两个方向的导热率（W/m/K），体积热容（J/m³/K），初始温度及超温阈值（K） |
| `patch` | 名称，面向 `west`、`east`、`south` 或 `north`，面段起止索引 |
| `fluid` | 液体段名称，容积（m³），体积热容（J/m³/K），初温（K），所连接的面段名，液侧膜系数（W/m²/K） |
| `loop` | 共享液路名称，按正向流动顺序列出至少一个 `fluid` 段名 |
| `phase` | 名称，持续时间（整数 ms） |
| `power` | 分区名，体积发热率（W/m³） |
| `edge` | 面段名，边界类型及参数；液冷面段使用 `edge <patch> fluid` |
| `flow` | 液路名，带符号体积流量（m³/s），入口温度（K）；每阶段每条液路恰好一条 |
| `end` | 结束当前阶段 |

矩形材料区必须无重叠地覆盖全网格。边界面段须覆盖四边，东西边按 y 索引，南北边按 x 索引。角单元有两个不同的外露面。每个阶段必须给每个分区和面段各分配一次条件。边界支持 `insulated`、`temperature K`、`flux W/m²`、`convection K W/m²/K` 和液路耦合 `fluid`，正热流进入试件。声明了 `fluid` 的面段在每个阶段都必须使用 `fluid` 边界，未连接液体的面段不得使用该类型；每条 `loop` 在每个阶段必须有一条 `flow`。阶段结束处可能产生短步，下一阶段从这个时点启用新的输入。计划最多 262,144 个单元、7 天及十亿单元步，分区、面段、液体段、液路与阶段各最多 256 个。输入校验或求解失败时命令退出并保留已有输出。

### 共享液路

`fluid` 声明一个集中参数液体段：总热容量为 `容积 × 体积热容`，通过指定面段上的全部单元面与固体换热，换热导纳与普通对流一样取固体半单元导热与液膜导热的串联值 `1/(1/G_solid + 1/(hA))`。`loop` 按正向顺序排列液体段，例如 `loop cool_loop liq_a liq_b` 表示正流时系统入口先进入 `liq_a`，再进入 `liq_b`，最后流出系统。

`flow` 的流量带符号：`q > 0` 沿 `loop` 声明顺序输运，`q < 0` 反向（入口改接链尾段，进入下一段的热态由实际求解出的上游段温度决定），`q = 0` 停泵——此时没有对流输运能量，但每个液体段保留自身热库存，并在每个时步继续与所接触的固体面换热。流动时相邻液体段之间的上游焓输运、系统入口给定温度以及两段与固体的耦合，在**同一个后向欧拉时步**内组装为一个耦合线性方程组（固体单元与液体段统一未知量；含定向输运的非对称算子用矩阵自由 BiCGSTAB 求解），因此两个液冷边缘的固体温度与液体温度在同一时步自洽，不存在用上一步液体温度显式耦合的分裂误差。没有 `fluid`/`loop` 声明的计划仍走原有对称 CG 路径，数值结果不变。`fixtures/loop.plan` 是两段储能板共用小容积液路的完整示例，依次覆盖正流加热、停泵保热、流向反转与恢复正流。

## 结果解释

- `summary.csv` 记录每阶段每材料区的相对 273.15 K 热库存、发热量、边界净入热、来自相邻区的净入热及平衡残差。全域统计时，分区交换项应相消。热点包含起始和每步步末样本，同温时取最早时点及行优先排列的第一个单元。
- `first_over_ms` 是阶段内温度严格高于阈值的首个样本时刻，空值表示没有超温样本。`cell_s_over` 把每步步末超温单元数乘以该步时长后求和。
- `patches.csv` 按阶段和物理面段拆解热流。材料区净边界热等于所属外露面上的累计能量，总边界热与面段汇总一致。液冷面段的 `condition` 为 `fluid`，其 `incoming_J` 是进入固体的能量，与 `fluids.csv` 中该段的 `solid_exchange_in_J` 大小相等、符号相反，属于固液内部传热，不计为对外损失。
- `fluids.csv` 按阶段和液体段审计：相对 273.15 K 的起止热库存、从接触固体获得的交换能、对流进入/离开该段的能量、平衡残差、段内峰值温度及时刻。每段满足 `ΔU_液 = 固液交换 + 对流入 − 对流出`。
- `flows.csv` 按阶段和液路记录方向（`forward`/`reverse`/`stopped`）、带符号流量、入口温度、跨系统边界的流入/流出焓能、净入能和阶段末出口段温度。停泵时流量与两项流动能量均为零。
- `system.csv` 给出每阶段的全域审计：固体与液体的起止库存、体积发热、非液冷外部边界净入热、固液交换（仅作内部勾稽备忘）、液路进出系统的流动能量及总平衡残差。恒等式为 `ΔU_固 + ΔU_液 = 发热 + 外部边界净入 + (流动入 − 流动出)`，残差应在浮点求解容差内为零。`tools/check_loop_report.py` 可对输出目录独立复核上述全部勾稽（`python3 -I tools/check_loop_report.py run-output/...`）。
- `field.csv` 包含末时刻的单元中心位置和温度。`checkpoint.txt`（格式版本 2）同时保存末固体场、全部液体段温度和已完成阶段的材料/面段/液体/液路台账；在阶段边界恢复时整个固液状态一起还原，逐阶段恢复与完整运行生成相同的全部报告。

求解器采用守恒的面通量、相邻半单元串联热阻，以及后向欧拉推进；含共享液路时把液体段纳入同一隐式耦合步。在同一个离散时步上核对计算出的库存增量与发热、散热、区域交换、固液交换和流动能量。粒度应由空间和时间收敛试验确定，避免用粗步长解读短热脉冲。

## 参考解与内存验收

CTest 包含解析衰减、稳态制造解、混合边界、非均匀界面、中断恢复，以及共享液路耦合测试 `loop-coupling` 与端到端 `cli-loop`。液路测试用独立的稠密 4 节点后向欧拉参考核对单步耦合温度与台账，用闭式双热容衰减验证耦合求解的温度误差和一阶时间收敛（步长减半误差约减半），并覆盖停泵后继续换热、停泵后恢复流动、流向反转的方向排序、四阶段全周期能量闭合，以及在停泵阶段断点恢复后全部报告逐字节一致。`cli-loop` 还会调用 `tools/check_loop_report.py` 独立审计 `fluids.csv`、`flows.csv` 与 `system.csv`。用 ASan 单独编译并运行同一套测试（含 `loop-coupling` 和 `cli-loop`，后者在 ASan 二进制上回放 `fixtures/loop.plan` 的边界面与全部阶段切换），然后在最大支持网格分别回放普通构建和 ASan 构建。普通构建通过进程的 Linux `VmHWM` 读取峰值常驻内存，上限定为这个夹具下的 96 MiB。

```sh
cmake -S . -B build-asan -DCMAKE_CXX_COMPILER=clang++-14 -DCMAKE_BUILD_TYPE=Debug -DTHERMAL_ASAN=ON
cmake --build build-asan --parallel 4
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 ctest --test-dir build-asan --output-on-failure -V
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 cmake \
  -DRELEASE="$PWD/build/thermal-replay" -DSANITIZED="$PWD/build-asan/thermal-replay" \
  -DCASE="$PWD/fixtures/memory.plan" -DOUTPUT_ROOT="$PWD/run-output/memory" \
  -P tools/acceptance.cmake
```

共享液路示例的普通构建回放与独立报告审计：

```sh
mkdir -p run-output
build/thermal-replay fixtures/loop.plan --output run-output/loop
python3 -I tools/check_loop_report.py run-output/loop
build/thermal-replay fixtures/loop.plan --output run-output/loop-partial --stop-after stopped
build/thermal-replay fixtures/loop.plan --output run-output/loop-resumed \
  --resume run-output/loop-partial/checkpoint.txt
```
