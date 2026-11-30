# `ecc-sizer` 架构迁移与 QoR 优化 Swarm 执行计划（定稿版）

## 1. 核心设计定调（`/grill-me` 拍板结论）

工作树位于 `/home/zhaoxueyan/code/ecc-sizer-refactor`（分支 `refactor/sizer-postcts`），主仓 `/home/zhaoxueyan/code/ecc-sizer`（`main`）保持不动作为生产回归基线。最终交付的 `Sizer` 二进制可直接无感替换进上游 ECC 仓库运行，**无需修改一行 ECC 代码**。

**六项已锁定的顶层技术决策**：
1. **默认 Post-CTS 宏观三段式主干**：
   - **第一段（全局门级优化）**：`FwdFixSlew`（前向拓扑放大弱驱动修 Slew/Cap，不插 buffer）→ **OpenSTA 毫秒级精确增量 Sensitivity-Guided Sizing**（支持 Gate/FF 跨 `(Drive, VT)` 换型与旁支降型，解除 `+2%` 面积限制、不设密度锁）→ **严守 Setup 零退化的增量 Power/VT 回收** → DreamPlace 合法化 + GR 刷新。
   - **第二段（结构性 DRV 清理）**：`ord-design`（调用 OpenROAD `repair_design -slew_margin 10 -cap_margin 10` 处理门级换型无法解决的长线与高扇出 DRV）。
   - **第三段（主力时序冲刺 — `Path` 挑大梁）**：在**关闭 Hold 与全局 DRV 退化门控**的前提下，全力运行 **集成 ISPD'02 `DAP` 同步 Driver Sizing + Buffer Insertion 的 GR 感知 `Path` 引擎** → DreamPlace 合法化（`dp_padding = 1`）+ 权威 GR 刷新落盘。
2. **取消阶段末“整阶段清零回滚”**：去掉原 `refactor/sizer` 在 `Path` 最终合法化后因轻微位移波动就整批回滚全部 buffer 的父事务机制；合法化后直接刷新落盘，接受剩余未完全收敛的违例。
3. **联合 Buffer + Driver Sizing 算法（吸收 ISPD'02 Alpert 等 `DP/DAP`，放弃 ISVLSI'08 Fuzzy LP）**：
   - 预计算离散 Buffer 库 `O(|B|^2)` 动态规划（含 slew 传播）生成 3000 项对数插值上游延迟惩罚表 `D(C_L)`，叠加面积惩罚 `alpha * Area(p)`；
   - 扩展 `BufferTreePlan` 支持可选根部 `CellReplacement`，在 **`Path`（重点）** 与 **`VG`（顺手支持）** 根部按 `q' = q - Delay(p, c) - D(C_p) - alpha * Area(p)` 同时枚举等价 `(Drive, VT)` Driver 与缓冲树前沿，在同一 `EcoTransaction` 中原子提交“纯换型 / 纯插树 / 换型+插树”。
4. **OpenROAD `repair_timing` 式增量 GR-RC 底座**：搜索期调 `opendp_->initMacrosAndGrid()`，新插 buffer 仅做 `opendp_->legalCellPos` 单实例吸附（已有单元零移动），外层持久持有 `IncrementalParasiticsGuard`（内建 `IncrementalGRoute`），拓扑读取接入 `makeBufferedNetGroute` 3D 走线树。
5. **DreamPlace 核心合法化（对齐 `main`）**：阶段边界与出口统一使用完整同步自 `main` 的 `thirdparty/dreamplace-legalize` + `legalize_core.*`（默认 `dp_padding = 1` 单侧右 padding + 左右扫取优 + Sparse Row 防线）。
6. **100% 兼容上游 ECC 旧 CLI 与双角 Hold 契约**：并存支持新 `--flow` CLI 与旧 `Sizer -env <env_file> -f <cmd_file>` 模式（含哨兵文件 `src/sizer_os.tcl`、预检探针、`.gz` 直读直写、路由层范围、`-preplace`、`-legalize_only` 及双角 `typ+min` `-hold_only`）。

---

## 2. 关键实现细则（供各 Worker 对照）

### 2.1 ISPD'02 `DAP` 同步 Driver Sizing + Buffer Insertion 规范
- **离散缓冲链延迟惩罚表 `D(C_L)`**：
  - 将可用非反相（及可选反相）buffer 按输入电容 `C_B1 <= C_B2 <= ... <= C_Bn` 排序；
  - 当 `C_L <= C_B1` 时 `D(C_L) = 0`；对 `i = 2..n`，采用带 `(delay, output_slew)` Pareto 剪枝的 DP 递推最优前驱缓冲链，构建 `[C_min, C_max]` 上 `M = 3000` 项对数索引查找表：`idx = round(log(C_L / C_min) / log(C_max / C_min) * M)`；
  - 根部评估候选缓冲树 `(c, q)` 与等价候选驱动 `p`（含同功能跨 VT 与 FF）时，计算综合裕量 `q'(p, c) = q - Delay(p, c, s_in) - [D(C_p) - D(C_p0)] - alpha * (Area(p) - Area(p0))`（默认 `alpha` 参考论文 `1 ps / um^2` 量级）。
- **数据结构扩展**：在 `src/actions/netlist.h` 的 `BufferTreePlan` 中增加 `std::optional<CellReplacement> driver_replacement`，`applyBufferTree` 在同一 ECO 内同步完成根驱动换型与缓冲树插入。

### 2.2 上游 ECC 无缝对接契约清单（对照 `chipcompiler/tools/ecc_sizer/`）
1. **运行时探测与预检**：
   - 仓库保留哨兵文件 `src/sizer_os.tcl`（满足 `utility.py` `_SIZER_RUNTIME_SENTINEL` 检查）；
   - `Sizer -env /dev/null -f /dev/null` 必须在 5 秒内静默返回退出码 `0`（满足 `agent/runtime_env.py` `preflight_sizer_runtime`）。
2. **`.env_file` 与 `.cmd_file` 全选项兼容**（复用 `main` 的 `src/option_line.h` 行首 token 解析）：
   - 环境项：`-lef`、`-lib`、`-minlib`、`-setRCFile`、`-tclFile`（忽略兼容）、`-num_vt` / `-suffix_hvt` / `-suffix_nvt` / `-suffix_lvt`；
   - 命令项：`-useOpenSTA`、`-use_gr_rc <0|1>`、`-top`、`-def <*.def[.gz]>`、`-v <*.v[.gz]>`、`-sdc`、`-outputPath`、`-def_out_path <*.def[.gz]>`、`-verilog_out_path <*.v[.gz]>`、`-min_route_layer`、`-max_route_layer`、`-dp_padding`、`-preplace`、`-legalize_only`、`-hold_only`、`-hold_margin`、`-placement_wire_rc_corner` / `-placement_wire_resistance_ohm_per_um` / `-placement_wire_capacitance_pf_per_um`。
3. **双角 `-hold_only` 模式**（对齐 `main` 提交 `f532a14`）：
   - 当提供 `-minlib` 时创建 `typ` + `min` 双 STA scene，加载 `-setRCFile` 或按 corner 设置 unit wire RC，执行两轮 `repair_timing -hold -hold_margin <M> -skip_pin_swap` + DreamPlace 合法化（`dp_padding`）+ GR/Placement 寄生刷新，保护 `typ` Setup 不被破坏并写出 `.def.gz` + `.v.gz`。

---

## 3. Swarm 分阶段并行拓扑与无冲突文件边界

### 阶段 0：基线冻结（Coordinator 执行）
- 在 `/home/zhaoxueyan/code/ecc-sizer-refactor` 提交当前 12 个已通过单测的文件为干净基线 commit。

### 阶段 1：底座、合法化与 ECC 接口层（3 个 Worker 并行，零文件重叠）

| Worker 名称 | 核心职责 | 独占文件所有权 | 完成定义（DoD） |
| :--- | :--- | :--- | :--- |
| **`gr-rc-core`** | 1. 按 OpenROAD `repair_timing` 重构 `DesignSession`：支持 `min/max_route_layer`、`initMacrosAndGrid()`、持久 `IncrementalParasiticsGuard`（`IncrementalGRoute`）、单实例 `placeNewInstance`（`clamp` + `legalCellPos`）；<br>2. 打通 `.def.gz` / `.v.gz` 读写与双 scene（`typ` + `min`）加载能力；<br>3. 暴露 `makeBufferedNet()`（自动走 `makeBufferedNetGroute`）。 | `src/design_session.h`<br>`src/design_session.cpp`<br>`src/parasitics.h` | 单网插 buffer / 回滚在 GR-RC 下毫秒级局部更新且无 `GRT-0304`；支持路由层限制、`.gz` 读写与双角 scene 初始化。 |
| **`dp-legalize-and-vt`** | 1. 完整迁入 `main` 的 `thirdparty/dreamplace-legalize`（6 文件）+ `legalize_core.*` + `placement.*`，默认采用 DreamPlace `Greedy + Abacus`（支持 `dp_padding = 1` 与 Sparse Row 安全防线）；<br>2. 迁入 `main` 的 `vt_groups.*` 自动从 Liberty 漏电推导 VT 等级与 `DriveKey`，升级 `CellCandidates` 支持跨 `(Drive, VT)` 联合换型（含 FF）；<br>3. 在 `actions/netlist.*` 为 `BufferTreePlan` 增加可选 `driver_replacement` 同事务执行支持。 | `thirdparty/dreamplace-legalize/*`<br>`src/actions/legalize_core.*`<br>`src/actions/placement.*`<br>`src/actions/netlist.*`<br>`src/algorithms/vt_groups.*`<br>`src/design_analysis.*`<br>`src/algorithms/cell_candidates.*`<br>`tests/legalize_test.cpp`<br>`tests/vt_groups_test.cpp` | `legalize`、`vt_groups` 及 `BufferTreePlan` 复合换型单测全绿。 |
| **`ecc-cli-and-flow`** | 1. 新增 ECC 兼容层（含 `option_line.h`、哨兵 `src/sizer_os.tcl`、`-env / -f` 解析、`Sizer -env /dev/null -f /dev/null` 预检返回 `0`）；<br>2. 实现双角 `-hold_only`、`-preplace`、`-legalize_only` 以及 `ord-design`（`repair_design -slew_margin 10 -cap_margin 10`）；<br>3. 配置默认 Post-CTS 三段式编排（`sens-sizer -> ord-design -> path -> legalize`），并在时序冲刺阶段默认关闭 Hold/DRV 门控。 | `src/option_line.h`<br>`src/sizer_os.tcl`<br>`src/ecc_compat.*`<br>`src/repair/ord_flow.*`<br>`src/repair/config.*`<br>`src/application.cpp`<br>`tests/application_test.py`<br>`tests/repair_config_test.cpp` | 新旧两套 CLI 测试全绿；可直接消费真实 ECC 生成的 `*.env_file` + `*.cmd_file` 与 `hold.cmd_file`。 |

### 阶段 2：两大核心算法引擎（2 个 Worker 并行）

| Worker 名称 | 核心职责 | 独占文件所有权 | 完成定义（DoD） |
| :--- | :--- | :--- | :--- |
| **`path-dap-qor`** *(头号重点)* | 1. 实现 **ISPD'02 `DAP` 离散缓冲链延迟惩罚表 `D(C_L)` + 面积惩罚** 模块，接入 **`Path`（重点）** 与 **`VG`（顺手支持）** 根部评估，在同一事务中联合决策 `(Driver Drive/VT 换型 + Buffer 树)`；<br>2. **GR 3D 走线感知**：在 `Path` 中利用 `makeBufferedNetGroute` 沿真实绕线树拐点与拥塞段生成候选位置并校准延迟预测；<br>3. 试探期采用 `legalCellPos` 单点吸附 + 增量 GRT 验收，阶段末移除“整阶段清零回滚”父事务，直接交由 DreamPlace (`dp_padding=1`) 合法化落盘。 | `src/algorithms/delay_penalty.*`<br>`src/algorithms/path.h`<br>`src/algorithms/path.cpp`<br>`src/algorithms/van_ginneken.*`<br>`src/repair/buffer.h`<br>`src/repair/buffer.cpp` | `DAP` 查表与联合求解单测全绿；在 2 个小 case 上 `Path` 展现显著 WNS/TNS 收益且无多余源端 power-up buffer 或巨型 Driver。 |
| **`sens-sizer`** | 基于 **OpenSTA 毫秒级精确增量时序**实现第一阶段全局门级引擎：<br>1. **`FwdFixSlew`**：前向拓扑遍历通过驱动升型/负载缩减修复门级 Slew/Cap（不插 buffer）；<br>2. **Sensitivity-Guided Timing Sizing**：结合穿过负裕量路径权重与上游延迟惩罚，分波次原地批量做 Gate/FF 跨 `(Drive, VT)` 换型与旁支降型（无 `+2%` 面积锁、无全片 DP 抖动）；<br>3. **无损 Power Recovery**：在严守 Setup WNS/TNS 不退化前提下，按 `delta_leakage` 回收非关键路径高 VT / 小尺寸。 | `src/repair/sensitivity.h`<br>`src/repair/sensitivity.cpp`<br>`src/repair/setup.h`<br>`src/repair/setup.cpp`<br>`tests/sensitivity_sizer_test.cpp` | 单次增量评估毫秒级，无阴影 timer 漂移；与 `ord-design` + `Path` 组成三段式后在第 1 关达标。 |

### 阶段 3：三级递进验证与全流程签核（Benchmarker Worker）

---

## 4. 三级递进验证门禁（达标一关再解锁下一关）

- **统一评测标准**：独立外部 OpenROAD 执行 `evaluate_openroad_gr.tcl`（`check_placement` + **GR-50** + `set_propagated_clock`）。

1. **第 1 关（日常极速靶场 — 2 个 9 秒级小 Case）**：
   - **`stage_b_ysyx_24100012`**（`9.4k` insts，Baseline `-0.397 / -15.6 ns` → 目标追平/超越 `main_setup_only` **`-0.205 / -0.3 ns`**）
   - **`stage_b_ysyx_24070003`**（`9.9k` insts，Baseline `-1.426 / -286.7 ns` → 目标追平/超越 `main_setup_only` **`-1.110 / -238.8 ns`**）
   - *过关门槛*：DreamPlace (`dp_padding=1`) 合法化 100% 一次通过，单 case 十秒级完成，GR-50 WNS/TNS 达标。
2. **第 2 关（压力与扩展性 — 3 个大/难 Case）**：
   - **`BM64`**（高拥塞 `12.8k`）、**`eth_top`**（跨模块长线 `34.8k`，目标冲击 `-0.35 ns`）、**`double_fpu` / `tpu`**（`50k~55k` 大规模耗时与增量 GRT 扩展性）。
   - *过关门槛*：无超时、DreamPlace 100% 合法化通过、GR-50 WNS/TNS 对齐或优于 `main`。
3. **第 3 关（13-Case 全集签核 + ECC `-env/-f` 端到端冒烟）**：
   - 全量跑通 13 个 CX55 Post-CTS case 对比表（13 例总 WNS 冲击优于 `-6.991 ns`），并抽样验证直接替换进 ECC `05_timing_optimization_sizer`（含 Setup → TDP → 双角 `-hold_only`）全链路 0 报错跑通。
