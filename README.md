# 非对称 OPA 与基态共享预失真（SSMF）

*Shared-State Modal-Folded Digital Predistortion and Minimum-DC Trajectory Optimization for Asymmetric Outphasing SWIPT Transmitters on RFSoC*

面向 OFDM 同时无线信息与能量传输（SWIPT），本项目联调非对称 AB/C Chireix 异相功放、等输出低直流参考轨迹和基态共享预失真算子 `F_SSMF`。软件用于拟合并核验两路定点驱动，Vivado 工程入口用于比较共享状态和时分折叠对 R4 算术核资源与功耗的影响。

[中文论文初稿](Co_test/tmtt_paper/manuscript.md) · [论文图表与数据索引](Co_test/tmtt_paper/README.md) · [OPA 模型](models/chireix_opa/README.md) · [Vivado 工程](hardware/README.md) · [快速核验](#验证已保存结果)

## 实验结果

### 射频效率与波形失真

三条留出 OFDM 波形在同一个冷态非对称 OPA 模型上配平实际平均合路输出。下表为 **2.0 W** 工作点。两组 R4 采用相同结构和 18/14 位系数格式，分别拟合等幅参考和混合参考。

| 驱动方案 | DE (%) | PAE (%) | 漏极直流 (W) | 子载波 EVM (%) |
| --- | ---: | ---: | ---: | ---: |
| 等幅参考直驱 | 44.22 | 42.48 | 4.523 | 0.00497 |
| 混合参考直驱 | 47.92 | 46.44 | 4.173 | 0.00135 |
| 等幅参考 R4 | 44.53 | 42.77 | 4.492 | 2.66 |
| 混合参考 R4 | **48.73** | **47.23** | **4.105** | 3.78 |

![四种 OPA 驱动方案在 0.4–2.4 W 等输出功率下的 DE、PAE、漏极直流和子载波 EVM](Co_test/tmtt_paper/figures/fig11_opa_matched_output.png)

[六档等输出 CSV](Co_test/tmtt_paper/data/opa_matched_summary.csv) · [矢量图](Co_test/tmtt_paper/figures/fig11_opa_matched_output.pdf) · [等 OFDM 输入与等 PA 端口输入结果](Co_test/tmtt_ofdm_sweep/README.md)

### FPGA 资源与动态功耗

在 XCZU28DR 上，独立并行 A、共享并行 B、共享折叠 C 和独立折叠 D 使用的 DSP48E2 分别为 **448、436、228、240**，额定吞吐率均为 737.28 MS/s。A 到 C 的 DSP 用量降低 **49.1%**。下表为布线后 Vivado OOC 核的 SAIF 动态功耗估计。

| 有效吞吐率 (MS/s) | B / C 时钟 (MHz) | B (W) | C (W) | C 相对 B |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 100 / 100 | 0.389 | 0.218 | −43.96% |
| 368.64 | 184.32 / 184.32 | 0.937 | 0.809 | −13.66% |
| 368.64 | 184.32 / 368.64 | 0.937 | 1.295 | +38.21% |
| 737.28 | 184.32 / 368.64 | 1.079 | 1.617 | +49.86% |

![A–D 四种 R4 架构的布线后资源消融与三档吞吐率下的 SAIF 动态功耗](Co_test/tmtt_paper/figures/fig07_hardware_ablation.png)

[资源 CSV](Co_test/tmtt_paper/data/hardware_resources.csv) · [功耗 CSV](Co_test/tmtt_paper/data/hardware_power.csv) · [矢量图](Co_test/tmtt_paper/figures/fig07_hardware_ablation.pdf)

### SWIPT 解调与收能

发射平均射频功率为 **2.0 W**，链路损耗为 30 dB，功率分裂比例 ρ = 0.5。EVM 是无噪声子载波读数，SINR 包含接收噪声和残余失真。

| 发射方案 | 子载波 EVM (%) | 有效 SINR (dB) | 接收整流直流 (µW) |
| --- | ---: | ---: | ---: |
| 文献 SSPA，原始 OFDM | 3.78 | 20.27 | 456.70 |
| 文献 SSPA + 一维 DPD | 0.138 | 21.03 | 447.65 |
| 文献 SSPA + μ-law + 一维 DPD | 0.176 | 20.70 | 459.97 |
| OPA 固定映射，无 DPD | 10.16 | 17.33 | 465.14 |
| OPA 等幅参考 R4 | 2.66 | 20.65 | 447.71 |
| OPA 混合参考 R4 | 3.78 | 20.30 | 448.65 |

固定映射 OPA 的 EVM 超过本实验设定的 8% 门槛。图 9(c) 的 SSPA 灰虚线采用 20 W 渐近饱和尺度及理想恒流 Class-A 供电假设，实际 Class-AB 的 DE 和 PAE 需要独立标定。[SSPA 模型说明](Co_test/tmtt_paper/fernandez_model.md)

![六种发射方案等输出下的 EVM、接收直流、模型 DE 与 SINR–收能关系](Co_test/tmtt_paper/figures/fig09_swipt_tradeoff.png)

[等发射功率汇总 CSV](Co_test/tmtt_paper/data/fernandez_system_summary.csv) · [功率分裂、SINR 与 BER CSV](Co_test/tmtt_paper/data/fernandez_system_split.csv) · [矢量图](Co_test/tmtt_paper/figures/fig09_swipt_tradeoff.pdf)

### 等收能下的端到端供电预算

供电模型采用 40 dB 链路损耗、40% 驱动效率和 0 W 附加公共开销，将接收直流配平在 **110.867 µW**。等幅参考的 PA 与驱动级合计 6.675 W，混合轨迹的这两项合计 5.742 W，给 R4 核留下 **0.933 W** 的功耗余量。计入核动态功耗后，C 在 1 MS/s 时比参考少用 **10.71%** 的模型供电，在 737.28 MS/s 时多用 **10.25%**。完整板级供电需另行测量。

![固定接收直流下的发射供电预算与每瓦供电可获得的接收直流](Co_test/tmtt_paper/figures/fig10_supply_efficiency.png)

[供电预算 CSV](Co_test/tmtt_paper/data/hardware_supply.csv) · [功耗口径](Co_test/tmtt_paper/hardware_evidence.md) · [矢量图](Co_test/tmtt_paper/figures/fig10_supply_efficiency.pdf)

## 目录

| 路径 | 内容 |
| --- | --- |
| [Co_test](Co_test/README.md) | Python 联调。包含 OPA、整流和 SSMF 模型，参考轨迹搜索、R4 拟合、定点仿真与供能计算 |
| [Co_test/results](Co_test/results) | 训练与测试波形、冻结系数、RF/DC 数据、硬件回放原始记录及 SHA-256 清单 |
| [Co_test/tmtt_paper](Co_test/tmtt_paper/README.md) | 中文稿、英文矢量图与 PNG、作图 CSV、复算脚本 |
| [Co_test/tmtt_ofdm_sweep](Co_test/tmtt_ofdm_sweep/README.md) | 等 OFDM 基带输入和等 PA 端口 RF 输入两组四方案扫描 |
| [hardware](hardware/README.md) | 从源 RTL 构建 A–D 四种架构。用于 XSim 与功耗复算的测试台和 B/C 布线检查点在 `Co_test` 中 |
| [models/chireix_opa](models/chireix_opa/README.md) | OPA 方程、标量接口验证、独立模型核验及配图 |
| [docs/ads_phase_sweep](docs/ads_phase_sweep/README.md) | 独立 ADS 固定幅度扫相实验的原始导出、历史结果和复算 |
| [1015/conditioning](1015/conditioning) | 论文模型规模和定点条件数对照使用的三份历史结果快照 |

## 验证已保存结果

以下命令在仓库根目录执行。软件依赖按 Windows x64 上已验证的 Python 3.13 环境固定。此步只使用归档数据和开源 Python 依赖。

```powershell
python -m venv .venv
$py = ".\.venv\Scripts\python.exe"
& $py -m pip install -r Co_test/requirements.txt
& $py -B Co_test/verify_results.py --out Co_test/results
& $py -B Co_test/tmtt_ofdm_sweep/verify_sweep.py
```

第一项检查冻结 R4 的整数输出、OPA 复包络、DE、PAE、收能、SAIF 与等收能供电记录。第二项核验两组等输入扫描的逐记录 CSV，并抽取工作点复算。

## 重跑联调与 Vivado

在仓库根目录继续用上述 Python 环境运行。`build/` 用于保存新生成的记录与检查点。

```powershell
& $py -B Co_test/run_joint.py --out build/co_test
& $py -B Co_test/verify_results.py --out build/co_test
& $py -B Co_test/tmtt_paper/scripts/system_fernandez_sweep.py --out build/fernandez
```

`run_joint.py` 从校准、轨迹搜索和拟合开始，重新生成定点波形、指标和供能分析。`system_fernandez_sweep.py` 复算六档等发射功率下的 SSPA/OPA 系统对照。论文图 1–10 和补图 S1 的分项复现命令见[论文索引](Co_test/tmtt_paper/README.md#复现)。

硬件针对 ZCU111 的 `xczu28dr-ffvg1517-2-e`，使用 Vivado 2020.2。把 Vivado 加入 `PATH` 后，从仓库根目录执行以下命令。参数 `C` 可改为 `A`、`B` 或 `D`。

```powershell
vivado -mode batch -source hardware/build_r4.tcl -tclargs C
```

脚本读取归档 RTL，完成独立算术核的 OOC 综合、布局、布线和报告导出。用新波形复跑 XSim 和 SAIF 功耗时，按 [硬件说明](hardware/README.md) 指定本机 Vivado 安装目录。

归档清单对源码、输入和部分硬件证据按原始字节计算 SHA-256。仓库关闭自动换行转换，以保留这些记录的可校验性。
