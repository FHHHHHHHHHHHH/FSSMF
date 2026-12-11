# RFSoC R4 RTL

三份 SystemVerilog 源码与回放测试台位于 [Co_test/sources/hardware](../Co_test/sources/hardware)。`cm_dm_dpd_shared_core` 为顶层，每拍处理四对双支路复数样点。使用 Vivado 2020.2 和 ZCU111 所用的 `xczu28dr-ffvg1517-2-e` 器件，OOC 时钟不确定度为 0.10 ns。时序报告的约束范围是内核路径。

| 架构 | 状态 | 调度 | `INDEPENDENT` | `FOLDED` | 时钟 (MHz) | 已存布线结果的 DSP48E2 |
|---|---|---|---:|---:|---:|---:|
| A | 独立 | 并行 | 1 | 0 | 184.32 | 448 |
| B | 共享 | 并行 | 0 | 0 | 184.32 | 436 |
| C | 共享 | 折叠 | 0 | 1 | 368.64 | 228 |
| D | 独立 | 折叠 | 1 | 1 | 368.64 | 240 |

## 从 RTL 重建

从仓库根目录在 PowerShell 中执行，将 `$vivadoRoot` 设为本机 Vivado 2020.2 的安装目录。脚本按架构生成 `clock.xdc`，并运行综合、布局、物理优化和布线。

```powershell
$vivadoRoot = "C:\Xilinx\Vivado\2020.2"
& (Join-Path $vivadoRoot 'bin/vivado.bat') -mode batch -notrace -nojournal -nolog -source hardware/build_r4.tcl -tclargs C
```

`-tclargs` 的第一个参数是 `A`、`B`、`C` 或 `D`。每种架构默认写入 `build/hardware/<架构>/`，包括综合网表和布线检查点、资源、时序、DRC 及无活动文件的功耗估计。可在架构名后追加输出根目录。脚本构建的是 R4 数字内核，包含两组跨模态残差槽。

## 论文所用回放和原始证据

B、C 的固定布线检查点位于 [Co_test/data/hardware_dcp](../Co_test/data/hardware_dcp)。使用已发布的 R4 系数和输入字重新运行 XSim，再用 SAIF 估计 1 和 737.28 MS/s 下的 OOC 功耗。回放校验已存检查点和 RTL 的 SHA-256。1、368.64 和 737.28 MS/s 的供电表使用模拟活动和布线资源，整板供电需单独测量。

```powershell
$replayOut = "build/replay"
New-Item -ItemType Directory -Force -Path $replayOut | Out-Null
Copy-Item -LiteralPath 'Co_test/results/R4.npz','Co_test/results/rtl_input.npz' -Destination $replayOut
python -B Co_test/run_rtl.py --results $replayOut --vivado $vivadoRoot
python -B Co_test/tmtt_paper/scripts/hardware_mid_replay.py --vivado $vivadoRoot --out build/replay_mid
python -B Co_test/tmtt_paper/scripts/hardware_mid_replay.py --vivado $vivadoRoot --same-clock --out build/replay_mid_equal_clock
```

[详细回放口径](../Co_test/hardware_notes.md) · [论文资源、吞吐与功耗](../Co_test/tmtt_paper/hardware_evidence.md) · [原始历史报告](../Co_test/data/hardware_reports.zip)
