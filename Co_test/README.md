# 非对称 OPA 与 F_SSMF 联调

[同输入功率扫描与 T-MTT 风格期刊图](tmtt_ofdm_sweep/README.md) 提供四种驱动方案的 DE、PAE、漏极直流功率与实际合路射频输出，含 OFDM 命令 dBFS 和两路 PA 输入总功率 dBm 两组逐记录数据。

在同一个非对称 AB/C Chireix 模型上，为给定输出波形搜索两路复驱动，拟合共享基态预失真算子，再沿功放、传播链路和整流器计算接收直流功率。部署对照使用同一组 R4 系数和输入字，比较并行与折叠架构的资源、吞吐、动态功耗和供能收益。[联调结果](results/联调结果.md) · [结果图](results/joint_results.png)

## 运行和核验

在本目录打开终端。仓库结构、快速核验与工程入口见[项目首页](../README.md)。已验证的 Python 环境为 Windows x64、CPython 3.13.14，三个直接依赖及实验所用版本列在 [requirements.txt](requirements.txt)。

```powershell
python -m pip install -r requirements.txt
python -B verify_results.py --out results
```

上面的核验直接读取随包系数与波形，利用原工程整数模型逐字复算 R4，重算每条测试记录的复输出、DE、PAE 和接收直流，并检查等供能对照。目录中有本次硬件回放时，还会核验实际 XSim 输出、解压后的 SAIF、Vivado 功耗报告和对应采集窗口的供电账本。

一键重新运行软件实验及制图可执行以下命令。默认写入本目录的 `results/`，包括模型审计、轨迹搜索、训练、验证、定点与架构等价性检查、逐条测试、供能比较和报告。

```powershell
python -B run_joint.py
python -B verify_results.py --out results
```

研究其他供电条件时，给每组参数使用单独的输出目录。下面的示例给发射机增加 1 W 公共供电开销，保留默认驱动效率和链路损耗。

```powershell
python -B run_joint.py --out results_common_1w --driver-eta 0.40 --loss-db 40 --common-w 1.0
python -B verify_results.py --out results_common_1w
```

在一个全新的输出目录，软件流程可以直接使用包内历史功耗报告。要用新系数和波形重新采集四组硬件活动、计算对应的能量账本，运行 `--rtl`。该模式调用 Windows 版 Vivado 2020.2 和 XSim，读取包内已经布线的 B、C 检查点。以 `--vivado` 指定本机的 Vivado 2020.2 安装目录。

```powershell
$vivadoRoot = "C:/Xilinx/Vivado/2020.2"
python -B run_joint.py --out ../build/results_rtl --rtl --vivado $vivadoRoot
python -B verify_results.py --out ../build/results_rtl
```

使用已有输出目录时，当前硬件预算按模型文件与 RTL 输入文件的 SHA-256 判定可否复用。运行参数导致这两个文件变化时，`--rtl` 可为新配置生成对应实证。`--symbols` 默认为每个测试种子 4 个 OFDM 符号，RTL 模式至少需要 3 个符号供预热和活动采集。[硬件回放与资源说明](hardware_notes.md)

## 对自有波形调用已训练的算子

在 `Co_test` 下运行下例。把 `x` 换成一维归一化复包络，\( |x|\le 1 \)。每次调用按一条完整记录处理，抽头历史从零开始。随包系数的目标为 \(\sqrt{20}\,x\)，单位为 √W。

```python
import numpy as np
from rf_model import OPA
from ssmf_operator import SSMFModel

x = np.load("results/rtl_input.npz")["x"]
model = SSMFModel.load("results/R4.npz")
w1, w2, diagnostics = model.predict_fixed(x, bits=18, frac=14, folded=True)
pa = OPA().forward(w1, w2)
de = 100 * pa["p_out_w"].sum() / pa["p_dc_w"].sum()
pae = 100 * (pa["p_out_w"] - pa["p_in_w"]).sum() / pa["p_dc_w"].sum()
print(de, pae, bool(pa["safe"].all()), diagnostics["output_saturation"])
```

单个工作点可以直接运行 `from sources.opa_model import opa`，然后调用 `opa(1.0, 1.0, 40.0, power_unit="W", return_details=True)`。前三个返回量依次为合路瓦特数、DE 百分数和 PAE 百分数，第四项含漏极供电等明细。

## 驱动、效率与实验条件

| 输入或参数 | 默认值 | 在实验中的含义 |
|---|---:|---|
| `x` | 归一化复数 | 输入命令满足 $\lvert x\rvert\le1$。每条 OFDM 测试记录峰值缩放到 0.95，相同记录上的候选接收同一目标 |
| `--peak-w` | 20 W | $\lvert x\rvert=1$ 时的目标合路功率。复输出目标为 $\sqrt{P_\mathrm{peak}}x$，默认测试实际峰值为 18.05 W |
| `--driver-eta` | 0.40 | 驱动级 RF 输出/直流输入，取值 $(0,1]$。它参与含驱动供电的轨迹搜索和端到端预算 |
| `--loss-db` | 40 dB | 传播链路功率衰减，接收射频瞬时功率为发射功率乘 $10^{-L/10}$。更改此值会改变整流器工作点与等供能基线 |
| `--common-w` | 0 W | 两种方案共同计入的发射机开销。可计入已知的转换器、时钟、静态及其他供电，使用实测功耗时须核对覆盖范围以免重复计入 |

两支路输入命令模长均为 0.5。共差模变换得到 $q_c+q_d=1$，R4 用 $q_c$ 拟合两种模态的复增益。输出 $w_1,w_2$ 保留独立的幅度和相位，直接进入 OPA。在默认两路各 30 dBm 的参考标定下，支路物理功率为 $P_{in,i}=2|w_i|^2$ W，差角为 $\arg(w_1 w_2^*)$。批量接口还从两路驱动恢复共同相位，输出复包络单位为 $\sqrt{\mathrm{W}}$。原标量函数接收 `power_unit="W"` 或默认 `"dBm"`，合路功率沿用指定单位，DE、PAE 均返回百分数。[OPA 物理模型、工作域与标量复核](model_audit.md)

等时长记录的 DE 为 $100\sum P_{out}/\sum P_{PA,DC}$，PAE 为 $100(\sum P_{out}-\sum P_{in})/\sum P_{PA,DC}$。包含核心的端到端效率为接收负载平均直流功率除以 $\bar P_{PA,DC}+\bar P_{in}/\eta_{driver}+P_{core,dyn}+P_{common}$。`eta_pa_driver_e2e_pct` 仅计 PA 与驱动级供电，完整预算读取 `eta_dc_to_dc_pct`。等供能对照调整均衡参考的幅度，使两组平均接收 DC 相等，给该离线参考分配的增量 DPD 核功耗为零。

默认采用冷态准静态 OPA、固定传播衰减和基于 CW 曲线的瞬时整流近似。训练标签取自可连续跟踪的候选轨迹中、按校准波形平均供电筛出的最佳轨迹。逐功率点的多起点约束优化用于检验这一连续轨迹的效率余量。训练、正则化选择和最终测试使用独立记录。量化使用 Q1.15 输入输出，`18/14` 表示有符号系数和 Horner 增益共 18 位、其中 14 位小数。高速回放与波形物理采样率 737.28 MS/s 对应，1 MS/s 低速回放用于同样点分布下的吞吐情景。芯片功耗来自布线和活动文件估算。[模型审计](model_audit.md) · [功耗与采样窗口](hardware_notes.md)

## 代码和数据位置

| 文件 | 内容 |
|---|---|
| `sources/opa_model.py`、`rf_model.py` | 原版 `AsymmetricChireixOPA` 和 `opa()`，以及成批复驱动求解器。原版与加速路径在相同工作点对照 |
| `trajectory.py`、`pointwise_reference.py` | 平滑混合驱动律的等输出逆映射，以及选定功率点的局部约束优化 |
| `ssmf_operator.py`、`sources/ssmf_core.py` | F_SSMF 的直接辨识、独立/共享状态变换、逐级整数运算与双时隙求值。支持从 NPZ 加载已学习的模型 |
| `experiment.py`、`energy_budget.py`、`sources/rectifier_model.py` | 波形、频谱和功率指标、等接收直流匹配及硬件活动窗口的供电预算 |
| `sources/hardware/`、`data/hardware_dcp/`、`data/hardware_reports.zip` | R4 RTL 与测试台、B/C 布线检查点、历史四架构与功耗报告原件 |
| `results/drive_law_search.csv`、`reference_trajectories.csv`、`pointwise_reference.csv` | 候选轨迹全部得分与可行性、三类选定轨迹及逐点解 |
| `results/training_data.npz`、`R4.npz`、`validation_scores.csv` | 校准/拟合/验证输入与标签、部署用复系数、结构与正则化选择。其他结构的系数按模型名单独保存 |
| `results/waveforms_*.npz`、`test_metrics.csv`、`fixed_point.csv` | 每条测试记录的输入、主要工况双路驱动与逐样本 RF/DC 波形，以及各候选指标和位宽等价性记录 |
| `results/hardware_current/`、`hardware_current.json`、`energy_current.csv` | 本次回放原件和指纹、四个硬件活动工况、第一条测试记录的 `x[128:2176]` 等接收 DC 预算 |
| `data/hardware_profiles.json`、`results/energy_historical.csv` | 既有布线与活动功耗、使用历史核动态开销的三条测试记录供电情景 |
| `results/run_manifest.json` | 参数、种子、模型、数值库版本及本次运行时目录顶层和 `sources/` 顶层 Python 文件的逐字节 SHA-256 |

表中同一行以 `results/` 开头的输出文件均位于当前运行的输出目录。浮点拟合与求根按数值容差核验，库版本和线性代数后端可影响末位。RTL 输入与输出按整数逐字比对，当前硬件记录对模型、输入、配置、DCP 和 SAIF 分别留存文件哈希。
