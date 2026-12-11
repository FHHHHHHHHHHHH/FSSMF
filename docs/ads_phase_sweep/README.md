# 历史 ADS 固定幅度扫角试验

此附录保存 2026-10-22 的 ADS–OPA–EH 可行性对照。PA 使用 3.5 GHz 固定射频驱动幅度扫角数据，EH 沿用 915 MHz 静态效率曲线。相关条目见 [中文稿第 V 节](../../Co_test/tmtt_paper/manuscript.md)。当前非对称 OPA 主实验采用独立的双幅度与差相模型。

## 1. 效率口径

$$\eta_{PA}=\frac{\overline P_{RF,Tx}}{\overline P_{DC,PA}},\quad\eta_{EH}=\frac{\overline P_{DC,Rx}}{\overline P_{RF,Rx}}.$$

$$\eta_{PA\times EH}=\eta_{PA}\eta_{EH},\quad\eta_{DC/DC}=\eta_{PA}\eta_{ch}\eta_{EH}.$$

效率均为平均功率之比，不是瞬时效率的算术平均。PA 采用 drain efficiency，PA 射频驱动功率不在 PA 供电分母中。

有完整供电数据时：$\eta_{system}=P_{DC,Rx}/(P_{DC,PA}+P_{RFSoC}+P_{other})$。已有整板功耗中不能再重复叠加 DPD 核功耗。当前缺少完整供电数据，系统效率留空。

## 2. 论文方法如何迁移

Fernández 等使用 Algorithm 1 选择回退，Table I 汇总效率。[正式发表版](https://doi.org/10.1109/TGCN.2024.3405627)

论文先用 LS 拟合 PA 逆，再降低 IBO，使 EVM 与无 DPD 基线相同。本次保留这一回退选择思路，替换为 ADS OPA 与 Work3 R4 模态基函数，并加上 ACPR 不劣于基线及 PA DC 预算约束。

1. 512 个 QPSK 子载波，DC 留空，4 倍过采样，发射 OFDM 波形采用矩形符号。
2. 虚拟命令幅度 r=sin(theta)，映射到 0–75° ADS 单调支路，物理 RF 驱动幅度固定。这个相位映射是 demo 约定，尚未完成双路 RF 驱动标定。
3. ADS 功率和相位逆插值给出可行目标，再用 LS 拟合 R4：4 tap、每 tap 三次增益、每模态两个跨模态槽，共 36 复系数。训练、验证和测试种子独立。
4. A/D 的差模主多项式变换到 qd，qd 由差模独立计算；跨模态项继续使用 qc。B/C 共享 qc。A/B 并行，C/D 逐样点先共模后差模折叠求值。
5. R4 后增加固定模长投影和角度限幅，以满足固定幅度 ADS 模型的可行域；随后通过 OPA、信道和 EH。投影改变一般 R4 输出，旧硬件资源不包含此适配器。
6. 在验证集按 0.1 dB 步长选满足 EVM、ACPR、PA DC 约束的最小回退，独立测试集报告结果。没有进行接收 DC 最大化或全局最优搜索。

论文 SSPA 用 P=4、Q=7 多项式；这里改用 R4 和 OPA 可行逆目标，不能称为原论文数值复现。没有套用论文 2.7 dB 回退或表格效率。

## 3. 仿真结果

载频 3.5 GHz，距离 1 m，双端 0 dBi，所有接收 RF 进入 EH。采样率 1 MS/s；16 个符号、32768 个样点。

共同 PA DC 预算 21.324 W；Basic 初始回退 8.0 dB；DPD 选择 1.2 dB。回退是虚拟命令幅度尺度，不等于 ADS 实际 RF 输入功率回退。

| 方案 | PA效率 | EH效率 | PA×EH | PA DC/W | RX DC/μW | 含信道 DC/DC |
|---|---:|---:|---:|---:|---:|---:|
| Basic OFDM，初始回退 | 61.7266% | 28.4513% | 17.5620% | 6.7391 | 54.9872 | 0.0008159% |
| Basic OFDM，相同 PA DC | 67.2651% | 45.1361% | 30.3608% | 21.3174 | 300.7001 | 0.0014106% |
| A：独立状态并行 | 68.0568% | 45.4113% | 30.9055% | 21.3174 | 306.0947 | 0.0014359% |
| B：共享状态并行 | 68.0568% | 45.4113% | 30.9055% | 21.3174 | 306.0947 | 0.0014359% |
| C：共享状态折叠 SSMF | 68.0568% | 45.4113% | 30.9055% | 21.3174 | 306.0947 | 0.0014359% |
| D：独立状态折叠 | 68.0568% | 45.4113% | 30.9055% | 21.3174 | 306.0947 | 0.0014359% |

**相同 PA DC 下，DPD 的 PA×EH 提高 0.5447 个百分点，RX DC 提高 1.794%。** 与固定回退基线的更大差距伴随供电功率增长，不能全归因于 DPD。

A/B/C/D 最大 TX 复波形差 1.836e-14 sqrt(W)，浮点 PA/EH 效率一致。折叠自身不创造射频效率增益；定点误差和实际切换功耗另行评价。

| 方案 | 命令回退/dB | 波形EVM | ACPR/dBc |
|---|---:|---:|---:|
| Basic OFDM，初始回退 | 8.0000 | 22.5736% | -19.4572 |
| Basic OFDM，相同 PA DC | 0.9770 | 20.9270% | -21.1272 |
| A：独立状态并行 | 1.2000 | 20.8972% | -21.3245 |

验证集门限 EVM≤22.8305%，ACPR≤-19.3785 dBc；四组测试均满足。EVM 是最佳常数复增益对齐后的整段波形残差，不是解调子载波 EVM，也不是通信标准门限。

DPD 命令峰值限幅 26.54%，适配器角度限幅 3.39%。当前基线 EVM 限制较宽松，结果用于纯 WPT 初步比较，不能据此宣称高保真 OFDM 线性化。ACPR 只评价数值基带频谱，没有完整 RF 掩模及 DAC 镜像。

## 4. 上一版最小 demo

最小 demo 使用缓慢变化相位，不是 OFDM；SSMF 系数未拟合。只用于统一效率口径，不是同等波形优化基线。

| 最小demo | PA效率 | EH效率 | PA×EH | RX DC/μW | 含信道DC/DC |
|---|---:|---:|---:|---:|---:|
| bypass | 69.9494% | 45.0080% | 31.4828% | 312.5556 | 0.0014627% |
| ssmf | 69.9630% | 44.9996% | 31.4830% | 311.9084 | 0.0014627% |

## 5. RFSoC 功耗证据

原始 Work3/1015 routed OOC 报告：Vivado 2020.2、xczu28dr、无活动文件、Medium confidence。A/B 184.32 MHz，C/D 368.64 MHz，均为 737.28 MS/s 单支路吞吐。与当前 1 MS/s 浮点 demo 的采样率不同，不能作为本次板上实测功耗。

| 方案 | DSP | LUT | FF | 时钟/MHz | 核动态/W | 器件静态/W | OOC总片上/W | 整个RFSoC/板卡 |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| Basic OFDM | 无DPD核 | — | — | — | DPD增量为0 | 未测 | 未测 | 未知 |
| A | 448 | 13769 | 11086 | 184.32 | 1.137 | 1.095 | 2.231 | 未知 |
| B | 436 | 13654 | 10890 | 184.32 | 1.108 | 1.094 | 2.202 | 未知 |
| C | 228 | 8703 | 9872 | 368.64 | 1.635 | 1.099 | 2.735 | 未知 |
| D | 240 | 8853 | 10496 | 368.64 | 1.701 | 1.100 | 2.801 | 未知 |

功耗各分量独立四舍五入，分量之和可能与总量相差 0.001 W。

**C 比 A 少 49.1% DSP；旧报告中 B 动态功耗最低。** C 的 1.635 W 高于 B 的 1.108 W，不能由 DSP 减半推导 RFSoC 功耗减半。

OOC 不包含 RF-DAC/ADC、PS、DDR、OFDM/SCS、相位适配、接口和板上供电损耗。Basic 的 DPD 增量为 0 不意味着 RFSoC 功耗为 0。原 demo 可选 overhead 也不等于真实 RFSoC 功耗。

历史报告在 [硬件报告归档](../../Co_test/data/hardware_reports.zip) 的 Work3_DPD/1015/hardware/reports/experiment3/{A,B,C,D}/power_estimate.rpt。

## 6. 论文表格，仅作方法参照

| 论文方案 | PA效率 | EH效率 | PA×EH |
|---|---:|---:|---:|
| basic_ofdm | 19.9% | 43.4% | 8.6% |
| dpd | 26.7% | 42.9% | 11.4% |
| mu_law | 23.3% | 45.9% | 10.7% |
| dpd_mu_law | 31.8% | 45.5% | 14.5% |

论文 EH 在 RX=0 dBm 评价，PA×EH 标注 TX=30 dBm，省略传播损耗；未提供 RFSoC 功耗。本次 PA、载频、接收功率和函数均不同，两表数字不能直接解释为算法相对论文的提升。

## 7. 复现

在仓库根目录安装 [Python 依赖](../../Co_test/requirements.txt)，再运行以下命令。解析器从仓库中的 EEsof v4 数据读取 91 个扫角点，无需启动 ADS 或安装厂商器件模型。

```sh
python -m pip install -r Co_test/requirements.txt
python -B docs/ads_phase_sweep/scripts/compare_ofdm.py
python -B docs/ads_phase_sweep/scripts/run_demo.py
```

重跑输出位于 build/ads_phase_sweep/。两条脚本均支持 --output 指定目录。输入数据与冻结结果如下。

- [原始 ADS 3.5 GHz 固定驱动幅度扫角数据](data/final_version_outphasing_from_v8_3.5G.ds)
- [历史结果 JSON](results/comparison.json) · [效率 CSV](results/efficiency.csv) · [波形与系数 NPZ](results/waveforms_and_coefficients.npz) · [对比图](results/comparison.png)

历史 JSON 原样保留计算来源和当时的文件路径。复算脚本从本仓库解析输入。如有整板供电数据，可复制 [供电模板](board_power.template.json)，为各方案填瓦特数，再以 --board-power-file 参数传入。未知值保留 null。

现有 EH 为 915 MHz CW 曲线的静态替代模型，尚未在 3.5 GHz 重新匹配，也没有整流电路记忆。判断硬件总能效需要同条件整板功耗及适用频段 EH 数据；纯 WPT 最优设计还需要相同约束下的最佳 CW 对照。
