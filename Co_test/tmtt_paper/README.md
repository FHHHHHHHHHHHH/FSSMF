# 工作二 T-MTT 初稿与实验索引

[中文 Markdown 初稿](manuscript.md) · [英文矢量图与预览图](figures/) · [表格与原始结果](data/) · [复现脚本](scripts/)

初稿按给定大纲写成六节，包含图 1–10、补图 S1、表 I–VI 和 13 条可查文献。论文正文、标题与图注为中文，图中文字为英文。早期行为模型、当前冷态 OPA、独立 ADS 试验以及布线后功耗证据均保留各自的激励、运行条件与统计口径。

## 论文图表与数据

| 大纲项目 | 初稿中的内容 | 依据 |
|---|---|---|
| Fig. 1、4 | 通信/收能系统对比和实际共享状态 R4 数据流 | [图 1](figures/fig01_swipt_architecture.pdf) · [图 4](figures/fig04_shared_state_operator.pdf) |
| Fig. 2、3、8 | AB/C 导通与回退特性、8 W 等输出等高线、同协议 AM/AM、AM/PM 与 PSD | [模型、图注、数据与热敏感性](rf_evidence.md) |
| Fig. 5、Table I–II | 候选算子规模、历史行为模型与冷态 OPA 的线性化、逐级定点、仿射变换实验 | [数字算子证据](operator_evidence.md) |
| Fig. 6、7、10、Table III–IV | 真实 RTL 数据流和调度、A–D 布线资源、中间吞吐与同钟 SAIF、等采集负载的供电预算 | [硬件与供电证据](hardware_evidence.md) |
| 图 9、表 V | Fernández 等 [1] 的 SSPA 与非对称 OPA，在 0.4–2.4 W 六档实际平均发射功率下的六方案对照 | [文献模型口径](fernandez_model.md) · [功率与 EVM 等汇总](data/fernandez_system_summary.csv) · [SINR、BER 与收能](data/fernandez_system_split.csv) · [实验清单](data/fernandez_system_manifest.json) |
| 补图 S1 | 同一 OPA 内的两条理想参考轨迹与两组冻结 R4，在 0.4–2.4 W 的等输出消融 | [等输出图](figures/fig11_opa_matched_output.pdf) · [实验与分档拟合](opa_matched_evidence.md) |
| Table VI | 已核实的相关文献及其拓扑、采样率、资源和功耗边界 | [文献对标](literature_evidence.md) · [题录和数值溯源](data/literature_sources.json) |
| Fig. 11（待实测） | 集成台架照片、仪器与标定平面、射频和电源轨测量 | 原项目资料支持数字核验证，完整 RFSoC–OPA–整流器链路仍需现场记录 |

## 本轮补跑的实验

1. 在三条留出 OFDM 记录上重算当前冷态 OPA 的复数输出和频谱。构建两张带连续漏压掩膜的相位切片，复核等幅和最小漏极 DC 候选点均达到 8 W。用固定定点驱动求解慢热稳态，量化已有经验降额参数的影响。
2. 对冻结的 8,192 个训练命令测试 \(q_c\) 与 \(\xi=2q_c-1\) 的回归矩阵条件数、系数动态范围、浮点等价性及逐级量化误差。现有 RTL 使用 \(q_c\)。
3. 利用现有布线检查点与原波形补跑三次 368.64 MS/s 的 XSim 和 Vivado SAIF 回放。B 在 184.32 MHz 下估计 0.937 W。C 在 368.64 MHz 下估计 1.295 W，在相同 184.32 MHz 下估计 0.809 W。每次回放对 2,176 对双路样本逐字核对，采集窗口为同一段 2,048 对逻辑样本。
4. 以 Fernández 等 [1] 的无记忆 SSPA 方程及有限阶一维 DPD 替换早期关辅助路的模型代理，重跑 0.4–2.4 W 六档实际平均发射功率、30 dB 链路损耗的六方案对照。每组包括三个波形、12 档功率分裂和每条记录 64 次噪声实现。
5. 用冻结的混合 R4 在 25、30、40 dB 三个链路损耗下运行有限集合 Dinkelbach 选择，并用全枚举和留出数据交叉核对。三个条件均选中 −10 dBFS，最大效率与最大收能候选在该测试网格内重合。

## 大纲中的待验证结论

- 免除 \(\mu\)-law 解扩器会移除这一处理环节的噪声增益。相同发射功率下，在三个 OFDM 记录上计算的首阶解扩噪声倍率为 1.049–1.095，实际 SINR 还取决于 PA 输出失真和收发设置。初稿给出了 Jacobian、有效 SINR 与 BER 的定义。
- 53.50% DE 来自冷态 OPA 的定点拟合，约为 2.76 W 平均输出。历史约 −36 dBc 的 ACPR 来自另一 PA 行为模型、周期测试波形与频谱口径。冷态模型 18/14 定点 R4 的 Welch ACPR 为 −20.014 dBc。
- 14.5% 是 Fernández 等论文在其 PA、发射及接收功率条件下报告的 PA×EH 乘积。外文数据、当前六组等发射功率结果、ADS 固定幅扫描和等接收功率供电账本各自有不同参考面。
- 新版对照把文献的归一化饱和幅度映射为 20 W 渐近饱和射频功率。40 W 只是采用文献常流 Class-A 口径后的直流代理。SSPA 的真实漏极曲线和端口增益需要独立标定，因此表 V 的 SSPA PAE 留空。
- 端到端分式试验只选已拟合算子的命令功率点。带频谱及线性度约束的分式系数训练仍需验证。器件热时间常数、整流动态和整板功耗也需要实验校准。
- FPGA 功耗来自 Vivado 布线后估计。满吞吐的折叠节省 DSP，同时增加当前调度的核动态功耗。不同吞吐率沿用相同归一化样本，供电边界和共同开销见[硬件与供电证据](hardware_evidence.md)。
- 大纲的 Rehman / SCALE-X 2026 暂无可唯一核实的题录。Table VI 使用已核实的 Dusari 等双级 GMP RFSoC 论文作近期参照。

## 复现

依赖见 [Co_test 依赖](../requirements.txt)。从本目录执行下列命令。历史结果、源波形、系数和检查点均随仓库提供。硬件回放使用 Vivado/XSim 2020.2，可通过 hardware_mid_replay.py 的 --vivado 参数指定本机安装目录。

~~~powershell
python -B scripts/rf_figures.py
python -B scripts/operator_study.py
python -B scripts/hardware_mid_replay.py
python -B scripts/hardware_mid_replay.py --same-clock
python -B scripts/hardware_figures.py
python -B scripts/opa_matched_power.py
python -B scripts/system_fernandez_sweep.py
python -B scripts/paper_figures.py
~~~

正文图 1–10 和补图 S1 均有英文矢量 PDF 与 PNG，Markdown 嵌入同名 PNG。旧的 [0.4 W 关断辅路代理数据](data/system_six.csv) 保留供溯源。其脚本生成的 OPA-only 分式选点仍独立引用。[原等 OFDM 输入与等 PA 端口 RF 输入扫描](../tmtt_ofdm_sweep/README.md)
