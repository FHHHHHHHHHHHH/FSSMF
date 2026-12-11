# 相同输入功率下的非对称 OPA 效率对比

主图回答同一个 OFDM 信号进入四种驱动方案时，PA 各自输出多少 RF、消耗多少漏极直流，以及相应的 DE 和 PAE。补充图把输入参考面放到两路 PA 的射频端口。两图中的输出均由 OPA 对实际双支路驱动逐样点求解。

| 输入参考面 | 相同的量 | 曲线数据 | 三条测试记录的明细 | 期刊图 |
|---|---|---|---|---|
| OFDM 基带命令 | 每个种子、每个档位的整条复样本序列 | [plot_data.csv](plot_data.csv) | [by_record.csv](by_record.csv) | [矢量 PDF](tmtt_ofdm_power.pdf) · [600 dpi PNG](tmtt_ofdm_power.png) |
| PA 两路射频端口 | 两路 RF 输入之和的记录平均值 | [rf_input_plot_data.csv](rf_input_plot_data.csv) | [rf_input_by_record.csv](rf_input_by_record.csv) | [矢量 PDF](tmtt_rf_input_power.pdf) · [600 dpi PNG](tmtt_rf_input_power.png) |

## 四条曲线

| CSV 中的 method | 施加到 OPA 的两路驱动 |
|---|---|
| balanced_direct | 等幅、40° 差相的参考逆轨迹，附公共相位补偿 |
| mixed_direct | 上一轮在安全平滑轨迹族中选定的混合模式参考逆轨迹，两路幅度和差相随包络变化 |
| balanced_r4 | 用等幅参考训练的 F_SSMF，读取已保存的 balanced_R4.npz |
| mixed_r4 | 用混合参考训练的 F_SSMF，读取已保存的 R4.npz |

两个 F_SSMF 采用相同的 R4 结构、36 个复系数、四抽头、18 位系数及 Horner 增益（14 位小数）、Q1.15 输入输出和折叠求值顺序。两组系数在所有功率档位保持冻结，每条记录从零历史开始。参考轨迹沿用相同 OPA 标定；混合轨迹在原校准集上同时被最低平均漏极供电和最低含驱动级供电两个目标选中。[原联调配置](../results/run_manifest.json)

## 激励与功率定义

- 复用种子 8101、8102、8103 的三条留出 OFDM 波形，每条 4,096 点、四个 1,024 点符号、28 个有效 QPSK 子载波，采样率 737.28 MS/s。每条波形先归一到单位 RMS，再按所需平均功率缩放。PAPR 分别为 7.90、8.18 和 9.07 dB。
- 主图的横轴为 $10\log_{10}\langle|x|^2\rangle$ dBFS，满幅复命令定义为 $|x|=1$。从 −30 到 −9.5 dBFS 每 0.5 dB 一档，再加入 −9.1 dBFS，共 43 档。最高 PAPR 记录在最后一档的峰值为 0.996，仍处于命令域内。满幅期望输出为 20 W，输出目标波形为 $\sqrt{20}\,x$，其实际跟踪误差单独导出。
- 补充图按 $10\log_{10}[1000\langle P_{in,1}+P_{in,2}\rangle]$ dBm 扫描，其中功率以 W 计。三个种子和四种方法的共同可达输入区间约为 −0.029 至 19.184 dBm，取其中 0～19 dBm 的 20 个整数档。每个种子、每种方法仅调进入驱动算子的 OFDM 命令电平，使端口总输入达到目标。最大全记录匹配误差为 $2.77\times10^{-6}$ dB。两路已生成的驱动直接送入 OPA。
- 每个绘图点汇集三条等长记录的全部 12,288 个样本。若以 $\langle\cdot\rangle$ 表示全样本平均，则 $P_{out}=\langle|y_{PA}|^2\rangle$，$P_{DC}=28\langle I_{DC,1}+I_{DC,2}\rangle$，$DE=100P_{out}/P_{DC}$，$PAE=100(P_{out}-P_{in})/P_{DC}$。$P_{in}$ 为两支路平均 RF 输入总和。直流功率图统计两个 PA 漏极的供电。

## 读数与适用区间

**在 −10 dBFS 相同 OFDM 输入下**，两种定点 R4 的实际平均输出仅相差约 3.4 mW。此处可以直接观察到混合轨迹在输出接近时节省漏极供电。

| 方法 | 实际总 RF 输入 / dBm | 平均合路输出 / W | DE / % | PAE / % | 漏极 DC / W |
|---|---:|---:|---:|---:|---:|
| 等幅参考直驱 | 18.967 | 2.000 | 44.22 | 42.48 | 4.523 |
| 混合参考直驱 | 17.902 | 2.000 | 47.92 | 46.44 | 4.174 |
| 等幅参考 F_SSMF | 18.985 | 2.006 | 44.56 | 42.80 | 4.503 |
| 混合参考 F_SSMF | 17.910 | 2.010 | 48.81 | 47.31 | 4.117 |

**在 19 dBm 相同 PA 端口输入下**，等幅与混合 F_SSMF 的 DE 分别为 44.59% 和 51.29%，实际平均输出分别为 2.011 W 和 2.353 W，漏极供电分别为 4.511 W 和 4.587 W。此处混合 F_SSMF 的效率增益伴随更高的射频输出和略高的绝对漏极功耗。

深回退处还应结合输出跟踪精度。在 −30 dBFS，目标为 0.0200 W，混合参考直驱输出 0.0200 W，混合 F_SSMF 输出 0.0755 W、固定目标 NMSE 为 +0.84 dB。该点的两条 DE 曲线对应明显不同的射频输出。主扫描各方案的全记录平均输出覆盖 0.0200～2.4689 W，单样点最高输出 20.509 W。三条记录中均未出现负漏压、支路输入超过 1 W 或定点饱和。最高输入档有一个混合 R4 记录最低漏压为 0.4484 V，略低于构造参考轨迹时使用的 0.45 V 设计裕量。图中为冷态、准静态 OPA 模型结果。

## 数据列与复现

两个汇总 CSV 均为长表。按 method 选取四组曲线，以文件对应的输入功率列为横轴。pout_w、pout_dbm、de_pct、pae_pct、pdc_w 分别给出合路输出、效率和漏极供电；pin1_w、pin2_w、pin_w、pin_dbm 给出两支路及合计的真实 RF 输入。target_pout_w、output_nmse_db 可用于判断目标跟踪误差。逐记录文件保留 seed、输入峰值、最低漏压、支路峰值和越界计数。[原始波形与系数指纹](sweep_manifest.json)

在本目录运行，依赖沿用 [Co_test/requirements.txt](../requirements.txt)。

```powershell
python -B simulate_sweep.py
python -B simulate_rf_input.py
python -B verify_sweep.py --all
```

前两个命令分别生成对应的两份 CSV、矢量 PDF 和 PNG。只修改图形样式时，执行 `python -B plot_sweep.py` 和 `python -B plot_sweep.py --rf-input` 无需重新运行 OPA。完整复核覆盖 756 组方法、输入档位与种子的组合，共 3,096,576 个双支路样本，以及 2,268 个原版标量 OPA 工作点。

**English figure captions**

**Fig. 1.** Simulated response of the asymmetric AB/C Chireix OPA versus mean OFDM baseband input power. At each power level, the direct reference drives and their fixed-point F-SSMF approximations use identical OFDM samples. Each point aggregates three held-out records. Markers indicate a subset of the simulated input levels.

**Fig. 2.** Simulated OPA response at matched total RF input power at the two PA ports. The OFDM command level is adjusted separately for each method and record to reach the specified port input power. The combined RF output power is obtained from the model at each operating point.
