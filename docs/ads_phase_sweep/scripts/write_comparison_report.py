"""Generate a Chinese research note directly from the saved numerical results."""
from pathlib import Path


def write_report(result, output):
    output = Path(output)
    cases = result["cases"]
    same_dc = result["controls"]["basic_same_pa_dc"]
    hardware = result["hardware_reference"]["architectures"]
    def link(path, label):
        return f"[{label}](<{Path(path).name}>)"
    fence = chr(96)*3
    lines = [
        "# Basic OFDM 与 Work3 A/B/C/D DPD：OPA–EH 效率及功耗",
        "",
        "本表来自固定驱动幅度 ADS 扫角数据的 Python 浮点仿真。A/B/C/D 对应四种模态实现。",
        "",
        "## 1. 效率口径",
        "",
        r"$$\eta_{PA}=\frac{\overline P_{RF,Tx}}{\overline P_{DC,PA}},\quad\eta_{EH}=\frac{\overline P_{DC,Rx}}{\overline P_{RF,Rx}}.$$",
        "",
        r"$$\eta_{PA\times EH}=\eta_{PA}\eta_{EH},\quad\eta_{DC/DC}=\eta_{PA}\eta_{ch}\eta_{EH}.$$",
        "",
        "效率均为平均功率之比，不是瞬时效率的算术平均。PA 采用 drain efficiency，PA 射频驱动功率不在 PA 供电分母中。",
        "",
        r"有完整供电数据时：$\eta_{system}=P_{DC,Rx}/(P_{DC,PA}+P_{RFSoC}+P_{other})$。已有整板功耗中不能再重复叠加 DPD 核功耗。当前缺少完整供电数据，系统效率留空。",
        "",
        "## 2. 论文方法如何迁移",
        "",
        "文献采用 Algorithm 1 选择回退，Table I 汇总效率。[正式发表版](https://doi.org/10.1109/TGCN.2024.3405627)",
        "",
        "论文先用 LS 拟合 PA 逆，再降低 IBO，使 EVM 与无 DPD 基线相同。本次保留这一回退选择思路，替换为 ADS OPA 与 Work3 R4 模态基函数，并加上 ACPR 不劣于基线及 PA DC 预算约束。",
        "",
        "1. 512 个 QPSK 子载波，DC 留空，4 倍过采样，发射 OFDM 波形采用矩形符号。",
        "2. 虚拟命令幅度 r=sin(theta)，映射到 0–75° ADS 单调支路，物理 RF 驱动幅度固定。这个相位映射是 demo 约定，尚未完成双路 RF 驱动标定。",
        "3. ADS 功率和相位逆插值给出可行目标，再用 LS 拟合 R4：4 tap、每 tap 三次增益、每模态两个跨模态槽，共 36 复系数。训练、验证和测试种子独立。",
        "4. A/D 的差模主多项式变换到 qd，qd 由差模独立计算；跨模态项继续使用 qc。B/C 共享 qc。A/B 并行，C/D 逐样点先共模后差模折叠求值。",
        "5. R4 后增加固定模长投影和角度限幅，以满足固定幅度 ADS 模型的可行域；随后通过 OPA、信道和 EH。投影改变一般 R4 输出，旧硬件资源不包含此适配器。",
        "6. 在验证集按 0.1 dB 步长选满足 EVM、ACPR、PA DC 约束的最小回退，独立测试集报告结果。没有进行接收 DC 最大化或全局最优搜索。",
        "",
        "论文 SSPA 用 P=4、Q=7 多项式；这里改用 R4 和 OPA 可行逆目标，不能称为原论文数值复现。没有套用论文 2.7 dB 回退或表格效率。",
        "",
        "## 3. 仿真结果",
        "",
        f"载频 3.5 GHz，距离 {result['configuration']['distance_m']:g} m，双端 0 dBi，所有接收 RF 进入 EH。采样率 1 MS/s；{result['configuration']['symbols']} 个符号、{result['configuration']['symbols']*2048} 个样点。",
        "",
        f"共同 PA DC 预算 {result['configuration']['pa_dc_budget_w']:.3f} W；Basic 初始回退 {result['configuration']['baseline_command_backoff_db']:.1f} dB；DPD 选择 {result['selection']['backoff_db']:.1f} dB。回退是虚拟命令幅度尺度，不等于 ADS 实际 RF 输入功率回退。",
        "",
        "| 方案 | PA效率 | EH效率 | PA×EH | PA DC/W | RX DC/μW | 含信道 DC/DC |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    rows = [("Basic OFDM，初始回退", cases["basic_ofdm"]), ("Basic OFDM，相同 PA DC", same_dc)]
    rows += [(a+"："+label, cases[a]) for a, label in [("A", "独立状态并行"), ("B", "共享状态并行"), ("C", "共享状态折叠 SSMF"), ("D", "独立状态折叠")]]
    for name, r in rows:
        lines.append(f"| {name} | {100*r['eta_pa']:.4f}% | {100*r['eta_rectifier']:.4f}% | {100*r['eta_pa_times_eh']:.4f}% | {r['pa_dc_w']:.4f} | {1e6*r['rx_dc_w']:.4f} | {100*r['eta_dc_to_dc']:.7f}% |")
    lines += [
        "",
        f"**相同 PA DC 下，DPD 的 PA×EH 提高 {result['controls']['dpd_pa_times_eh_gain_percentage_points_at_same_pa_dc']:.4f} 个百分点，RX DC 提高 {100*result['controls']['dpd_rx_dc_relative_gain_at_same_pa_dc']:.3f}%。** 与固定回退基线的更大差距伴随供电功率增长，不能全归因于 DPD。",
        "",
        f"A/B/C/D 最大 TX 复波形差 {result['architecture_max_tx_error_sqrt_w']:.3e} sqrt(W)，浮点 PA/EH 效率一致。折叠自身不创造射频效率增益；定点误差和实际切换功耗另行评价。",
        "",
        "| 方案 | 命令回退/dB | 波形EVM | ACPR/dBc |",
        "|---|---:|---:|---:|",
    ]
    for name, r in rows[:3]:
        lines.append(f"| {name} | {r['command_backoff_db']:.4f} | {r['waveform_evm_percent']:.4f}% | {r['acpr_worst_dbc']:.4f} |")
    lines += [
        "",
        f"验证集门限 EVM≤{result['selection']['evm_limit_percent']:.4f}%，ACPR≤{result['selection']['acpr_limit_dbc']:.4f} dBc；四组测试均满足。EVM 是最佳常数复增益对齐后的整段波形残差，不是解调子载波 EVM，也不是通信标准门限。",
        "",
        f"DPD 命令峰值限幅 {100*cases['C']['command_peak_clipped_fraction']:.2f}%，适配器角度限幅 {100*cases['C']['phase_adapter_angle_clipped_fraction']:.2f}%。当前基线 EVM 限制较宽松，结果用于纯 WPT 初步比较，不能据此宣称高保真 OFDM 线性化。ACPR 只评价数值基带频谱，没有完整 RF 掩模及 DAC 镜像。",
        "",
        "## 4. 上一版最小 demo",
        "",
        "最小 demo 使用缓慢变化相位，不是 OFDM；SSMF 系数未拟合。只用于统一效率口径，不是同等波形优化基线。",
        "",
        "| 最小demo | PA效率 | EH效率 | PA×EH | RX DC/μW | 含信道DC/DC |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for name, r in result["minimum_demo_same_distance"].items():
        lines.append(f"| {name} | {100*r['eta_pa']:.4f}% | {100*r['eta_rectifier']:.4f}% | {100*r['eta_pa_times_eh']:.4f}% | {1e6*r['rx_dc_w']:.4f} | {100*r['eta_dc_to_dc']:.7f}% |")
    lines += [
        "",
        "## 5. RFSoC 功耗证据",
        "",
        "原始 Work3/1015 routed OOC 报告：Vivado 2020.2、xczu28dr、无活动文件、Medium confidence。A/B 184.32 MHz，C/D 368.64 MHz，均为 737.28 MS/s 单支路吞吐。与当前 1 MS/s 浮点 demo 的采样率不同，不能作为本次板上实测功耗。",
        "",
        "| 方案 | DSP | LUT | FF | 时钟/MHz | 核动态/W | 器件静态/W | OOC总片上/W | 整个RFSoC/板卡 |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---|",
        "| Basic OFDM | 无DPD核 | — | — | — | DPD增量为0 | 未测 | 未测 | 未知 |",
    ]
    for arch, h in hardware.items():
        lines.append(f"| {arch} | {h['dsp']} | {h['lut']} | {h['ff']} | {h['target_clock_mhz']:.2f} | {h['dynamic_w']:.3f} | {h['device_static_w']:.3f} | {h['ooc_total_on_chip_w']:.3f} | 未知 |")
    lines += [
        "",
        "功耗各分量独立四舍五入，分量之和可能与总量相差 0.001 W。",
        "",
        "**C 比 A 少 49.1% DSP；旧报告中 B 动态功耗最低。** C 的 1.635 W 高于 B 的 1.108 W，不能由 DSP 减半推导 RFSoC 功耗减半。",
        "",
        "OOC 不包含 RF-DAC/ADC、PS、DDR、OFDM/SCS、相位适配、接口和板上供电损耗。Basic 的 DPD 增量为 0 不意味着 RFSoC 功耗为 0。原 demo 可选 overhead 也不等于真实 RFSoC 功耗。",
        "",
        "原始报告：",
        "",
    ]
    for arch, h in hardware.items():
        lines.append(f"- {arch} 的历史功耗报告位于 {h['source']}。")
    lines += ["", "## 6. 论文表格，仅作方法参照", "", "| 论文方案 | PA效率 | EH效率 | PA×EH |", "|---|---:|---:|---:|"]
    for name, v in result["paper_table_I_reference"].items():
        lines.append(f"| {name} | {v[0]:.1f}% | {v[1]:.1f}% | {v[2]:.1f}% |")
    lines += [
        "",
        "论文 EH 在 RX=0 dBm 评价，PA×EH 标注 TX=30 dBm，省略传播损耗；未提供 RFSoC 功耗。本次 PA、载频、接收功率和函数均不同，两表数字不能直接解释为算法相对论文的提升。",
        "",
        "## 7. 复现",
        "",
        fence+"powershell",
        "python -B docs/ads_phase_sweep/scripts/compare_ofdm.py",
        fence,
        "",
        f"输出：{link(output/'comparison.json', 'JSON')}；{link(output/'efficiency.csv', 'CSV（效率为0–1比值）')}；{link(output/'waveforms_and_coefficients.npz', '波形及系数')}；{link(output/'comparison.png', '对比图')}。",
        "",
        "有整板功耗后，复制 board_power.template.json，为各方案填瓦特数，以 --board-power-file 参数运行。未知值保留 null，不填 0。估计值需注明估计；所有方案使用同一供电边界。",
        "",
        "现有 EH 为 915 MHz CW 曲线的静态替代模型，尚未在 3.5 GHz 重新匹配，也没有整流电路记忆。判断硬件总能效需要同条件整板功耗及适用频段 EH 数据；纯 WPT 最优设计还需要相同约束下的最佳 CW 对照。",
        "",
    ]
    path = output/"对比说明.md"
    path.write_text("\n".join(lines), encoding="utf-8")
    return path
