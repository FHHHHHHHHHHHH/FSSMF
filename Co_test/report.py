"""Generate the research summary from this run's CSVs and checked routed evidence."""
import csv
import json
import os
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def median_for(rows, case, field):
    return median(float(r[field]) for r in rows if r["case"] == case)


def plot(out, paths, tests, current, points):
    teal, blue, orange = "#007267", "#365b85", "#b95924"
    fig, axes = plt.subplots(2, 2, figsize=(10.6, 7.2), constrained_layout=True)
    for name, label, color in [("balanced","Equal drive",blue),("min_supply","Mixed drive",teal)]:
        rows = [r for r in paths if r["reference"] == name]
        watts = [float(r["target_rf_w"]) for r in rows]
        axes[0,0].plot(watts, [float(r["de_pct"]) for r in rows], lw=2, label=label, color=color)
        if name == "min_supply":
            for branch, style in [(1, "-"),(2, "--")]:
                axes[0,1].plot(watts, [float(r[f"pin{branch}_w"]) for r in rows], style,
                               lw=2,color=(teal,orange)[branch-1],label=("AB main","C auxiliary")[branch-1])
    pt = [r for r in points if r["objective"]=="min_pa"]
    axes[0,0].scatter([float(r["target_rf_w"]) for r in pt], [float(r["de_pct"]) for r in pt],
                      s=19, color=orange, label="Pointwise PA-DC search", zorder=3)
    axes[0,0].set(ylabel="Drain efficiency (%)", xlabel="Target RF output (W)",title="Equal-output reference trajectories")
    axes[0,1].set(ylabel="Branch RF input (W)", xlabel="Target RF output (W)",title="Selected mixed-mode drive")
    cases = ["R4_12_8", "R4_14_10", "R4_18_12", "R4_18_14", "R4_20_14", "R4_float"]
    for seed in sorted({r["seed"] for r in tests}):
        rows = {r["case"]: r for r in tests if r["seed"]==seed}
        axes[1,0].plot(range(len(cases)), [float(rows[name]["out_nmse_db"]) for name in cases],
                       "o-", lw=1.4, ms=4, label=seed)
    axes[1,0].set_xticks(range(len(cases)), ["12/8","14/10","18/12","18/14","20/14","Float"])
    axes[1,0].set(ylabel="Output NMSE (dB)", xlabel="Coefficient bits / fractional bits",
                  title="Fixed-target error on held-out records")
    if current:
        for j,(arch, label, color) in enumerate([("B","B parallel",blue),("C","C folded",teal)]):
            by_rate = {r["rate"]:r for r in current if r["architecture"]==arch}
            values = [float(by_rate[rate]["core_dyn_w"]) for rate in ("low","high")]
            bars = axes[1,1].bar(np.arange(2)+.33*(j-.5),values,.33,label=label,color=color)
            axes[1,1].bar_label(bars, fmt="%.3f", padding=2, fontsize=8)
        threshold = float(current[0]["breakeven_core_w"])
        axes[1,1].axhline(threshold,ls="--",color=orange,label="Equal-harvest break-even")
        axes[1,1].set(xticks=[0,1],xticklabels=["1 MS/s","737.28 MS/s"], ylabel="Dynamic power (W)",
                      title="Routed core with this record's SAIF")
        axes[1,1].margins(y=.15)
    else:
        names = ["FIR","R0","R2","M1","R4","FULL"]
        axes[1,1].bar(names,[median_for(tests,n+"_float","out_nmse_db") for n in names],color=blue)
        axes[1,1].set(ylabel="Median NMSE (dB)",title="Floating-point model structures")
    for ax in axes.flat:
        ax.grid(axis="y",alpha=.20)
        ax.spines[["top","right"]].set_visible(False)
        if ax.get_legend_handles_labels()[0]:
            ax.legend(fontsize=8)
    fig.savefig(out/"joint_results.png",dpi=180)
    plt.close(fig)


def write_report(out):
    out = Path(out)
    cfg = read_json(out/"run_manifest.json")
    tests = read_csv(out/"test_metrics.csv")
    paths = read_csv(out/"reference_trajectories.csv")
    points = read_csv(out/"pointwise_reference.csv")
    fixed = read_csv(out/"fixed_point.csv")
    root_link = Path(os.path.relpath(HERE,out)).as_posix()
    current = read_csv(out/"energy_current.csv") if (out/"energy_current.csv").exists() else []
    axes = read_json(HERE/"data/hardware_profiles.json")["abcd"]
    audit = read_json(out/"opa_audit.json")
    plot(out, paths, tests, current, points)
    def med(case, field):
        return median_for(tests, case, field)
    def metric_row(name, label):
        return "| "+label+" | "+" | ".join(f"{med(name,k):.3f}" for k in (
            "tx_rf_w","pa_dc_w","de_pct","pae_pct","out_nmse_db","evm_pct"))+" |"

    r4, bal = "R4_18_14", "balanced_R4_18_14"
    chosen = [r for r in tests if r["case"]==r4]
    nmse = med(r4,"out_nmse_db")
    dif_de = med(r4,"de_pct")-med(bal,"de_pct")
    nmse_diff = nmse-med(bal,"out_nmse_db")
    law = cfg["selected_laws"]["min_supply"]
    law_same = law == cfg["selected_laws"]["min_pa"]
    n = sum(int(r["n"]) for r in chosen)
    peak = cfg["peak_target_w"]
    text = [
        "# 非对称 OPA 与基态共享预失真联调结果","",
        f"在三条独立 OFDM 记录上，同一个 36 复系数 R4、相同的 18/14 定点格式与目标波形下，"
        f"把等幅参考换为混合模式参考，模型预测的 DE 中位数变化 {dif_de:+.2f} 个百分点，"
        f"固定目标输出 NMSE 变化 {nmse_diff:+.2f} dB。下表每项先按整条记录求值，再取三条记录的中位数。","",
        "| 配置 | 发射 RF / W | 漏极 DC / W | DE / % | PAE / % | 输出 NMSE / dB | 固定参考 EVM / % |",
        "|---|---:|---:|---:|---:|---:|---:|",
        metric_row("linear_equal_drive","等幅直驱，满幅点共相位校准"),
        metric_row("balanced_inverse","等幅等角参考逆"),
        metric_row("supply_inverse","混合模式参考逆"),
        metric_row(bal,"等幅参考拟合 R4，18/14"),
        metric_row("R4_float","混合模式 R4，浮点"),metric_row(r4,"混合模式 R4，18/14"),"",
        "DE 取射频输出能量与漏极供电能量之比。PAE 的分子扣除两路射频输入能量。NMSE、EVM 使用同一固定绝对复目标，不对 PA 输出再拟合增益。"
        "等幅直驱的实际发射功率偏离目标幅度，等输出参照应读两条参考逆；部署比较应读两条 R4。","",
        "![参考轨迹、分支驱动、定点误差与功耗](joint_results.png)","",
        "## OPA 合理性与工作域","",
        "AB/C 偏置与截断导通给出主路静耗、辅路截止和开启。载频三端口约化保留两路相互加载，膝点修正后的同一电流波形同时给出直流与基波。"
        f"批量实现与原版 opa() 在 {audit['reference_points']} 个默认点的最大输出功率差为 "
        f"{audit['max_abs_scalar_errors']['pout_w']:.2e} W，另有 {audit['custom_reference_points']} 个改变热态、拓扑或参考电平的检验点。"
        "在两支路各 1 W 的标定下，+40° 给出 27.892 W、DE 65.03%；反向 −40° 的最小漏压为 −3.143 V，应排除。","",
        "求解器收敛与能量闭合只能检验自洽性。参数尚缺独立器件负载牵引和调制实测校准。本次固定冷态，采用单基波、128 点载波积分及固定电纳；热状态递推、宽带色散与整流记忆对波形的影响均未纳入。"
        f"[模型审计与复现实验]({root_link}/model_audit.md)","",
        "## 最优参考与拟合","",
        f"归一化满幅对应 {peak:g} W，各测试记录的目标峰值为 {0.95**2*peak:g} W。"
        f"在 {cfg['searched_laws']} 条平滑驱动律中，{cfg['feasible_laws']} 条可从零连续覆盖满幅，设计网格最小漏压留出 0.45 V。"
        "在同一目标包络下，接收端的参考 RF 波形已固定；对给定驱动效率与固定数字开销，最小化平均漏极与驱动级供电就等价于最大化该参考的端到端效率。","",
        f"以 t 表示驱动扫幅量，选中支路幅度（相对各自满驱）为 {law['main_full']:.2f} t 与 "
        f"{law['aux_full']:.2f} t^{law['aux_exponent']:.2f}，φ₁−φ₂ 在 t=0 到 1 时从 "
        f"{law['angle_low_deg']:g}° 线性变化到 {law['angle_high_deg']:g}°。"
        +("校准集平均漏极 DC 与含驱动 DC 两个目标选中了同一条平滑律。" if law_same else "两个供电目标的最优平滑律不同，最终算子拟合含驱动 DC 的解。")
        +"实际参考按输出幅度反查 t，并同时补偿功放输出相位。","",
        "原文式（2-38）还按十个目标功率分别做多起点等输出优化。它可单独选择每个功率点的两路幅度和差相，解的连续性与可拟合性由另一问题决定。表中列出最高目标点，用来量化平滑参考的供电代价。","",
        "| 逐点目标 | 输出 / W | 最好可行供电 / W | 同功率平滑律 / W | 差额 / W |",
        "|---|---:|---:|---:|---:|"]
    for row in points[-2:]:
        objective = "漏极 DC" if row["objective"]=="min_pa" else "漏极＋驱动级 DC"
        text.append(f"| {objective} | {float(row['target_rf_w']):.3f} | {float(row['best_objective_w']):.4f} | "
                    f"{float(row['smooth_objective_w']):.4f} | {float(row['saved_vs_smooth_w']):.4f} |")
    text += ["","平滑律按有限候选族取优，逐点解按多起点搜索取优。训练、校准、选岭参数和最终测试使用各自的数据；"
             "系数直接拟合两路复驱动。在固定目标和同一组标签下比较结构，所有模型每条记录按零历史启动。","",
             "| 浮点结构 | 复系数 | 双路驱动 NMSE / dB | 经 OPA 后 NMSE / dB |",
             "|---|---:|---:|---:|"]
    for name in ("FIR","R0","R2","M1","R4","FULL"):
        case = name+"_float"
        text.append(f"| {name} | {cfg['models'][name]['coefficient_count']} | {med(case,'drive_nmse_db'):.2f} | {med(case,'out_nmse_db'):.2f} |")
    text += ["","M1 保留一个抽头及相同跨模态槽位。本轮 OPA 没有电学记忆，表中四抽头的结果不构成宽带记忆补偿的实测证据。"
             "FULL 的系数范围和定点代价需单独评估。","",
             "## 定点位宽和硬件消融","",
             "在幅度为 0.5 的两路命令上令 c=(u₁+u₂)/2，d=(u₁−u₂)/2，则 q_c=4|c|²、q_d=4|d|² 且 q_c+q_d=1。"
             "差模增益用 q_d=1−q_c 重展开后，两模态共享 q_c 及其幂次，预失真后的 PA 驱动仍可变幅。"
             f"三条测试记录上，互补恒等式的最大绝对误差为 {max(float(r['max_complement_error']) for r in fixed):.2e}；"
             f"两种浮点状态表示的最大支路驱动差为 {max(float(r['independent_float_drive_max_error']) for r in fixed):.2e}。"
             "B 和 C 使用相同的 36 个系数与定点算术。C 在相邻时隙分别计算共模及差模，再作加减以重构两路驱动。","",
             "| 系数及 Horner 总位/小数位 | 输出 NMSE / dB | 相对浮点变化 / dB | B/C 不同复数字数 |",
             "|---|---:|---:|---:|"]
    for fmt in ("12_8","14_10","18_14","18_12","20_14"):
        case = "R4_"+fmt
        errors = sum(int(r["bc_mismatched_complex_words"]) for r in fixed if r["case"]==case)
        value = med(case,"out_nmse_db")
        text.append(f"| {fmt.replace('_','/')} | {value:.3f} | {value-med('R4_float','out_nmse_db'):+.3f} | {errors} |")
    text += ["",f"18/14 在 {n:,} 个双支路测试样本上的最低连续漏压为 {min(float(r['min_vds_v']) for r in chosen):.3f} V。"
             f"工作域或 1 W/支路标定越界共 {sum(int(r['unsafe_samples'])+int(r['overdrive_samples']) for r in chosen)} 项。"
             "定点包括命令 I/Q、状态、Horner、复乘、累加和输出截位。"
             "FFT 对齐的符号内泄漏与连续 Welch 邻道功率分开保存在明细中。","",
             "| 架构 | 状态 | 调度 | 模态引擎 | 状态 DSP | 模态 DSP | 整核 DSP | LUT | FF |",
             "|---|---|---|---:|---:|---:|---:|---:|---:|"]
    for r in axes:
        text.append(f"| {r['architecture']} | {'共享' if r['shared_state'] else '独立'} | {'折叠' if r['folded'] else '并行'} | "
                    f"{r['mode_engines']} | {r['state_dsp']} | {r['mode_dsp']} | {r['dsp']} | {r['lut']} | {r['ff']} |")
    text += ["","资源来自已有 xczu28dr 布线后实现。B→C 将模态计算硬件减半，整核 DSP 减少 47.71%。"
             "高吞吐采用倍频 CM/DM 时隙，低吞吐则利用两次接收间的空拍。","",
             "## 同接收供能下的系统账本","",
             f"固定链路损耗 {cfg['path_loss_db']:g} dB、驱动级效率 {100*cfg['driver_eta']:g}%、共同开销 {cfg['common_w']:g} W。"
             "接收 DC 逐样点由工程中 915 MHz 的静态整流曲线计算。发射供电模型只累计漏极 DC、"
             "两路 RF 输入之和除以驱动级效率、预失真核动态功耗和设定的共同开销。板级其余供电与变换损耗需要实测。",""]
    if current:
        first = current[0]
        text += [f"将等幅参考的指令缩放到与定点 R4 同样的 {1e6*float(first['rx_dc_w']):.3f} µW 负载直流。"
                 "基线按零数字增量计费，实际基线实现如需数字功耗，应加回该侧。"
                 f"在同一段 2048 个输入样本上，新增核动态功耗的盈亏平衡点为 {float(first['breakeven_core_w']):.3f} W。","",
                 "| 有效采样率 | 架构 | 核动态 / W | nJ/样点对 | 总建模供电 / W | 相对基线节电 / % | DC/DC / % |",
                 "|---|---|---:|---:|---:|---:|---:|"]
        for r in current:
            text.append(f"| {float(r['sample_rate_hz'])/1e6:.2f} MS/s | {r['architecture']} | "
                        f"{float(r['core_dyn_w']):.3f} | {float(r['dynamic_nj_per_pair']):.3f} | "
                        f"{float(r['modeled_supply_w']):.3f} | {float(r['source_saving_pct']):+.2f} | "
                        f"{float(r['eta_dc_to_dc_pct']):.7f} |")
        text += ["",f"同窗基线建模供电为 {float(first['base_modeled_supply_w']):.3f} W。正节电率表示固定接收 DC 时少耗电。"
                 "数字功耗使用此次 18/14 系数和测试记录的实际 XSim 活动，映射至已有 B、C 布线后网表，Vivado 报告置信度 Medium。"
                 "每个组合核对 2176 个双支路样本，活动窗口对应输入 [128, 2176)，含流水线在途活动。"
                 "737.28 MS/s 与 OFDM 的物理采样率相符。1 MS/s 用同一归一化序列慢速重放；准静态 PA/EH 模型中功率统计相同，物理带宽相应收窄。",""]
    else:
        text += ["本次输出目录中没有与该输入、系数哈希匹配的当前 SAIF。历史功耗情景列在 energy_historical.csv；可用 --rtl 生成同波形供电账本。",""]
    text += ["[逐记录 RF 和线性度](test_metrics.csv) · [参考轨迹](reference_trajectories.csv) · "
             "[逐点优化](pointwise_reference.csv) · [定点逐项核查](fixed_point.csv) · [运行参数与来源指纹](run_manifest.json)"]
    if current:
        text += ["",f"[配对供电明细](energy_current.csv) · [XSim 与 Vivado 数据](hardware_current.json) · [硬件条件与来源]({root_link}/hardware_notes.md)"]
    (out/"联调结果.md").write_text("\n".join(text)+"\n",encoding="utf-8")
