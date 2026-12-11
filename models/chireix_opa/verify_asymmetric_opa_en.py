# -*- coding: utf-8 -*-
"""
Refactored Physical & Efficiency Verification Script for Asymmetric AB/C Chireix OPA
(Corresponding to Thesis Proposal Section 2.2.1, Eqs. (2-19)-(2-31) & Section 2.2.2, Eq. (2-38))

Key Physics & Numerical Guarantees:
  1. Asymmetric Chireix combiner susceptances (Bc1, Bc2) derived in closed form so that
     the main Class-AB branch sees a purely real load (Im(Y_in1) = 0) at Class-C turn-off (J2 = 0).
  2. Globally C^infty smooth knee-voltage compression factor tanh(v_ds / V_knee),
     eliminating zero-derivative dead zones while monitoring min(v_ds) >= 0.
  3. Strict decoupling of:
       - Pure phase sweep family at fixed drive amplitudes (P_out & DE vs. Delta_phi)
       - Exact SLSQP + continuation solver for Eq. (2-38) minimum-DC mixed-mode trajectory
  4. Parallel admittance load-modulation metrics: R_p,i = 1 / Re(Y_L,i) and B_L,i = Im(Y_L,i).
  5. Independent energy balance verification using the full 3x3 passive admittance matrix:
     P_loss_indep = 0.5 * v_all^H * Re(Y_3x3) * v_all.

Outputs (saved in the directory given by --out, 300 DPI, English publication labels):
  - fig1_pure_phase_sweep_family.png   : P_out (dBm) & DE (%) vs. Delta_phi family
  - fig2_eq2_38_optimal_mixed_mode.png : Exact Eq. (2-38) DE vs. OBO & optimal control trajectories
  - fig3_admittance_load_modulation.png: Intrinsic parallel resistance R_p,1 & susceptance B_L,i
  - fig4_class_c_kink_amam_ampm.png    : Class-C 4.2 V threshold, knee compression & AM-AM/AM-PM
  - fig5_indep_energy_and_thermal.png  : Independent energy balance, min(v_ds) & thermal recursion
"""

import argparse
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize

REPOSITORY = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPOSITORY))
from Co_test.sources.opa_model import AsymmetricChireixOPA

# Publication-ready Matplotlib styling (English)
# Publication-ready Matplotlib styling (English)
# Publication-ready Matplotlib styling for IEEE TMTT
plt.rcParams.update({
    # --- 字体与数学文本 (Font & Math Text) ---
    'font.family': 'serif',
    'font.serif': ['Times New Roman', 'DejaVu Serif'], # 首选 Times New Roman
    'mathtext.fontset': 'stix',                        # 与 Times 搭配的数学字体
    'font.size': 9,                                    # 基础字号 9pt
    'axes.titlesize': 10,                              # 标题字号 10pt
    'axes.labelsize': 9,                               # 轴标签字号 9pt
    'xtick.labelsize': 8,                              # X轴刻度字号 8pt
    'ytick.labelsize': 8,                              # Y轴刻度字号 8pt
    'legend.fontsize': 8,                              # 图例字号 8pt

    # --- 线条与标记 (Lines & Markers) ---
    'lines.linewidth': 1.0,                            # 线条宽度 1.0 pt
    'lines.markersize': 4,                             # 标记大小
    'axes.linewidth': 0.8,                             # 坐标轴线宽 0.8 pt
    'xtick.major.width': 0.8,                          # 刻度线宽
    'ytick.major.width': 0.8,
    'xtick.major.size': 3.5,                           # 刻度线长度
    'ytick.major.size': 3.5,

    # --- 网格与布局 (Grid & Layout) ---
    'grid.alpha': 0.3,                                 # 网格透明度
    'grid.linewidth': 0.5,                             # 网格线宽
    'grid.linestyle': '--',                            # 网格线型

    # --- 输出与分辨率 (Output & Resolution) ---
    'figure.dpi': 300,                                 # 屏幕显示分辨率
    'savefig.dpi': 600,                                # 保存分辨率，线条图建议 600 dpi
    'savefig.bbox': 'tight',                           # 保存时去除多余白边
    'savefig.format': 'pdf',                           # 默认保存为矢量 PDF
    'axes.unicode_minus': False,                       # 正确显示负号
})


class VerificationOPA(AsymmetricChireixOPA):
    """Expose the original figure diagnostics from the shared forward model."""

    def solve_operating_point(self, w1, w2, h=None, vb_init=None, p_in_w=None):
        result = super().solve_operating_point(w1, w2, h=h, vb_init=vb_init, p_in_w=p_in_w)
        drain_voltage = result["vb"]
        current = result["J"]

        load_admittance = np.full_like(drain_voltage, np.nan + 1j * np.nan)
        np.divide(current, drain_voltage, out=load_admittance, where=np.abs(drain_voltage) > 1e-6)
        conductance = load_admittance.real
        parallel_resistance = np.full_like(conductance, np.nan)
        np.divide(1.0, conductance, out=parallel_resistance,
                  where=np.isfinite(load_admittance) & (conductance > 1e-5))

        gate_drive = self.kappa_g * np.abs(np.array([w1, w2], dtype=complex))
        thermal_state = np.zeros(2) if h is None else h
        _, half_angle, ideal_dc, ideal_rf = self.ideal_branch_currents(gate_drive, thermal_state)
        result.update(
            y_PA=np.sqrt(self.YL / 2.0) * result["vo"],
            IDC0=ideal_dc, I10=ideal_rf, alpha=half_angle,
            P_RF_Tx=result["P_out_W"], P_RF_dBm=result["P_out_dBm"],
            P_DC_total=result["P_DC_W"],
            P_RF_branch=0.5 * np.real(drain_voltage * np.conj(current)),
            Y_load=load_admittance, R_parallel=parallel_resistance,
        )
        return result


def solve_eq2_38_mixed_mode(opa, target_p_dbm_list, r_max=1.0 / np.sqrt(2.0)):
    """
    Exact numerical solver for Eq. (2-38):
        min_{r1, r2, Delta_phi}   I_DC,1(w1, w2) + I_DC,2(w1, w2)
        s.t.  P_RF,Tx(w1, w2) = P_target,
              min(v_ds(theta)) >= 0.0 V  (enforces physically valid drain voltage swing)
    Uses multi-start coarse grid seeding + high-to-low OBO continuation + SLSQP refinement.
    """
    r1_coarse = np.linspace(0.10, r_max, 13)
    r2_coarse = np.array([0.185, 0.21, 0.24, 0.28, 0.34, 0.42, 0.52, 0.62, r_max])
    dphi_coarse = np.linspace(20.0, 140.0, 13)

    grid_records = []
    # 1) Class-C OFF branch (r2 = 0)
    vb_prev = None
    for r1 in np.linspace(0.03, r_max, 50):
        out = opa.solve_operating_point(r1, 0.0, vb_init=vb_prev)
        vb_prev = out['vb']
        if out['vds_min'].min() >= -0.05:
            grid_records.append((r1, 0.0, 0.0, out['P_RF_dBm'], out['IDC'].sum(), out['DE'], out['vb']))

    # 2) Dual-active mixed-mode grid (r2 > 0)
    for dphi in dphi_coarse:
        rad_half = np.deg2rad(dphi / 2.0)
        for r1 in r1_coarse:
            vb_prev = None
            for r2 in r2_coarse:
                out = opa.solve_operating_point(
                    r1 * np.exp(1j * rad_half), r2 * np.exp(-1j * rad_half), vb_init=vb_prev
                )
                vb_prev = out['vb']
                if out['vds_min'].min() >= -0.05:
                    grid_records.append((r1, r2, dphi, out['P_RF_dBm'], out['IDC'].sum(), out['DE'], out['vb']))

    grid_p = np.array([g[3] for g in grid_records])
    grid_de = np.array([g[5] for g in grid_records])

    # 3) High-to-low OBO continuation + multi-start SLSQP refinement
    p_list_desc = list(target_p_dbm_list)[::-1]
    opt_desc = []
    prev_dual_sol = None

    for p_tgt_dbm in p_list_desc:
        p_tgt_w = 10.0 ** ((p_tgt_dbm - 30.0) / 10.0)
        near_idx = np.where(np.abs(grid_p - p_tgt_dbm) <= 1.0)[0]
        if len(near_idx) == 0:
            near_idx = np.argsort(np.abs(grid_p - p_tgt_dbm))[:3]
        top_candidates = near_idx[np.argsort(-grid_de[near_idx])[:3]]

        starts = [(grid_records[i][0], grid_records[i][1], grid_records[i][2], grid_records[i][6])
                  for i in top_candidates]
        if prev_dual_sol is not None:
            starts.insert(0, prev_dual_sol)

        best_sol = None
        best_idc = np.inf

        for r1_0, r2_0, dphi_0, vb_0 in starts:
            cache = {'vb': vb_0}

            def eval_pt(u):
                rad = np.deg2rad(u[2] / 2.0)
                out = opa.solve_operating_point(
                    u[0] * np.exp(1j * rad), u[1] * np.exp(-1j * rad), vb_init=cache['vb']
                )
                cache['vb'] = out['vb']
                return out

            # Branch A: Pure Class-AB single-branch optimization (r2 = 0)
            if r2_0 == 0.0:
                res_1d = minimize(
                    lambda z: eval_pt([z[0], 0.0, 0.0])['IDC'].sum(),
                    x0=[r1_0],
                    bounds=[(0.01, r_max)],
                    constraints=[
                        {'type': 'eq', 'fun': lambda z: (eval_pt([z[0], 0.0, 0.0])['P_RF_Tx'] - p_tgt_w) / max(p_tgt_w, 0.5)},
                        {'type': 'ineq', 'fun': lambda z: eval_pt([z[0], 0.0, 0.0])['vds_min'].min() / 28.0},
                    ],
                    method='SLSQP', options={'ftol': 1e-8, 'maxiter': 45}
                )
                out_1d = eval_pt([res_1d.x[0], 0.0, 0.0])
                if abs(out_1d['P_RF_dBm'] - p_tgt_dbm) < 0.06 and out_1d['vds_min'].min() >= -0.03:
                    if out_1d['IDC'].sum() < best_idc:
                        best_idc = out_1d['IDC'].sum()
                        best_sol = (res_1d.x[0], 0.0, 0.0, out_1d)

            # Branch B: Full 3D mixed-mode optimization (r1, r2, Delta_phi)
            res_3d = minimize(
                lambda u: eval_pt(u)['IDC'].sum(),
                x0=[r1_0, max(r2_0, 0.175), dphi_0 if r2_0 > 0 else 115.0],
                bounds=[(0.01, r_max), (0.0, r_max), (-20.0, 160.0)],
                constraints=[
                    {'type': 'eq', 'fun': lambda u: (eval_pt(u)['P_RF_Tx'] - p_tgt_w) / max(p_tgt_w, 0.5)},
                    {'type': 'ineq', 'fun': lambda u: eval_pt(u)['vds_min'].min() / 28.0},
                ],
                method='SLSQP', options={'ftol': 1e-8, 'maxiter': 60}
            )
            out_3d = eval_pt(res_3d.x)
            if abs(out_3d['P_RF_dBm'] - p_tgt_dbm) < 0.06 and out_3d['vds_min'].min() >= -0.03:
                if out_3d['IDC'].sum() < best_idc:
                    best_idc = out_3d['IDC'].sum()
                    best_sol = (res_3d.x[0], res_3d.x[1], res_3d.x[2], out_3d)

        if best_sol is not None:
            r1_s, r2_s, dphi_s, out_s = best_sol
            if opa.kappa_g[1] * r2_s <= 4.2 + 1e-3:
                r2_eff, dphi_eff = 0.0, np.nan
            else:
                r2_eff, dphi_eff = r2_s, dphi_s
                prev_dual_sol = (r1_s, r2_s, dphi_s, out_s['vb'])
            opt_desc.append({
                'target_dBm': p_tgt_dbm, 'r1': r1_s, 'r2': r2_eff, 'dphi': dphi_eff, 'out': out_s
            })

    return opt_desc[::-1]


def run_all_verifications(output_directory):
    output_directory.mkdir(parents=True, exist_ok=True)
    opa_asym = VerificationOPA(combiner_mode='asymmetric')
    opa_uncomp = VerificationOPA(combiner_mode='uncompensated')

    r_max = 1.0 / np.sqrt(2.0)  # 0.7071
    print(f"[INFO] Asymmetric combiner susceptances: Bc1 = {opa_asym.Bc1*1e3:+.3f} mS, Bc2 = {opa_asym.Bc2*1e3:+.3f} mS")
    print(f"[INFO] Main input admittance at Class-C turn-off (J2=0): "
          f"Y_in1 = {opa_asym.Y_in1_off.real*1e3:.3f} {opa_asym.Y_in1_off.imag*1e3:+.4f}j mS "
          f"(Pure real Rp = {1.0/opa_asym.Y_in1_off.real:.2f} ohm)")

    # =========================================================================
    # Experiment 1: Pure Phase Sweep Family at Fixed Drive Amplitudes
    # =========================================================================
    phi_grid = np.linspace(-20.0, 160.0, 91)
    drive_levels = [
        ('100% Full Drive ($|w|=0.707$)', 1.00 * r_max, '#1f77b4', '-'),
        ('75% Drive ($|w|=0.530$)',       0.75 * r_max, '#ff7f0e', '--'),
        ('55% Drive ($|w|=0.389$)',       0.55 * r_max, '#2ca02c', '-.'),
        ('40% Drive ($|w|=0.283$)',       0.40 * r_max, '#d62728', ':'),
    ]

    sweep_family = {}
    for label, amp, _, _ in drive_levels:
        recs = []
        vb_prev = None
        for dphi in phi_grid:
            rad = np.deg2rad(dphi / 2.0)
            out = opa_asym.solve_operating_point(
                amp * np.exp(1j * rad), amp * np.exp(-1j * rad), vb_init=vb_prev
            )
            vb_prev = out['vb']
            recs.append(out)
        sweep_family[label] = recs

    recs_uncomp_full = []
    vb_u = None
    for dphi in phi_grid:
        rad = np.deg2rad(dphi / 2.0)
        ou_ = opa_uncomp.solve_operating_point(
            r_max * np.exp(1j * rad), r_max * np.exp(-1j * rad), vb_init=vb_u
        )
        vb_u = ou_['vb']
        recs_uncomp_full.append(ou_)

    # --- Figure 1: P_out (dBm) & DE (%) vs. Outphasing Angle Delta_phi ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.4))

    overdrive_marked = False
    for label, _, color, ls in drive_levels:
        recs = sweep_family[label]
        p_arr = np.array([r['P_RF_dBm'] for r in recs])
        de_arr = np.array([r['DE'] for r in recs])
        safe_mask = np.array([r['vds_safe'] for r in recs])

        ax1.plot(phi_grid, p_arr, color=color, ls=ls, lw=2.3, label=label)
        ax2.plot(phi_grid, de_arr, color=color, ls=ls, lw=2.3, label=label)
        if not np.all(safe_mask):
            lbl_od = 'Hollow circle: Overdriven ($v_{ds,\\min}<0$)' if not overdrive_marked else None
            ax2.scatter(phi_grid[~safe_mask][::4], de_arr[~safe_mask][::4],
                        facecolors='none', edgecolors=color, s=30, lw=1.1, label=lbl_od)
            overdrive_marked = True

    de_uncomp_arr = np.array([r['DE'] for r in recs_uncomp_full])
    p_full_arr = np.array([r['P_RF_dBm'] for r in sweep_family[drive_levels[0][0]]])
    de_full_arr = np.array([r['DE'] for r in sweep_family[drive_levels[0][0]]])
    ax2.plot(phi_grid, de_uncomp_arr, color='gray', ls='--', lw=1.6, alpha=0.85,
             label='Uncompensated Full Drive ($B_c=0$)')

    idx_pmax = int(np.argmax(p_full_arr))
    idx_demax = int(np.argmax(de_full_arr))
    phi_opt_comb = phi_grid[idx_pmax]

    ax1.scatter([phi_opt_comb], [p_full_arr[idx_pmax]], color='#1f77b4', zorder=6, s=48)
    ax1.annotate(
        f'Peak $P_{{\\mathrm{{out}}}}$: {p_full_arr[idx_pmax]:.2f} dBm\n($\\Delta\\phi={phi_opt_comb:.0f}^\\circ$)',
        xy=(phi_opt_comb, p_full_arr[idx_pmax]),
        xytext=(phi_opt_comb + 22, p_full_arr[idx_pmax] - 1.8),
        arrowprops=dict(arrowstyle='->', color='#1f77b4'), fontsize=9.2
    )

    ax2.scatter([phi_grid[idx_demax]], [de_full_arr[idx_demax]], color='#1f77b4', zorder=6, s=48)
    ax2.annotate(
        f'Full-Drive DE Peak: {de_full_arr[idx_demax]:.1f}%\n($\\Delta\\phi={phi_grid[idx_demax]:.0f}^\\circ$)',
        xy=(phi_grid[idx_demax], de_full_arr[idx_demax]),
        xytext=(phi_grid[idx_demax] - 62, de_full_arr[idx_demax] + 3.2),
        arrowprops=dict(arrowstyle='->', color='#1f77b4'), fontsize=9.2
    )

    ax1.set_xlabel(r'Outphasing Angle $\Delta\phi = \phi_1 - \phi_2$ (deg)', fontsize=11)
    ax1.set_ylabel(r'Combined RF Output Power $P_{\mathrm{out}}$ (dBm)', fontsize=11)
    ax1.set_title(r'(a) Pure Phase Sweep Family: $P_{\mathrm{out}}$ (dBm) vs. $\Delta\phi$', fontsize=11.5, fontweight='bold')
    ax1.set_xlim(-20, 160)
    ax1.set_ylim(20, 46.5)
    ax1.grid(True, ls='--')
    ax1.legend(loc='lower left', fontsize=8.8)

    ax2.set_xlabel(r'Outphasing Angle $\Delta\phi = \phi_1 - \phi_2$ (deg)', fontsize=11)
    ax2.set_ylabel('Drain Efficiency DE (%)', fontsize=11)
    ax2.set_title(r'(b) Pure Phase Sweep Family: DE (%) vs. $\Delta\phi$', fontsize=11.5, fontweight='bold')
    ax2.set_xlim(-20, 160)
    ax2.set_ylim(0, 78)
    ax2.grid(True, ls='--')
    ax2.legend(loc='lower left', fontsize=8.5)

    plt.tight_layout()
    plt.savefig(output_directory / 'fig1_pure_phase_sweep_family.png', dpi=300)
    plt.close()

    # =========================================================================
    # Experiment 2: Exact Eq. (2-38) Minimum-DC Mixed-Mode Trajectory & DE-OBO
    # =========================================================================
    p_sat_dbm = p_full_arr[idx_pmax]
    obo_targets = np.linspace(-12.0, -0.15, 28)
    target_p_dbm_list = p_sat_dbm + obo_targets

    print("[INFO] Solving Eq. (2-38) minimum-DC mixed-mode trajectory (continuation + multi-start SLSQP)...")
    opt_asym = solve_eq2_38_mixed_mode(opa_asym, target_p_dbm_list, r_max=r_max)

    p_opt_dbm = np.array([r['out']['P_RF_dBm'] for r in opt_asym])
    obo_opt = p_opt_dbm - p_sat_dbm
    de_opt = np.array([r['out']['DE'] for r in opt_asym])
    r1_opt = np.array([r['r1'] for r in opt_asym])
    r2_opt = np.array([r['r2'] for r in opt_asym])
    dphi_opt = np.array([r['dphi'] for r in opt_asym])
    vds_min_opt = np.array([r['out']['vds_min'].min() for r in opt_asym])

    # Comparison baselines
    p_pure_mono = p_full_arr[idx_pmax:]
    obo_pure_mono = p_pure_mono - p_sat_dbm
    de_pure_mono = de_full_arr[idx_pmax:]

    p_uncomp_mono = np.array([r['P_RF_dBm'] for r in recs_uncomp_full])
    idx_u0 = int(np.argmax(p_uncomp_mono))
    obo_uncomp_mono = p_uncomp_mono[idx_u0:] - p_uncomp_mono[idx_u0]
    de_uncomp_mono = de_uncomp_arr[idx_u0:]

    obo_ab_grid = np.linspace(-12.0, 0.0, 80)
    de_ab_ref = de_opt[-1] * (10.0 ** (obo_ab_grid / 20.0))

    off_indices = np.where(r2_opt == 0.0)[0]
    idx_turnoff_peak = off_indices[-1] if len(off_indices) > 0 else int(np.argmin(np.abs(obo_opt + 8.0)))
    de_at_8db = float(np.interp(-8.0, obo_opt, de_opt))
    de_at_sat = float(de_opt[-1])

    # --- Figure 2: DE vs. OBO & Solved Optimal Control Trajectory ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.4))

    ax1.plot(obo_opt, de_opt, 'b-o', ms=4.2, lw=2.5, label='Eq. (2-38) Optimal Mixed-Mode Asym. OPA')
    ax1.plot(obo_pure_mono, de_pure_mono, 'r--', lw=2.0, label='Const.-Env. Pure-Phase Chireix OPA')
    ax1.plot(obo_uncomp_mono, de_uncomp_mono, 'm-.', lw=1.8, label='Uncompensated Pure-Phase OPA ($B_c=0$)')
    ax1.plot(obo_ab_grid, de_ab_ref, 'k:', lw=1.8, label='Conventional Class-AB PA Reference')
    ax1.axvline(-8.0, color='green', ls='--', lw=1.2, label='-8 dB OBO Benchmark')

    ax1.scatter([obo_opt[-1], obo_opt[idx_turnoff_peak]],
                [de_at_sat, de_opt[idx_turnoff_peak]], color='blue', s=55, zorder=6)
    ax1.annotate(
        f'Near-Sat ({obo_opt[-1]:.1f} dB OBO)\nDE = {de_at_sat:.1f}%',
        xy=(obo_opt[-1], de_at_sat), xytext=(-4.4, de_at_sat - 13.0),
        arrowprops=dict(arrowstyle='->', color='blue'), fontsize=9.2
    )
    ax1.annotate(
        f'Class-C Turn-Off Peak ({obo_opt[idx_turnoff_peak]:.1f} dB)\nDE = {de_opt[idx_turnoff_peak]:.1f}% (Pure Real Load)',
        xy=(obo_opt[idx_turnoff_peak], de_opt[idx_turnoff_peak]),
        xytext=(-11.9, de_opt[idx_turnoff_peak] + 7.5),
        arrowprops=dict(arrowstyle='->', color='blue'), fontsize=9.0
    )

    ax1.set_xlabel(f'Output Power Back-Off OBO (dB)  [0 dB = {p_sat_dbm:.2f} dBm]', fontsize=11)
    ax1.set_ylabel('Drain Efficiency DE (%)', fontsize=11)
    ax1.set_title('(a) Exact Eq. (2-38) Solution: DE vs. OBO Efficiency Profile', fontsize=11.3, fontweight='bold')
    ax1.set_xlim(-12.2, 0.4)
    ax1.set_ylim(15, 78)
    ax1.grid(True, ls='--')
    ax1.legend(loc='lower left', fontsize=8.6)

    ax2_r = ax2.twinx()
    l1 = ax2.plot(obo_opt, r1_opt, 'b-s', ms=3.8, lw=2.2, label=r'Optimal Main $|w_1|^*$ (Class-AB)')
    l2 = ax2.plot(obo_opt, r2_opt, 'r-^', ms=4.2, lw=2.2, label=r'Optimal Aux $|w_2|^*$ (Class-C)')
    l3 = ax2.axhline(4.2 / opa_asym.kappa_g[1], color='red', ls=':', lw=1.3,
                     label=r'Class-C Cutoff $|w_2|=0.173$ ($a_2=4.2\mathrm{V}$)')
    l4 = ax2_r.plot(obo_opt, dphi_opt, 'g--d', ms=3.6, lw=1.8, label=r'Optimal $\Delta\phi^*$ (Dual-Active)')

    ax2.set_xlabel('Output Power Back-Off OBO (dB)', fontsize=11)
    ax2.set_ylabel(r'Optimal Normalized Drive $|w_i|^*$', fontsize=11)
    ax2_r.set_ylabel(r'Optimal Outphasing Angle $\Delta\phi^*$ (deg)', color='g', fontsize=11)
    ax2.set_title('(b) Solved Eq. (2-38) Optimal Mixed-Mode Control Trajectory', fontsize=11.3, fontweight='bold')
    ax2.set_xlim(-12.2, 0.4)
    ax2.set_ylim(-0.04, 0.82)
    ax2_r.set_ylim(0, 145)
    ax2.grid(True, ls='--')
    lines = l1 + l2 + [l3] + l4
    ax2.legend(lines, [l.get_label() for l in lines], loc='upper left', fontsize=8.4)

    plt.tight_layout()
    plt.savefig(output_directory / 'fig2_eq2_38_optimal_mixed_mode.png', dpi=300)
    plt.close()

    # =========================================================================
    # Experiment 3: Intrinsic Parallel Admittance Load-Modulation Trajectory
    # =========================================================================
    rp1_opt = np.array([r['out']['R_parallel'][0] for r in opt_asym])
    bl1_opt = np.array([np.imag(r['out']['Y_load'][0]) * 1e3 for r in opt_asym])
    bl2_opt = np.array([
        np.imag(r['out']['Y_load'][1]) * 1e3 if r['r2'] > 0 else np.nan for r in opt_asym
    ])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.0))
    ax1.plot(obo_opt, rp1_opt, 'b-o', ms=4.0, lw=2.4, label=r'Main Parallel Resistance $R_{p,1}=1/\mathrm{Re}(Y_{L,1})$')
    ax1.axhline(1.0 / opa_asym.Y_in1_off.real, color='green', ls='--', lw=1.4,
                label=f'Class-C Off Pure Real $R_{{p,1}}={1.0/opa_asym.Y_in1_off.real:.1f}\\,\\Omega$')
    ax1.set_xlabel('Output Power Back-Off OBO (dB)', fontsize=11)
    ax1.set_ylabel(r'Intrinsic Parallel Load Resistance $R_{p,1}$ ($\Omega$)', fontsize=11)
    ax1.set_title(r'(a) Parallel Load-Modulation Resistance $R_{p,1}$ vs. OBO', fontsize=11.2, fontweight='bold')
    ax1.set_xlim(-12.2, 0.4)
    ax1.set_ylim(10, 98)
    ax1.grid(True, ls='--')
    ax1.legend(loc='upper right', fontsize=8.8)

    ax2.plot(obo_opt, bl1_opt, 'b-o', ms=4.0, lw=2.3, label=r'Main Susceptance $B_{L,1}=\mathrm{Im}(Y_{L,1})$')
    ax2.plot(obo_opt, bl2_opt, 'r--^', ms=4.0, lw=2.0, label=r'Aux Susceptance $B_{L,2}=\mathrm{Im}(Y_{L,2})$ (Active)')
    ax2.axhline(0.0, color='green', ls='-.', lw=1.3, label='Pure Real Zero-Susceptance ($B_L = 0$ mS)')
    ax2.set_xlabel('Output Power Back-Off OBO (dB)', fontsize=11)
    ax2.set_ylabel(r'Intrinsic Load Susceptance $B_{L,i}$ (mS)', fontsize=11)
    ax2.set_title('(b) Zero-Susceptance Real Match at Class-C Turn-Off', fontsize=11.2, fontweight='bold')
    ax2.set_xlim(-12.2, 0.4)
    ax2.set_ylim(-25, 20)
    ax2.grid(True, ls='--')
    ax2.legend(loc='lower left', fontsize=8.8)

    plt.tight_layout()
    plt.savefig(output_directory / 'fig3_admittance_load_modulation.png', dpi=300)
    plt.close()

    # =========================================================================
    # Experiment 4: Amplitude Sweep at Optimal Combining Angle (Delta_phi = +40 deg)
    #               Verifies Class-C 4.2 V Turn-On Threshold & AM-AM / AM-PM Kink
    # =========================================================================
    w_amp_grid = np.linspace(0.03, 0.72, 70)
    rad_opt = np.deg2rad(phi_opt_comb / 2.0)
    res_amp = []
    vb_a = None
    for amp in w_amp_grid:
        out_a = opa_asym.solve_operating_point(
            amp * np.exp(1j * rad_opt), amp * np.exp(-1j * rad_opt), vb_init=vb_a
        )
        vb_a = out_a['vb']
        res_amp.append(out_a)

    a2_grid = opa_asym.kappa_g[1] * w_amp_grid
    idc1_amp = np.array([r['IDC'][0] for r in res_amp])
    idc2_amp = np.array([r['IDC'][1] for r in res_amp])
    i10_amp = np.array([r['I10'][0] for r in res_amp])
    j1_amp = np.array([np.abs(r['J'][0]) for r in res_amp])
    y_amp = np.array([r['y_PA'] for r in res_amp])
    gain_db = 20.0 * np.log10(np.abs(y_amp) / w_amp_grid)
    phase_deg = np.rad2deg(np.unwrap(np.angle(y_amp)))
    phase_deg -= phase_deg[0]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.0))
    ax1.plot(a2_grid, idc1_amp, 'b-', lw=2.3, label=r'Class-AB DC $I_{DC,1}$ ($b_1=+0.1\mathrm{V}$)')
    ax1.plot(a2_grid, idc2_amp, 'r-', lw=2.3, label=r'Class-C DC $I_{DC,2}$ ($b_2=-4.2\mathrm{V}$)')
    ax1.plot(a2_grid, i10_amp, 'k:', lw=1.7, label=r'Ideal Main Fund. $I_{1,1}^{(0)}$ Eq. (2-22)')
    ax1.plot(a2_grid, j1_amp, 'g--', lw=1.9, label=r'Knee-Compressed $|J_1|$ Eq. (2-26)')
    ax1.axvline(4.2, color='red', ls='-.', lw=1.2, label=r'Class-C Threshold $a_2 = 4.2\mathrm{V}$')
    ax1.set_xlabel(r'Class-C Gate RF Swing $a_2 = \kappa_{g,2}|w_2|$ (V)', fontsize=11)
    ax1.set_ylabel('Branch Current (A)', fontsize=11)
    ax1.set_title(f'(a) Turn-On Threshold & Knee Compression ($\\Delta\\phi={phi_opt_comb:.0f}^\\circ$)',
                  fontsize=11.2, fontweight='bold')
    ax1.grid(True, ls='--')
    ax1.legend(loc='upper left', fontsize=8.6)

    ax2_r = ax2.twinx()
    l1 = ax2.plot(a2_grid, gain_db, 'b-', lw=2.4, label='AM-AM Gain (dB)')
    l2 = ax2_r.plot(a2_grid, phase_deg, 'r--', lw=2.0, label='AM-PM Phase Shift (deg)')
    ax2.axvline(4.2, color='gray', ls='-.', lw=1.2)
    idx_kink = int(np.argmin(np.abs(a2_grid - 4.2)))
    ax2.annotate(
        'Class-C Turn-On Kink\n($a_2=4.2\\mathrm{V}$)',
        xy=(4.2, gain_db[idx_kink]), xytext=(6.6, gain_db[idx_kink] + 0.35),
        arrowprops=dict(arrowstyle='->', color='black'), fontsize=9.2
    )
    ax2.set_xlabel(r'Class-C Gate RF Swing $a_2$ (V)', fontsize=11)
    ax2.set_ylabel(r'AM-AM Gain $20\log_{10}(|y_{PA}|/|w|)$ (dB)', color='b', fontsize=11)
    ax2_r.set_ylabel('AM-PM Relative Phase (deg)', color='r', fontsize=11)
    ax2.set_title(f'(b) Class-C Turn-On Kink & AM-AM/AM-PM ($\\Delta\\phi={phi_opt_comb:.0f}^\\circ$)',
                  fontsize=11.2, fontweight='bold')
    ax2.grid(True, ls='--')
    ax2.legend(l1 + l2, [l.get_label() for l in (l1 + l2)], loc='lower left', fontsize=9)

    plt.tight_layout()
    plt.savefig(output_directory / 'fig4_class_c_kink_amam_ampm.png', dpi=300)
    plt.close()

    # =========================================================================
    # Experiment 5: Independent Energy Conservation, min(v_ds) & Thermal Recursion
    # =========================================================================
    p_dc_opt = np.array([r['out']['P_DC_total'] for r in opt_asym])
    p_rf_opt = np.array([r['out']['P_RF_Tx'] for r in opt_asym])
    p_diss_opt = np.array([np.sum(r['out']['P_diss']) for r in opt_asym])
    p_loss_indep_opt = np.array([r['out']['P_loss_indep'] for r in opt_asym])
    indep_err_opt = np.array([r['out']['net_power_balance_err'] for r in opt_asym])

    # Eq. (2-29) First-order thermal state recursion under burst excitation
    N_steps = 200
    r_th = np.exp(-0.05)
    h_hist = np.zeros((N_steps + 1, 2))
    G1_hist = np.zeros(N_steps)
    high_pt = opt_asym[-1]
    low_pt = opt_asym[idx_turnoff_peak]
    vb_t = None
    for n in range(N_steps):
        pt = high_pt if (25 <= n < 135) else low_pt
        dphi_n = 0.0 if np.isnan(pt['dphi']) else pt['dphi']
        rad_n = np.deg2rad(dphi_n / 2.0)
        w1_n = pt['r1'] * np.exp(1j * rad_n)
        w2_n = pt['r2'] * np.exp(-1j * rad_n)
        out_n = opa_asym.solve_operating_point(w1_n, w2_n, h=h_hist[n], vb_init=vb_t)
        vb_t = out_n['vb']
        G_now, _, _, _ = opa_asym.ideal_branch_currents(
            opa_asym.kappa_g * np.array([pt['r1'], pt['r2']]), h_hist[n]
        )
        G1_hist[n] = G_now[0]
        h_hist[n + 1] = r_th * h_hist[n] + (1.0 - r_th) * out_n['P_diss']

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 5.0))
    ax1_r = ax1.twinx()
    l1 = ax1.plot(obo_opt, p_dc_opt, 'k-', lw=2.2, label=r'Total DC Power $P_{DC}$ (W)')
    l2 = ax1.plot(obo_opt, p_rf_opt, 'b--', lw=2.0, label=r'RF Output Power $P_{RF,Tx}$ (W)')
    l3 = ax1.plot(obo_opt, p_diss_opt, 'r-.', lw=1.9, label=r'Total Dissipation $P_{diss}$ (W)')
    l4 = ax1.plot(obo_opt, p_loss_indep_opt, 'g:', lw=2.0, label=r'Indep. Combiner Loss $P_{loss}^{\mathrm{indep}}$ (W)')
    l5 = ax1_r.plot(obo_opt, vds_min_opt, 'm-s', ms=3.5, lw=1.6, label=r'Min Drain Voltage $\min v_{ds}(\theta)$ (V)')
    ax1_r.axhline(0.0, color='m', ls=':', lw=1.1)

    ax1.set_xlabel('Output Power Back-Off OBO (dB)', fontsize=11)
    ax1.set_ylabel('Power (W)', fontsize=11)
    ax1_r.set_ylabel(r'Min Drain Voltage $\min v_{ds}(\theta)$ (V)', color='m', fontsize=11)
    ax1.set_title(
        f'(a) Indep. Energy Balance (Max Err={indep_err_opt.max():.2e} W) & Min $v_{{ds}}$',
        fontsize=10.6, fontweight='bold'
    )
    ax1.set_xlim(-12.2, 0.4)
    ax1_r.set_ylim(-1.0, 26.0)
    ax1.grid(True, ls='--')
    lines = l1 + l2 + l3 + l4 + l5
    ax1.legend(lines, [l.get_label() for l in lines], loc='upper left', fontsize=8.2)

    ax2_r = ax2.twinx()
    t_idx = np.arange(N_steps)
    la = ax2.plot(t_idx, h_hist[:-1, 0], 'r-', lw=2.2, label=r'Main Thermal State $h_1[n]$ (W)')
    lb = ax2.plot(t_idx, h_hist[:-1, 1], 'm--', lw=2.0, label=r'Aux Thermal State $h_2[n]$ (W)')
    lc = ax2_r.plot(t_idx, G1_hist * 1e3, 'b:', lw=2.2, label=r'Derated Transcond. $G_1[n]$ (mS)')
    ax2.set_xlabel('Burst Time Step Index $n$', fontsize=11)
    ax2.set_ylabel('Thermal State $h_i[n]$ (W)', color='r', fontsize=11)
    ax2_r.set_ylabel('Effective Transconductance $G_1[n]$ (mS)', color='b', fontsize=11)
    ax2.set_title('(b) Eq. (2-29) First-Order Thermal Recursion & $g_m$ Derating', fontsize=11.0, fontweight='bold')
    ax2.grid(True, ls='--')
    ax2.legend(la + lb + lc, [l.get_label() for l in (la + lb + lc)], loc='center right', fontsize=8.8)

    plt.tight_layout()
    plt.savefig(output_directory / 'fig5_indep_energy_and_thermal.png', dpi=300)
    plt.close()

    # =========================================================================
    # Print Verification Summary
    # =========================================================================
    max_newton_res = max(r['out']['residual_norm'] for r in opt_asym)
    min_pdiss_all = min(r['out']['P_diss'].min() for r in opt_asym)
    print("\n" + "=" * 78)
    print("Asymmetric AB/C Chireix OPA Verification Summary (Exact Numerical Results)")
    print("=" * 78)
    print(f"1. Full-Drive Peak Output (Delta_phi = {phi_opt_comb:+.0f} deg): "
          f"P_sat = {p_sat_dbm:.2f} dBm ({10**((p_sat_dbm-30)/10):.2f} W), DE = {de_full_arr[idx_pmax]:.2f}%")
    print(f"2. Eq. (2-38) Near-Saturation ({obo_opt[-1]:+.2f} dB OBO, {p_opt_dbm[-1]:.2f} dBm): DE = {de_at_sat:.2f}%")
    print(f"3. Eq. (2-38) Class-C Turn-Off Peak ({obo_opt[idx_turnoff_peak]:+.2f} dB OBO, {p_opt_dbm[idx_turnoff_peak]:.2f} dBm): "
          f"DE = {de_opt[idx_turnoff_peak]:.2f}% (|w1|={r1_opt[idx_turnoff_peak]:.3f}, |w2|={r2_opt[idx_turnoff_peak]:.3f})")
    print(f"4. Eq. (2-38) at -8.0 dB OBO ({p_sat_dbm-8.0:.2f} dBm): DE = {de_at_8db:.2f}% (Ref [13]: 60.0%)")
    print(f"5. Min DE across [-8, 0] dB OBO plateau: {de_opt[obo_opt >= -8.05].min():.2f}%")
    print(f"6. Physical bounds: min(v_ds) = {vds_min_opt.min():+.3f} V (>=0), min(P_diss) = {min_pdiss_all:+.3f} W (>=0)")
    print(f"7. Max Eq. (2-27) Newton residual norm: {max_newton_res:.2e} A")
    print(f"8. Max independent energy-balance error: {indep_err_opt.max():.2e} W")
    print("=" * 78)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=REPOSITORY / "build" / "opa_verification",
                        help="Directory for generated figures")
    run_all_verifications(parser.parse_args().out)