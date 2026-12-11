# -*- coding: utf-8 -*-
"""
Asymmetric AB/C Chireix Outphasing Power Amplifier (OPA) Callable Function Module

Provides the top-level `opa(p_in1, p_in2, delta_phi_deg, ...)` interface built on top of
the refactored AsymmetricChireixOPA physical & efficiency model (Section 2.2.1).

Inputs:
  - p_in1         : Branch 1 (Class-AB main) RF input power (default unit: dBm; supports 'W')
  - p_in2         : Branch 2 (Class-C aux) RF input power (default unit: dBm; supports 'W')
  - delta_phi_deg : Differential outphasing angle Delta_phi = phi_1 - phi_2 (degrees)

Outputs:
  - p_out_dbm     : Combined RF output power (dBm) [or Watts if power_unit='W']
  - de_pct        : Drain Efficiency DE = P_out / P_DC * 100 (%)
  - pae_pct       : Power-Added Efficiency PAE = (P_out - P_in_total) / P_DC * 100 (%)
"""

import numpy as np
from scipy.optimize import root


class AsymmetricChireixOPA:
    """Simplified, physically closed Asymmetric AB/C Chireix OPA forward model."""

    def __init__(self, combiner_mode='asymmetric', p_in_ref_dbm=(30.0, 30.0)):
        """
        Parameters
        ----------
        combiner_mode : {'asymmetric', 'symmetric', 'uncompensated'}
            Combiner susceptance configuration.
        p_in_ref_dbm : tuple of float, optional
            Reference per-branch RF input powers (dBm) corresponding to full normalized
            drive |w_i| = 1/sqrt(2) (default: 30.0 dBm = 1.0 W per branch, consistent
            with -10 dBm RF-DAC output + 40 dB driver amplifier).
        """
        # 1. Bias & gate drive scaling parameters
        self.VDD = 28.0
        self.Vth = -3.0
        self.VGS = np.array([-2.9, -7.2])
        self.b = self.VGS - self.Vth            # b1 = +0.1 V, b2 = -4.2 V
        self.kappa_g = np.array([16.0, 24.295]) # Gate voltage scaling (V)

        # Input power <-> normalized drive calibration:
        # At |w_i| = w_ref = 1/sqrt(2), P_in,i = P_in_ref,i (W)
        # => |w_i| = w_ref * sqrt(P_in,i / P_in_ref,i)
        self.w_ref = 1.0 / np.sqrt(2.0)
        self.p_in_ref_dbm = np.array(p_in_ref_dbm, dtype=float)
        self.p_in_ref_w = 10.0 ** ((self.p_in_ref_dbm - 30.0) / 10.0)
        # Equivalent intrinsic gate input resistances R_in,i = a_ref,i^2 / (2 * P_in_ref,i)
        a_ref = self.kappa_g * self.w_ref
        self.R_in = (a_ref ** 2) / (2.0 * self.p_in_ref_w)

        # 2. Intrinsic GaN device & thermal parameters
        self.gm = np.array([0.235, 0.245])      # Intrinsic transconductances (S)
        self.Vknee = np.array([3.0, 3.2])       # Knee voltages (V)
        self.Pref = 25.0                        # Thermal normalization power (W)
        self.beta = np.array([0.06, 0.06])      # Dimensionless thermal derating factors

        # 3. Three-port passive Chireix combiner admittance matrix Y_3x3
        self.RL = 50.0
        self.YL = 1.0 / self.RL                 # 0.02 S
        self.Y01 = 0.0218
        self.Y02 = 0.0218
        self.Gloss = 0.0005
        self.Yoo = 2.0 * self.Gloss

        denom = self.Yoo + self.YL
        Yc22 = (self.Y02 ** 2) / denom
        Yc12 = (self.Y01 * self.Y02) / denom

        if combiner_mode == 'asymmetric':
            self.Bc2 = -0.0250
            G2 = self.Gloss + Yc22
            self.Bc1 = -(Yc12 ** 2 * self.Bc2) / (G2 ** 2 + self.Bc2 ** 2)
        elif combiner_mode == 'symmetric':
            self.Bc1 = +0.0185
            self.Bc2 = -0.0185
        elif combiner_mode == 'uncompensated':
            self.Bc1 = 0.0
            self.Bc2 = 0.0
        else:
            raise ValueError(f"Unknown combiner_mode: {combiner_mode}")

        self.Ybb = np.array([
            [self.Gloss + 1j * self.Bc1, 0.0],
            [0.0, self.Gloss + 1j * self.Bc2]
        ], dtype=complex)
        self.Ybo = np.array([[-1j * self.Y01], [-1j * self.Y02]], dtype=complex)
        self.Yob = self.Ybo.T
        self.Y3x3 = np.block([
            [self.Ybb, self.Ybo],
            [self.Yob, np.array([[self.Yoo]], dtype=complex)]
        ])

        eigvals_passivity = np.linalg.eigvalsh(np.real(self.Y3x3))
        assert np.all(eigvals_passivity >= -1e-12), "Combiner matrix violates passivity!"

        self.denom = denom
        self.Yred = self.Ybb - (self.Ybo @ self.Yob) / self.denom
        self.H_vo = -self.Yob / self.denom
        self.Y_in1_off = self.Yred[0, 0] - (self.Yred[0, 1] * self.Yred[1, 0]) / self.Yred[1, 1]

        # Carrier phase grid theta in [0, 2*pi)
        self.N_theta = 128
        self.theta = np.linspace(0.0, 2.0 * np.pi, self.N_theta, endpoint=False)
        self.dtheta = 2.0 * np.pi / self.N_theta
        self.exp_jtheta = np.exp(1j * self.theta)
        self.exp_minus_jtheta = np.exp(-1j * self.theta)

    def input_power_to_w_mag(self, p_in_w):
        """Convert per-branch input power in Watts [p_in1_w, p_in2_w] to normalized |w_i|."""
        p_in_w = np.maximum(np.asarray(p_in_w, dtype=float), 0.0)
        return self.w_ref * np.sqrt(p_in_w / self.p_in_ref_w)

    def ideal_branch_currents(self, a, h):
        """Compute effective transconductance G_i, conduction half-angle alpha_i, and ideal IDC/I1."""
        G = self.gm / (1.0 + self.beta * (h / self.Pref))
        alpha = np.zeros(2)
        IDC0 = np.zeros(2)
        I10 = np.zeros(2)
        for i in range(2):
            ai, bi, Gi = a[i], self.b[i], G[i]
            if ai <= 1e-12:
                alpha[i] = np.pi if bi > 0 else 0.0
                IDC0[i] = Gi * max(bi, 0.0)
                I10[i] = 0.0
            else:
                if bi <= -ai:
                    alpha[i] = 0.0
                elif bi >= ai:
                    alpha[i] = np.pi
                else:
                    alpha[i] = np.arccos(-bi / ai)
                al = alpha[i]
                IDC0[i] = (Gi / np.pi) * (bi * al + ai * np.sin(al))
                I10[i] = (Gi / np.pi) * (2.0 * bi * np.sin(al) + ai * (al + np.sin(al) * np.cos(al)))
        return G, alpha, IDC0, I10

    def _branch_waveforms(self, vb, a, phi, G):
        """Globally smooth knee compression tanh(v_ds / V_knee) and Fourier current extraction."""
        IDC = np.zeros(2)
        J = np.zeros(2, dtype=complex)
        vds_min = np.zeros(2)
        for i in range(2):
            vartheta = self.theta + phi[i]
            id0_wave = G[i] * np.maximum(self.b[i] + a[i] * np.cos(vartheta), 0.0)
            vds_wave = self.VDD + np.real(vb[i] * self.exp_jtheta)
            vds_min[i] = np.min(vds_wave)
            id_wave = id0_wave * np.tanh(vds_wave / self.Vknee[i])
            IDC[i] = np.sum(id_wave) * self.dtheta / (2.0 * np.pi)
            J[i] = -np.sum(id_wave * self.exp_minus_jtheta) * self.dtheta / np.pi
        return IDC, J, vds_min

    def solve_operating_point(self, w1, w2, h=None, vb_init=None, p_in_w=None):
        """Solve Y_red * v_b - J(v_b; w, h) = 0 and compute P_out, DE, and PAE."""
        if h is None:
            h = np.zeros(2)
        w = np.array([w1, w2], dtype=complex)
        a = self.kappa_g * np.abs(w)
        phi = np.angle(w)
        G, alpha, IDC0, I10 = self.ideal_branch_currents(a, h)

        if p_in_w is None:
            p_in_w = (a ** 2) / (2.0 * self.R_in)
        else:
            p_in_w = np.maximum(np.asarray(p_in_w, dtype=float), 0.0)
        p_in_total_w = float(np.sum(p_in_w))

        if vb_init is None:
            J0 = -I10 * np.exp(1j * phi)
            vb_guess = np.linalg.solve(self.Yred, J0)
            for i in range(2):
                if np.abs(vb_guess[i]) > 0.92 * self.VDD:
                    vb_guess[i] *= (0.92 * self.VDD / np.abs(vb_guess[i]))
        else:
            vb_guess = vb_init

        x0 = np.array([vb_guess[0].real, vb_guess[0].imag, vb_guess[1].real, vb_guess[1].imag])

        def residual_fn(x):
            vb = np.array([x[0] + 1j * x[1], x[2] + 1j * x[3]], dtype=complex)
            _, J, _ = self._branch_waveforms(vb, a, phi, G)
            F = self.Yred @ vb - J
            return np.array([F[0].real, F[0].imag, F[1].real, F[1].imag])

        sol = root(residual_fn, x0, method='hybr', tol=1e-11)
        if not sol.success or np.linalg.norm(sol.fun) > 1e-7:
            sol2 = root(residual_fn, np.zeros(4), method='lm', tol=1e-11)
            if np.linalg.norm(sol2.fun) < np.linalg.norm(sol.fun):
                sol = sol2

        vb_sol = np.array([sol.x[0] + 1j * sol.x[1], sol.x[2] + 1j * sol.x[3]], dtype=complex)
        IDC, J, vds_min = self._branch_waveforms(vb_sol, a, phi, G)

        vo = (self.H_vo @ vb_sol).item()
        y_PA = np.sqrt(self.YL / 2.0) * vo
        P_RF_Tx = float(np.abs(y_PA) ** 2)
        P_RF_dBm = float(10.0 * np.log10(max(P_RF_Tx, 1e-15) * 1e3))

        P_RF_branch = 0.5 * np.real(vb_sol * np.conj(J))
        P_DC_branch = self.VDD * IDC
        P_DC_total = float(np.sum(P_DC_branch))
        P_diss = P_DC_branch - P_RF_branch

        DE = (P_RF_Tx / P_DC_total) * 100.0 if P_DC_total > 1e-9 else 0.0
        PAE = ((P_RF_Tx - p_in_total_w) / P_DC_total) * 100.0 if P_DC_total > 1e-9 else 0.0
        gain_db = float(10.0 * np.log10(P_RF_Tx / p_in_total_w)) if (p_in_total_w > 1e-15 and P_RF_Tx > 1e-15) else np.nan

        v_all = np.array([vb_sol[0], vb_sol[1], vo], dtype=complex)
        P_loss_indep = float(0.5 * np.real(np.vdot(v_all, np.real(self.Y3x3) @ v_all)))
        net_power_balance_err = abs(np.sum(P_RF_branch) - P_RF_Tx - P_loss_indep)

        return {
            'P_out_dBm': P_RF_dBm,
            'P_out_W': P_RF_Tx,
            'P_in_total_W': p_in_total_w,
            'P_DC_W': P_DC_total,
            'DE': float(DE),
            'PAE': float(PAE),
            'Gain_dB': gain_db,
            'vb': vb_sol,
            'vo': vo,
            'IDC': IDC,
            'J': J,
            'vds_min': vds_min,
            'vds_safe': bool(np.all(vds_min >= -1e-3)),
            'P_diss': P_diss,
            'P_loss_indep': P_loss_indep,
            'net_power_balance_err': net_power_balance_err,
            'residual_norm': float(np.linalg.norm(sol.fun))
        }


# Cache default model instances to avoid repeated initialization during loops
_MODEL_CACHE = {}


def _to_watts(p_val, power_unit):
    """Convert scalar input power (dBm or W; None or -inf treated as 0 W) to Watts."""
    if p_val is None:
        return 0.0
    if power_unit.lower() == 'dbm':
        if np.isneginf(p_val):
            return 0.0
        return float(10.0 ** ((float(p_val) - 30.0) / 10.0))
    elif power_unit.lower() == 'w':
        if p_val < 0.0:
            raise ValueError("Input power in Watts must be non-negative.")
        return float(p_val)
    else:
        raise ValueError("power_unit must be 'dBm' or 'W'.")


def opa(
    p_in1,
    p_in2,
    delta_phi_deg,
    power_unit='dBm',
    combiner_mode='asymmetric',
    p_in_ref_dbm=(30.0, 30.0),
    h=None,
    return_details=False
):
    """
    Evaluate the Asymmetric AB/C Chireix OPA for given dual-branch input powers and phase difference.

    Parameters
    ----------
    p_in1 : float or None
        Branch 1 (Class-AB main) input power in `power_unit` (dBm by default; None/-inf => 0 W).
    p_in2 : float or None
        Branch 2 (Class-C aux) input power in `power_unit` (dBm by default; None/-inf => 0 W).
    delta_phi_deg : float
        Differential outphasing angle Delta_phi = phi_1 - phi_2 in degrees.
    power_unit : {'dBm', 'W'}, default='dBm'
        Unit for both input powers (p_in1, p_in2) and returned output power.
    combiner_mode : {'asymmetric', 'symmetric', 'uncompensated'}, default='asymmetric'
        Combiner matching topology.
    p_in_ref_dbm : tuple of float, default=(30.0, 30.0)
        Reference per-branch input power (dBm) corresponding to full drive |w_i| = 1/sqrt(2).
    h : array-like of shape (2,), optional
        Instantaneous thermal dissipation state [h1, h2] in Watts (default: [0, 0]).
    return_details : bool, default=False
        If False, returns tuple (p_out, de, pae).
        If True, returns tuple (p_out, de, pae, details_dict).

    Returns
    -------
    p_out : float
        Combined RF output power in dBm (if power_unit='dBm') or W (if power_unit='W').
    de : float
        Drain Efficiency DE (%).
    pae : float
        Power-Added Efficiency PAE (%).
    details : dict (only when return_details=True)
        Full operating point dictionary (P_DC_W, Gain_dB, vds_min, IDC, residual_norm, etc.).
    """
    cache_key = (combiner_mode, tuple(float(x) for x in p_in_ref_dbm))
    if cache_key not in _MODEL_CACHE:
        _MODEL_CACHE[cache_key] = AsymmetricChireixOPA(
            combiner_mode=combiner_mode, p_in_ref_dbm=p_in_ref_dbm
        )
    model = _MODEL_CACHE[cache_key]

    p1_w = _to_watts(p_in1, power_unit)
    p2_w = _to_watts(p_in2, power_unit)
    w_mag = model.input_power_to_w_mag([p1_w, p2_w])

    rad_half = np.deg2rad(float(delta_phi_deg) / 2.0)
    w1 = w_mag[0] * np.exp(+1j * rad_half)
    w2 = w_mag[1] * np.exp(-1j * rad_half)

    res = model.solve_operating_point(w1, w2, h=h, p_in_w=[p1_w, p2_w])

    p_out = res['P_out_dBm'] if power_unit.lower() == 'dbm' else res['P_out_W']
    de = res['DE']
    pae = res['PAE']

    if return_details:
        return p_out, de, pae, res
    return p_out, de, pae


if __name__ == '__main__':
    print("=" * 86)
    print("Asymmetric AB/C Chireix OPA `opa(p_in1, p_in2, delta_phi_deg)` Function Demo")
    print("=" * 86)

    # 1. Typical operating points (unit: dBm)
    test_cases = [
        ("Full-Drive Peak Output",      30.0, 30.0,  40.0),
        ("Full-Drive DE Peak",          30.0, 30.0,  50.0),
        ("Mixed-Mode Mid Back-Off",     24.0, 23.0, 100.0),
        ("Class-C Turn-Off (-8.5 dB)",  19.3, None,   0.0),
        ("Deep Back-Off (-11 dB)",      15.5, None,   0.0),
    ]

    print(f"{'Operating Point':<28} | {'Pin1(dBm)':>9} | {'Pin2(dBm)':>9} | {'dPhi':>6} | "
          f"{'Pout(dBm)':>9} | {'DE(%)':>6} | {'PAE(%)':>7} | {'Gain(dB)':>8}")
    print("-" * 86)
    for name, p1, p2, dphi in test_cases:
        p_out, de, pae, info = opa(p1, p2, dphi, return_details=True)
        p2_str = "OFF" if p2 is None else f"{p2:9.1f}"
        print(f"{name:<28} | {p1:9.1f} | {p2_str:>9} | {dphi:5.1f}° | "
              f"{p_out:9.2f} | {de:6.2f} | {pae:7.2f} | {info['Gain_dB']:8.2f}")

    # 2. Pure phase sweep example at fixed 30 dBm + 30 dBm input
    print("\n[Sweep Example] Fixed Input Power: Pin1 = 30 dBm, Pin2 = 30 dBm")
    print(f"{'Delta_phi (deg)':>15} | {'P_out (dBm)':>11} | {'DE (%)':>8} | {'PAE (%)':>8} | {'v_ds,min (V)':>12}")
    print("-" * 66)
    for dphi in [0, 20, 40, 50, 70, 90, 110, 130, 150]:
        p_out, de, pae, info = opa(30.0, 30.0, dphi, return_details=True)
        print(f"{dphi:15.1f} | {p_out:11.2f} | {de:8.2f} | {pae:8.2f} | {info['vds_min'].min():12.3f}")

    # 3. Direct call example in Watts
    p_out_w, de_w, pae_w = opa(1.0, 1.0, 40.0, power_unit='W')
    print(f"\n[Watts Unit Call] opa(1.0, 1.0, 40.0, power_unit='W') => "
          f"P_out = {p_out_w:.2f} W, DE = {de_w:.2f}%, PAE = {pae_w:.2f}%")