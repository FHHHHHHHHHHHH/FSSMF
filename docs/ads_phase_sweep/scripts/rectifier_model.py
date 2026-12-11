"""
rectifier_model.py
==================
Non-linear Energy Harvester (EHn) Rectifier Modeling based on:
Section VI, Fig. 10 & Table I of:
"Companding and Predistortion Techniques for Improved Efficiency and Performance in SWIPT"
(S. Fernandez, F. J. Lopez-Martinez, F. Gregorio, J. Cousseau, IEEE/arXiv:2308.06189v3)

Circuit Topology (Fig. 10a):
- Diode: Skyworks SMS7630 Schottky Diode (Low forward voltage)
- Center Frequency: 915 MHz (also extensible to 3.5 GHz/2.4 GHz)
- Matching Network: L = 22.4 nH, C1 = 1 pF
- DC Low-pass Filter / Load: C2 = 2 uF, RL = 350 Ohm
- Pin Dynamic Range: -50 dBm to +40 dBm
"""

import numpy as np
from scipy.interpolate import interp1d

class NonlinearRectifierModel:
    """
    Curve fitting-based non-linear rectifier model using piecewise polynomials
    superimposed over ADS harmonic balance simulations (Paper Section VI, Fig. 10b).
    
    Supports:
    1. Static / CW single-tone characteristic (Fig. 10b):
       - Input power Pin (-50 dBm to +40 dBm)
       - Output DC power Pdc (-100 dBm to +11.5 dBm)
       - RF-to-DC conversion efficiency eta_3 (0% to 49.5%)
    2. Dynamic / Instantaneous envelope energy harvesting:
       - Evaluates time-domain complex envelope waveform y_H(t)
       - Captures efficiency variations due to signal PAPR (Basic OFDM vs companded OFDM)
    """
    def __init__(self, rl_ohm=350.0):
        self.rl_ohm = rl_ohm
        
        # Power sweep grid in dBm (Fig. 10b)
        self.pin_dbm_grid = np.array([
            -50.0, -45.0, -40.0, -35.0, -30.0, -25.0, -20.0, -15.0,
            -10.0,  -7.0,  -5.0,  -3.0,  -1.0,   0.0,   1.5,   3.0,
              5.0,   7.0,  10.0,  12.0,  15.0,  20.0,  25.0,  30.0,  35.0, 40.0
        ])
        
        # CW conversion efficiency eta_3 (Red curve in Fig. 10b)
        # Peak efficiency ~ 49.0% at Pin ~ +1 to +3 dBm
        self.eta3_grid = np.array([
            0.0001, 0.0003, 0.0010, 0.0020, 0.0040, 0.0090, 0.0210, 0.0650,
            0.1650, 0.2500, 0.3300, 0.4100, 0.4650, 0.4800, 0.4920, 0.4850,
            0.4500, 0.3800, 0.2400, 0.1600, 0.0800, 0.0250, 0.0080, 0.0025, 0.0008, 0.0002
        ])
        
        # Output DC power in dBm (Blue curve in Fig. 10b)
        # Pdc(dBm) = Pin(dBm) + 10*log10(eta_3)
        pin_w_grid = 10.0**((self.pin_dbm_grid - 30.0) / 10.0)
        pdc_w_grid = pin_w_grid * self.eta3_grid
        self.pdc_dbm_grid = 10.0 * np.log10(np.maximum(pdc_w_grid, 1e-15) * 1000.0)
        
        # Piecewise spline / polynomial interpolator
        self._interp_eta = interp1d(self.pin_dbm_grid, self.eta3_grid, kind='cubic',
                                    bounds_error=False, fill_value=(0.0, 0.0))
        self._interp_pdc = interp1d(self.pin_dbm_grid, self.pdc_dbm_grid, kind='cubic',
                                    bounds_error=False, fill_value=(-100.0, 11.5))
                                    
        # Fit piecewise low-order polynomials across 4 operating regions
        self._fit_piecewise_polynomials()

    def _fit_piecewise_polynomials(self):
        """
        Fit piecewise low-order polynomials as described in paper Section VI:
        - Region 1 (Pin <= -20 dBm): Square-law region (slope 2 in dB domain)
        - Region 2 (-20 dBm < Pin <= 5 dBm): Non-linear turn-on & peak efficiency
        - Region 3 (5 dBm < Pin <= 20 dBm): Saturation transition
        - Region 4 (Pin > 20 dBm): Reverse breakdown / clamped DC output (Pdc ~ +11.5 dBm)
        """
        # Region 2 polynomial: order 3
        r2_mask = (self.pin_dbm_grid >= -20.0) & (self.pin_dbm_grid <= 5.0)
        self.poly_r2 = np.polyfit(self.pin_dbm_grid[r2_mask], self.eta3_grid[r2_mask], 3)
        
        # Region 3 polynomial: order 3
        r3_mask = (self.pin_dbm_grid >= 5.0) & (self.pin_dbm_grid <= 20.0)
        self.poly_r3 = np.polyfit(self.pin_dbm_grid[r3_mask], self.eta3_grid[r3_mask], 3)

    def efficiency_cw(self, pin_dbm, use_piecewise_poly=False):
        """
        RF-to-DC conversion efficiency eta_3 for single-tone CW excitation (Fig. 10b).
        
        Parameters:
            pin_dbm (float or np.ndarray): Input RF power at rectifier in dBm.
            use_piecewise_poly (bool): If True, use explicit piecewise polynomials.
            
        Returns:
            eta_3 (float or np.ndarray): Conversion efficiency (0.0 to ~0.50).
        """
        p = np.clip(np.asarray(pin_dbm, dtype=float), -50.0, 40.0)
        
        if not use_piecewise_poly:
            eta = np.clip(self._interp_eta(p), 0.0, 0.50)
            return float(eta) if np.ndim(pin_dbm) == 0 else eta
            
        # Explicit piecewise polynomial model
        if np.ndim(p) == 0:
            if p <= -20.0:
                # Square law: Pdc_w proportional to Pin_w^2 => eta proportional to Pin_w
                p_w = 10.0**((p - 30.0) / 10.0)
                eta = 0.0210 * (p_w / 1e-5) # normalized at -20 dBm (10 uW)
            elif p <= 5.0:
                eta = np.polyval(self.poly_r2, p)
            elif p <= 20.0:
                eta = np.polyval(self.poly_r3, p)
            else:
                # Clamped Pdc_max ~ 11.5 dBm = 14.1 mW
                p_w = 10.0**((p - 30.0) / 10.0)
                eta = 0.0141 / p_w
            return float(np.clip(eta, 0.0, 0.50))
        else:
            eta = np.zeros_like(p)
            m1 = p <= -20.0
            p_w1 = 10.0**((p[m1] - 30.0) / 10.0)
            eta[m1] = 0.0210 * (p_w1 / 1e-5)
            
            m2 = (p > -20.0) & (p <= 5.0)
            eta[m2] = np.polyval(self.poly_r2, p[m2])
            
            m3 = (p > 5.0) & (p <= 20.0)
            eta[m3] = np.polyval(self.poly_r3, p[m3])
            
            m4 = p > 20.0
            p_w4 = 10.0**((p[m4] - 30.0) / 10.0)
            eta[m4] = 0.0141 / p_w4
            return np.clip(eta, 0.0, 0.50)

    def pdc_cw(self, pin_dbm):
        """
        Output DC power Pdc in dBm for single-tone CW excitation (Fig. 10b blue curve).
        """
        p = np.clip(np.asarray(pin_dbm, dtype=float), -50.0, 40.0)
        pdc = np.clip(self._interp_pdc(p), -100.0, 11.6)
        return float(pdc) if np.ndim(pin_dbm) == 0 else pdc

    def vdc_cw(self, pin_dbm):
        """
        Output DC voltage Vdc in Volts across load resistance RL.
        Pdc = Vdc^2 / RL => Vdc = sqrt(Pdc_W * RL).
        """
        pdc_dbm = self.pdc_cw(pin_dbm)
        pdc_w = 10.0**((pdc_dbm - 30.0) / 10.0)
        return np.sqrt(pdc_w * self.rl_ohm)

    def harvest_from_waveform(self, y_rf):
        """
        Dynamic / Instantaneous envelope energy harvesting.
        Computes the average efficiency and harvested DC power for a modulated RF waveform y_rf(t).
        
        Parameters:
            y_rf (np.ndarray): Complex baseband received RF signal (where E{|y_rf|^2} = P_RF,Rx in Watts).
            
        Returns:
            eta_3_avg (float): Average conversion efficiency eta_3.
            p_dc_avg (float): Average harvested DC power in Watts.
            p_rf_avg (float): Average received RF power in Watts.
        """
        p_inst_w = np.abs(y_rf)**2
        p_rf_avg = float(np.mean(p_inst_w))
        if p_rf_avg <= 1e-15:
            return 0.0, 0.0, 0.0
            
        p_inst_dbm = 10.0 * np.log10(np.maximum(p_inst_w, 1e-15) * 1000.0)
        eta_inst = self.efficiency_cw(p_inst_dbm)
        p_dc_inst_w = p_inst_w * eta_inst
        p_dc_avg = float(np.mean(p_dc_inst_w))
        
        eta_3_avg = p_dc_avg / p_rf_avg
        return eta_3_avg, p_dc_avg, p_rf_avg


if __name__ == '__main__':
    rect = NonlinearRectifierModel()
    
    print("=" * 80)
    print("Nonlinear Rectifier Model (SMS7630 at 915 MHz, RL=350 Ohm)")
    print("Verification against Paper Section VI & Fig. 10b")
    print("=" * 80)
    print(f"{'Pin (dBm)':>10} | {'Pdc (dBm)':>11} | {'Pdc (mW)':>10} | {'Vdc (V)':>10} | {'Eff eta_3 (%)':>14}")
    print("-" * 80)
    
    for p in [-50, -40, -30, -20, -10, -5, 0, 2, 5, 10, 15, 20, 30, 40]:
        eff = rect.efficiency_cw(p)
        pdc_dbm = rect.pdc_cw(p)
        pdc_mw = 10**(pdc_dbm / 10.0)
        vdc = rect.vdc_cw(p)
        print(f"{p:10.1f} | {pdc_dbm:11.2f} | {pdc_mw:10.4f} | {vdc:10.4f} | {eff*100:13.2f}%")
        
    # Evaluate under modulated OFDM waveform at Pin_avg = 0 dBm (1 mW) (Paper Table I)
    np.random.seed(42)
    N = 512
    num_symbols = 400
    bits = np.random.randint(0, 4, (num_symbols, N))
    const = np.array([1+1j, -1+1j, -1-1j, 1-1j]) / np.sqrt(2)
    X = const[bits]
    x_ofdm = np.fft.ifft(X, axis=1) * np.sqrt(N)
    x_ofdm = x_ofdm.flatten()
    
    p_target_w = 1e-3 # 0 dBm (1 mW)
    
    # 1. Basic OFDM
    y_basic = x_ofdm / np.sqrt(np.mean(np.abs(x_ofdm)**2)) * np.sqrt(p_target_w)
    eta3_basic, pdc_basic, _ = rect.harvest_from_waveform(y_basic)
    
    # 2. mu-law companded OFDM (mu=1.25)
    mu = 1.25
    A = np.max(np.abs(x_ofdm))
    r = np.abs(x_ofdm)
    r_comp = A * np.log(1.0 + mu * r / A) / np.log(1.0 + mu)
    x_comp = r_comp * np.exp(1j * np.angle(x_ofdm))
    y_comp = x_comp / np.sqrt(np.mean(np.abs(x_comp)**2)) * np.sqrt(p_target_w)
    eta3_comp, pdc_comp, _ = rect.harvest_from_waveform(y_comp)
    
    print("\n" + "=" * 80)
    print("Modulated Signal Waveform Testing at Pin_avg = 0 dBm (Paper Table I)")
    print("=" * 80)
    print(f"Basic OFDM EHn Efficiency (eta_3):        {eta3_basic*100:.2f}%  (Paper Table I Target: 43.4%)")
    print(f"mu-law Companded EHn Efficiency (eta_3):   {eta3_comp*100:.2f}%  (Paper Table I Target: 45.9%)")
    print(f"Efficiency Gain from PAPR Reduction:       +{(eta3_comp - eta3_basic)*100:.2f}%")
