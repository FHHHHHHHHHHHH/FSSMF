"""Quasi-static OPA model on the fixed-amplitude ADS angle-sweep trajectory."""
import numpy as np
from ads_dataset_reader import load_opa_sweep


class ADSAnglePAModel:
    def __init__(self, dataset):
        self.curves, self.audit = load_opa_sweep(dataset)
        self.theta = self.curves["theta_deg"]
        self.phase = np.unwrap(np.angle(self.curves["vload_v"]))
        self.carrier_hz = self.audit["carrier_hz"]

    def evaluate(self, theta_deg, common_phase_rad=0.):
        """Return physical sqrt(W) output and supply W; never renormalize power."""
        theta = np.asarray(theta_deg, float)
        phase = np.asarray(common_phase_rad, float)
        if not np.all(np.isfinite(theta)) or not np.all(np.isfinite(phase)):
            raise ValueError("Nonfinite OPA angle or phase")
        if np.any(theta < self.theta[0]) or np.any(theta > self.theta[-1]):
            raise ValueError(f"OPA angle must stay in ADS sweep range {self.theta[0]}..{self.theta[-1]} degrees")
        pout = np.interp(theta, self.theta, self.curves["Pdel_W"])
        pdc = np.interp(theta, self.theta, self.curves["Pdc"])
        output_phase = np.interp(theta, self.theta, self.phase) + phase
        return np.sqrt(pout) * np.exp(1j * output_phase), pdc

    def from_phase_commands(self, branch1, branch2):
        """Phase-only adapter: scan theta = half the principal relative phase.

        The 0.5 command magnitude is a digital normalization, NOT the physical
        RF drive voltage. Physical source amplitudes/bias remain those of ADS.
        No arbitrary amplitude-changing drive pair is accepted.
        """
        w1, w2 = np.asarray(branch1), np.asarray(branch2)
        if w1.ndim != 1 or w1.shape != w2.shape or not w1.size:
            raise ValueError("OPA requires equal nonempty one-dimensional command arrays")
        for w in (w1, w2):
            if not np.allclose(abs(w), .5, rtol=0, atol=1e-12):
                raise ValueError("ADS angle model only accepts fixed-magnitude phase commands")
        # Independent time unwrapping is ambiguous for OFDM phase jumps. The
        # supported ADS interval lies inside (-90,90), so relative phase gives
        # the unique angle without a temporal-continuity assumption.
        half_difference = .5 * np.angle(w1*np.conj(w2))
        theta = np.degrees(half_difference)
        common = np.angle(w1*np.exp(-1j*half_difference))
        y, pdc = self.evaluate(theta, common)
        return y, pdc, theta
