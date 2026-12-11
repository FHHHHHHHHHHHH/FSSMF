"""Published Fernández et al. SSPA response and a finite scalar LS DPD.

The physical PA input-power scale and actual drain-current law are unspecified
in the source. Inputs here are dimensionless, small-signal output-referred
envelopes. Outputs are in sqrt(W) when the saturation power is given in watts.
"""
import numpy as np
from numpy.polynomial import polynomial


class FernandezPA:
    """Memoryless Eq. (5) SSPA with zero AM/PM (IEEE TGCN 2024, p. 1679)."""

    def __init__(self, p_sat_w=20.0, *, p=1.2):
        if not np.isfinite(p_sat_w) or p_sat_w <= 0:
            raise ValueError("p_sat_w must be finite and positive")
        if not np.isfinite(p) or p <= 0:
            raise ValueError("p must be finite and positive")
        self.p_sat_w = float(p_sat_w)
        self.p = float(p)
        self.forward_coefficients = None
        self.dpd_coefficients = None
        self.dpd_target_amp_max = None
        self.forward_fit_drive_max = None

    def _log_am_am_gain(self, r):
        exponent = 2 * self.p
        log_r = np.full_like(r, -np.inf, dtype=float)
        np.log(r, out=log_r, where=r > 0)
        return -np.logaddexp(0.0, exponent * log_r) / exponent

    def forward(self, x_norm):
        """Apply Eq. (5) without hard clipping or normalization of mean output."""
        x = np.asarray(x_norm, dtype=complex)
        mag = np.abs(x)
        if not np.all(np.isfinite(mag)):
            raise ValueError("PA envelope magnitudes must be finite")
        y_normalized = x * np.exp(self._log_am_am_gain(mag))
        return np.sqrt(self.p_sat_w) * y_normalized

    @property
    def class_a_dc_w(self):
        """Optional constant-current reference, assuming 50% at saturation."""
        return self.p_sat_w / 0.50

    @staticmethod
    def _fit_origin_preserving(x, y, degree, row_weight=None):
        basis = polynomial.polyvander(x, degree)[:, 1:]
        if row_weight is not None:
            basis = basis * row_weight[:, None]
            y = y * row_weight
        coefficients, _, rank, _ = np.linalg.lstsq(basis, y, rcond=None)
        if rank != degree:
            raise ArithmeticError("Rank-deficient scalar PA/DPD least-squares fit")
        return np.r_[0., coefficients]

    def fit_dpd(self, *, target_amp_max=0.985, samples=4097, weight="cascade"):
        """Identify P=4 forward and Q=7 inverse polynomials as in Algorithm 1.

        Both fits enforce the physical zero-origin condition. For P=4 the
        samples are uniform in drive magnitude. For Q=7 the command magnitude
        grid is uniform in output, with the corresponding Eq. (5) drives as
        offline targets. Weight "uniform" uses ordinary LS. Weight "cascade"
        scales each LS row by the exact local AM/AM slope, reflecting the
        first-order effect of the drive error on PA output amplitude. This
        weighting is a numerical choice in the present implementation.
        Eq. (5) is the simulated PA during replay and the inverse polynomial
        alone runs online. The operating level is chosen by the comparison.
        """
        cap = float(target_amp_max)
        if not np.isfinite(cap) or not 0.0 < cap < 1.0:
            raise ValueError("target_amp_max must lie strictly between zero and one")
        if not isinstance(samples, (int, np.integer)) or samples < 128:
            raise ValueError("samples must be an integer greater than or equal to 128")
        if weight not in ("cascade", "uniform"):
            raise ValueError("weight must be 'cascade' or 'uniform'")
        exponent = 2 * self.p

        def inverse_training_drive(output_amp):
            return output_amp / (1 - output_amp**exponent)**(1 / exponent)

        drive_max = float(inverse_training_drive(cap))
        drive = np.linspace(0.0, drive_max, samples)
        observed = drive * np.exp(self._log_am_am_gain(drive))
        forward = self._fit_origin_preserving(drive / drive_max, observed, 4)
        target = np.linspace(0.0, cap, samples)
        target_drives = inverse_training_drive(target)
        slope = np.power(1 - target**exponent, 1 + 1 / exponent) if weight == "cascade" else None
        inverse = self._fit_origin_preserving(target / cap, target_drives, 7, slope)

        # The analytic derivative is a degree-6 polynomial. Its extrema over
        # [0, 1] are endpoints or real roots of its own derivative.
        derivative = polynomial.polyder(inverse)
        roots = polynomial.polyroots(polynomial.polyder(derivative))
        extrema = roots.real[(np.abs(roots.imag) < 1e-10)
                             & (roots.real > 0) & (roots.real < 1)]
        min_slope = float(np.min(polynomial.polyval(np.r_[0., extrema, 1.], derivative)) / cap)
        if min_slope <= 0:
            raise ValueError("This training interval produces a nonmonotone Q=7 fit")
        drive_fit = polynomial.polyval(target / cap, inverse)
        cascaded = drive_fit * np.exp(self._log_am_am_gain(drive_fit))
        self.forward_coefficients = forward
        self.dpd_coefficients = inverse
        self.dpd_target_amp_max = cap
        self.forward_fit_drive_max = drive_max
        return {
            "forward_order": 4,
            "inverse_order": 7,
            "samples_per_fit": int(samples),
            "zero_intercept": True,
            "inverse_ls_weight": weight,
            "normalized_target_amplitude_max": cap,
            "forward_fit_drive_max": drive_max,
            "forward_fit_coefficients_ascending": forward.tolist(),
            "inverse_fit_coefficients_ascending": inverse.tolist(),
            "forward_fit_rms_amplitude_error": float(np.sqrt(np.mean(
                (polynomial.polyval(drive / drive_max, forward) - observed)**2))),
            "cascade_rms_amplitude_error": float(np.sqrt(np.mean((cascaded - target)**2))),
            "cascade_max_abs_amplitude_error": float(np.max(np.abs(cascaded - target))),
            "minimum_inverse_slope": min_slope,
        }

    def predistort(self, z_norm):
        """Apply the frozen degree-seven real-envelope PA inverse approximation."""
        if self.dpd_coefficients is None:
            raise RuntimeError("Call fit_dpd before applying the DPD")
        z = np.asarray(z_norm, dtype=complex)
        mag = np.abs(z)
        cap = self.dpd_target_amp_max
        if not np.all(np.isfinite(mag)) or np.any(mag > cap * (1 + 1e-12)):
            raise ValueError("DPD command magnitude exceeds the trained range")
        new_mag = polynomial.polyval(mag / cap, self.dpd_coefficients)
        # At zero the polynomial is exactly zero and the arbitrary phase drops out.
        return new_mag * np.exp(1j * np.angle(z))
