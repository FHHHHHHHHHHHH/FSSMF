"""Causal F_SSMF direct learning for dual complex drive targets.

The command domain follows equations (2-32)..(2-36) of the Work5 proposal.
Inputs use |x| <= 1 (unity represents 2*Gamma). Each call starts a new
record with empty history. There is no post-fit gain or phase-only projection.
"""
from dataclasses import dataclass
from math import comb
from pathlib import Path

import numpy as np

from sources.ssmf_core import _ridge, state


def _record(values, name):
    a = np.asarray(values, dtype=np.complex128)
    if a.ndim != 1 or a.size == 0 or not np.isfinite(a).all():
        raise ValueError(f"{name} must be a nonempty finite complex vector")
    return a


def commands(x):
    """Decompose x into two radius-0.5 phasors with u1+u2=x."""
    x = _record(x, "x")
    radius = np.abs(x)
    if np.any(radius > 1 + 1e-12):
        raise ValueError("Expected normalized magnitude |x| <= 1")
    theta = np.arccos(np.minimum(radius, 1.0))
    phase = np.angle(x)
    return 0.5*np.exp(1j*(phase + theta)), 0.5*np.exp(1j*(phase - theta))


def _delay(x, lag):
    if lag == 0:
        return x
    out = np.zeros_like(x)
    out[lag:] = x[:-lag]
    return out


def _layout(structure):
    taps, degree = (1, 0) if structure == "FIR" else (4, 3)
    if structure == "M1":
        taps = 1
    main = tuple((m, k) for m in range(taps) for k in range(degree + 1))
    choices = {"FIR": ((0, 0),), "R0": (), "R2": ((0, 0),),
               "R4": ((0, 0), (0, 3)), "M1": ((0, 0), (0, 3)), "FULL": main}
    if structure not in choices:
        raise ValueError(f"Unsupported structure {structure!r}. Choose from {tuple(choices)}")
    return taps, degree, main, choices[structure]


def _design(own, opposite, q, main, cross, q_main=None):
    qm = q if q_main is None else q_main
    columns = [_delay(own * qm**k, m) for m, k in main]
    columns.extend(_delay(opposite * q**k, m) for m, k in cross)
    return np.column_stack(columns)


def _iq(z):
    return np.stack((z.real, z.imag), axis=-1)


def _quantize(z, bits, frac):
    limit = 1 << (bits - 1)
    rounded = np.rint(_iq(z) * (1 << frac))
    n_clipped = np.count_nonzero((rounded < -limit) | (rounded >= limit))
    return np.clip(rounded, -limit, limit - 1).astype(np.int64), int(n_clipped)


def _complement(main):
    """Re-express the DM main polynomial a(qc) as b(qd)=a(1-qd)."""
    result = main.copy()
    for r in range(main.shape[-1]):
        result[1, :, r] = sum((-1)**r * comb(k, r) * main[1, :, k]
                              for k in range(r, main.shape[-1]))
    return result


@dataclass
class SSMFModel:
    structure: str
    main: np.ndarray
    cross: np.ndarray
    ridge: float

    @property
    def coefficient_count(self):
        return self.main.size + self.cross.size

    def save(self, path):
        """Save full complex coefficients and model identity, preserving the path."""
        with Path(path).open("wb") as stream:
            np.savez_compressed(stream, structure=self.structure, main=self.main,
                                cross=self.cross, ridge=self.ridge)

    @classmethod
    def load(cls, path):
        with np.load(path, allow_pickle=False) as data:
            model = cls(str(data["structure"].item()), data["main"], data["cross"],
                        float(data["ridge"].item()))
        taps, degree, _, slots = _layout(model.structure)
        if (model.main.shape != (2, taps, degree + 1)
                or model.cross.shape != (2, len(slots))
                or not np.isfinite(model.main).all() or not np.isfinite(model.cross).all()):
            raise ValueError("invalid saved F_SSMF coefficient layout")
        return model

    def predict(self, x, *, independent=False):
        c, d, q = state(*commands(x))
        _, _, main_terms, slots = _layout(self.structure)
        main = _complement(self.main) if independent else self.main
        states = (q, 4*np.abs(d)**2 if independent else q)
        z = []
        for t, (own, opposite) in enumerate(((c, d), (d, c))):
            design = _design(own, opposite, q, main_terms, slots, states[t])
            z.append(design @ np.r_[main[t].ravel(), self.cross[t]])
        return z[0] + z[1], z[0] - z[1]

    def rtl_coefficients(self, *, independent=False):
        """18/14 words in the Work3 ABI for cfg_commands/fixed_model."""
        if self.structure != "R4":
            raise ValueError("The fixed two-slot four-tap RTL export requires R4")
        main = _complement(self.main) if independent else self.main
        main_words, _ = _quantize(main, 18, 14)
        cross_words, _ = _quantize(self.cross, 18, 14)
        _, _, _, layout = _layout(self.structure)
        return {"main": main_words.tolist(),
                "slots": [[{"delay": m, "power": k, "enable": True,
                            "coefficient": cross_words[t, j].tolist()}
                           for j, (m, k) in enumerate(layout)] for t in range(2)]}

    def predict_fixed(self, x, bits=18, frac=12, folded=False, *, independent=False):
        """Return complex drives and integer saturation diagnostics.

        The parallel path dispatches one vector per mode. The folded path
        dispatches a CM slot then a DM slot per four-sample beat, running
        the same selectable modal engine. Final partial beats retain lane order.
        """
        if (not isinstance(bits, (int, np.integer)) or not 2 <= bits <= 30
                or not isinstance(frac, (int, np.integer)) or not 0 <= frac < bits):
            raise ValueError("Use 2..30 total bits and 0 <= frac < bits")
        pair = np.column_stack(commands(x))
        words, input_clips = _quantize(pair, 16, 15)
        c = (words[:, 0] + words[:, 1]) >> 1
        d = (words[:, 0] - words[:, 1]) >> 1
        n = len(c)
        _, _, _, slots = _layout(self.structure)
        main = _complement(self.main) if independent else self.main
        a, a_clips = _quantize(main, bits, frac)
        b, b_clips = _quantize(self.cross, bits, frac)
        qc_raw = np.sum(c*c, axis=1) >> 12
        qc = np.minimum(qc_raw, 65536)
        qd_raw = np.sum(d*d, axis=1) >> 12 if independent else qc_raw
        qd = np.minimum(qd_raw, 65536) if independent else qc
        q2 = qc*qc >> 16
        power = (np.full(n, 65536), qc, q2, q2*qc >> 16)
        limit = 1 << (bits - 1)
        stats = {"input_saturation": input_clips,
                 "coefficient_clipped_components": a_clips + b_clips,
                 "q_upper_clamp_samples": int(np.count_nonzero(qc_raw > 65536)),
                 "qd_upper_clamp_samples": int(np.count_nonzero(qd_raw > 65536)) if independent else 0,
                 "horner_saturation": 0, "feature_saturation": 0,
                 "accumulator_overflow": 0, "output_saturation": 0}
        # Initial history is zero. A 3-sample guard permits the same indexed
        # history reads at every sample and prevents wraparound across records.
        guard = a.shape[1] - 1
        mode_history = np.pad(np.stack((c, d), axis=1), ((guard, 0), (0, 0), (0, 0)))
        state_history = np.pad(np.column_stack((qc, qd)), ((guard, 0), (0, 0)))
        power_history = np.pad(np.column_stack(power), ((guard, 0), (0, 0)))

        def complex_product(signal, gain):
            re = signal[:, 0]*gain[:, 0] - signal[:, 1]*gain[:, 1]
            im = signal[:, 0]*gain[:, 1] + signal[:, 1]*gain[:, 0]
            return np.column_stack((re, im)) >> frac

        def accumulate(value, term):
            value += term
            overflow = np.count_nonzero((value < -(1 << 31)) | (value >= 1 << 31))
            stats["accumulator_overflow"] += int(overflow)
            if overflow:
                raise OverflowError("32-bit modal accumulation exceeded its representable range")

        def engine(sample, mode):
            history = sample + guard
            value = np.zeros((len(sample), 2), dtype=np.int64)
            for lag in range(a.shape[1]):
                h = history - lag
                q = state_history[h, mode, None]
                gain = a[mode, lag, -1]
                for k in reversed(range(a.shape[2]-1)):
                    raw = (gain*q >> 16) + a[mode, lag, k]
                    stats["horner_saturation"] += int(np.count_nonzero((raw < -limit) | (raw >= limit)))
                    gain = np.clip(raw, -limit, limit-1)
                accumulate(value, complex_product(mode_history[h, mode], gain))
            for j, (lag, k) in enumerate(slots):
                h = history - lag
                raw = (mode_history[h, 1-mode] * power_history[h, k, None]) >> 16
                stats["feature_saturation"] += int(np.count_nonzero((raw < -32768) | (raw > 32767)))
                accumulate(value, complex_product(np.clip(raw, -32768, 32767), b[mode, j]))
            return value

        samples = np.arange(n)
        z = np.empty((n, 2, 2), dtype=np.int64)
        if folded:
            beats = (n + 3) // 4
            lanes = np.arange(4*beats).reshape(beats, 4)
            sample = np.repeat(lanes, 2, axis=0).ravel()
            mode = np.tile(np.repeat([0, 1], 4), beats)
            valid = sample < n
            sample, mode = sample[valid], mode[valid]
            z[sample, mode] = engine(sample, mode)
        else:
            for t in range(2):
                z[:, t] = engine(samples, np.full(n, t))
        raw = np.stack((z[:, 0] + z[:, 1], z[:, 0] - z[:, 1]), axis=1)
        stats["output_saturation"] = int(np.count_nonzero((raw < -32768) | (raw > 32767)))
        result = np.clip(raw, -32768, 32767)
        drive = (result[:, :, 0] + 1j*result[:, :, 1])/32768
        return drive[:, 0], drive[:, 1], stats


def fit_operator(x, w1, w2, structure="R4", ridge=1e-8):
    """Fit direct two-branch labels with the original RMS-scaled SVD ridge."""
    if not np.isfinite(ridge) or ridge < 0:
        raise ValueError("ridge must be a nonnegative finite scalar")
    c, d, q = state(*commands(x))
    w1, w2 = _record(w1, "w1"), _record(w2, "w2")
    if w1.shape != c.shape or w2.shape != c.shape:
        raise ValueError("Both reference drives must match the input record")
    taps, degree, main_terms, slots = _layout(structure)
    main = np.empty((2, taps, degree+1), dtype=complex)
    cross = np.empty((2, len(slots)), dtype=complex)
    for t, (own, opposite, target) in enumerate(((c, d, (w1+w2)/2), (d, c, (w1-w2)/2))):
        matrix = _design(own, opposite, q, main_terms, slots)
        weights, _ = _ridge(matrix, target, ridge, 1e-12)
        main[t] = weights[:len(main_terms)].reshape(taps, degree + 1)
        cross[t] = weights[len(main_terms):]
    return SSMFModel(structure, main, cross, float(ridge))
