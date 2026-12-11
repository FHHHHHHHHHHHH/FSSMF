"""Verbatim numerical routines from the Work3_DPD/1015/conditioning/source_snapshot.

state and fixed_model come from shared_state_dpd.py. _decomposition and _ridge
come from paper_model.py. All four functions retain the original arithmetic.
fixed_model is the independent Q18.14 RTL reference for regression checks.
"""
import math

import numpy as np


def state(u1, u2, check_envelope=True):
    u1, u2 = np.asarray(u1), np.asarray(u2)
    c, d = (u1 + u2) / 2, (u1 - u2) / 2
    if check_envelope and not np.allclose(
            np.abs(c)**2 + np.abs(d)**2, .25, rtol=0, atol=1e-9):
        raise ValueError("This state implementation requires total modal power A^2=0.25 on the command domain")
    return c, d, np.clip(4 * np.abs(c)**2, 0, 1)


def fixed_model(model, branch0, branch1):
    """Independent integer oracle for the RTL, including every truncation.

    Inputs/outputs shape (samples,2), signed Q1.15 I/Q. History spans lanes.
    Nonlinear history is formed before memory selection; no beat-local reset.
    """
    b0, b1 = np.asarray(branch0, dtype=np.int64), np.asarray(branch1, dtype=np.int64)
    c, d = (b0+b1) >> 1, (b0-b1) >> 1
    q = np.minimum(np.sum(c*c, axis=1) >> 12, 65536)
    q2 = q*q >> 16
    power = np.column_stack((np.full(len(q), 65536), q, q2, q2*q >> 16))
    modes = [c, d]
    outputs = []
    def delay(a, m):
        if m == 0:
            return a
        return np.concatenate((np.zeros_like(a[:m]), a[:-m]))
    def multiply(x, gain):
        return np.column_stack(((x[:,0]*gain[:,0]-x[:,1]*gain[:,1]) >> 14,
                                (x[:,0]*gain[:,1]+x[:,1]*gain[:,0]) >> 14))
    for t in range(2):
        value = np.zeros_like(c)
        for m in range(4):
            qt = delay(q, m)[:, None]
            coeff = np.array(model["main"][t][m], dtype=np.int64)
            gain = np.broadcast_to(coeff[3], (len(q), 2)).copy()
            for p in (2, 1, 0):
                gain = np.clip(((gain*qt) >> 16)+coeff[p], -131072, 131071)
            value += multiply(delay(modes[t], m), gain)
        for slot in model["slots"][t]:
            if slot["enable"]:
                feature = np.clip((modes[1-t]*power[:, slot["power"], None]) >> 16, -32768, 32767)
                feature = delay(feature, slot["delay"])
                value += multiply(feature, np.broadcast_to(slot["coefficient"], (len(q), 2)))
        outputs.append(value)
    return np.clip(outputs[0]+outputs[1], -32768, 32767), np.clip(outputs[0]-outputs[1], -32768, 32767)


def _decomposition(matrix, rcond):
    scale = np.maximum(np.sqrt(np.mean(np.abs(matrix)**2, axis=0)), 1e-15)
    u, s, vh = np.linalg.svd(matrix / scale, full_matrices=False)
    keep = s > (s[0] * rcond if len(s) else 0.0)
    condition = float(s[0] / s[-1]) if len(s) and s[-1] > 0 else None
    if condition is not None and not math.isfinite(condition):
        condition = None
    metadata = {"rank": int(np.count_nonzero(keep)), "condition": condition,
                "columns": int(matrix.shape[1])}
    return scale, u, s, vh, keep, metadata


def _ridge(matrix, target, ridge, rcond):
    scale, u, s, vh, keep, metadata = _decomposition(matrix, rcond)
    if ridge == 0:
        factors = np.divide(1.0, s, out=np.zeros_like(s), where=keep)
    else:
        factors = s / (s*s + len(matrix)*ridge)
    coefficient = (vh.conj().T @ (factors * (u.conj().T @ target))) / scale
    return coefficient, metadata
