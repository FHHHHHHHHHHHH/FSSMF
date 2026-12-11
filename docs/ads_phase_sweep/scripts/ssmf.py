"""Work3-compatible shared-state modal polynomial, with two-slot evaluation.

Four taps, degree-three gains and two paired cross-mode slots: 36 complex
coefficient slots. Defaults are a small illustrative shaping perturbation,
not trained/optimized coefficients. The folded evaluator models arithmetic
scheduling only, not FPGA timing, quantization or resource consumption.
"""
import math
import numpy as np


def default_model(identity=False):
    main = np.zeros((2, 4, 4), complex)
    main[:, 0, 0] = 1.
    cross = np.zeros((2, 2), complex)
    if not identity:
        main[0, 0] = [1.02, -.06, .02, 0.]
        main[1, 0] = [.97, .05, -.01, 0.]
        main[:, 1, 0] = .01
        cross[:, 0] = .003j
        cross[:, 1] = .002j
    return {"main": main, "cross": cross, "slots": [(0, 0), (1, 1)]}


def states(u1, u2):
    u1, u2 = np.asarray(u1), np.asarray(u2)
    if u1.ndim != 1 or u1.shape != u2.shape or u1.size < 4:
        raise ValueError("SSMF requires matching command arrays of at least four samples")
    c, d = (u1+u2)/2, (u1-u2)/2
    if not np.allclose(abs(c)**2+abs(d)**2, .25, rtol=0, atol=1e-12):
        raise ValueError("Shared state requires constant total command power")
    return c, d, 4*abs(c)**2


def independent_model(model):
    """Rewrite DM main gain a(qc) as b(qd)=a(1-qd); keep cross slots on qc."""
    result = {"main": model["main"].copy(), "cross": model["cross"].copy(), "slots": list(model["slots"])}
    result["main"][1] = 0
    for r in range(4):
        for k in range(r, 4):
            result["main"][1, :, r] += (-1)**r * math.comb(k, r) * model["main"][1, :, k]
    return result


def evaluate(u1, u2, model, folded=True, independent=False):
    """Evaluate a periodic steady-state record; tap history wraps at the period."""
    c, d, q = states(u1, u2)
    main, cross = model["main"], model["cross"]
    if np.shape(main) != (2, 4, 4) or np.shape(cross) != (2, 2):
        raise ValueError("Expected the Work3 R4 coefficient layout")
    modes = (c, d)
    taps = [[np.roll(x, m) for m in range(4)] for x in modes]
    qtaps = [np.roll(q, m) for m in range(4)]
    # A/D really compute qd from DM; they do not reuse the complement of qc.
    qd = 4*abs(d)**2
    dqtaps = [np.roll(qd, m) for m in range(4)] if independent else qtaps
    z = np.zeros((2, len(q)), complex)
    if folded:
        # One modal engine, CM slot then DM slot for each sample.
        for n in range(len(q)):
            for t in (0, 1):
                value = 0j
                for m in range(4):
                    a = main[t, m]
                    state = (dqtaps if t else qtaps)[m][n]
                    gain = a[0] + state * (a[1] + state * (a[2] + state * a[3]))
                    value += taps[t][m][n] * gain
                for slot, (m, power) in enumerate(model["slots"]):
                    value += cross[t, slot] * taps[1-t][m][n] * qtaps[m][n]**power
                z[t, n] = value
    else:
        # Independent direct-basis calculation for numerical equivalence checks.
        for t in (0, 1):
            for m in range(4):
                for k in range(4):
                    z[t] += main[t, m, k] * taps[t][m] * (dqtaps if t else qtaps)[m]**k
            for slot, (m, power) in enumerate(model["slots"]):
                z[t] += cross[t, slot] * taps[1-t][m] * qtaps[m]**power
    return z[0]+z[1], z[0]-z[1]


def phase_only_adapter(w1, w2):
    """Explicit CE projection needed by the fixed-amplitude ADS sweep model.

    This changes the unrestricted R4 output. It is an extra demo stage and is
    not included in old Work3 FPGA resource counts.
    """
    if min(np.min(abs(w1)), np.min(abs(w2))) < 1e-8:
        raise ValueError("Undefined phase at a near-zero SSMF output")
    return .5*np.exp(1j*np.angle(w1)), .5*np.exp(1j*np.angle(w2))
