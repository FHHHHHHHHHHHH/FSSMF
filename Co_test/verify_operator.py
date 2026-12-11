"""Regression checks for command conservation, causal indexing and integer replay."""
import argparse
import json
from pathlib import Path

import numpy as np

from sources.ssmf_core import fixed_model
from ssmf_operator import SSMFModel, commands, fit_operator


def verify(seed=311):
    rng = np.random.default_rng(seed)
    # Fifteen full beats and a final three-lane beat exercise both dispatch paths.
    x = rng.uniform(size=63) * np.exp(2j*np.pi*rng.uniform(size=63))
    x[[0, -1]] = [0, 1]
    u1, u2 = commands(x)
    c, d = (u1+u2)/2, (u1-u2)/2
    target = np.column_stack((0.8*u1 + 0.2*u2, 0.7*u2 - 0.2j*u1))
    model = fit_operator(x, *target.T, ridge=0)
    fit_error = float(np.max(abs(np.column_stack(model.predict(x)) - target)))
    complement_error = float(np.max(abs(4*abs(c)**2 + 4*abs(d)**2 - 1)))
    # Exercise all taps, both cross terms and saturation with known large weights.
    def weights(shape):
        return 2.0*(rng.normal(size=shape) + 1j*rng.normal(size=shape))
    model = SSMFModel("R4", weights((2, 4, 4)), weights((2, 2)), 0)
    model.main[0, 0, 0] = 9-10j
    shared = np.column_stack(model.predict(x))
    independent = np.column_stack(model.predict(x, independent=True))
    float_equivalence = float(np.max(abs(independent-shared)))
    words = np.rint(32768*np.stack((np.column_stack((u1.real, u2.real)),
                                     np.column_stack((u1.imag, u2.imag))), axis=-1)).astype(np.int64)
    gold = np.stack(fixed_model(model.rtl_coefficients(), words[:, 0], words[:, 1]), axis=1)
    checks = []
    for bits, frac in ((12, 8), (14, 10), (18, 12), (18, 14), (20, 14)):
        for independent_state in (False, True):
            options = dict(bits=bits, frac=frac, independent=independent_state)
            u, v, parallel_stats = model.predict_fixed(x, **options)
            a, b, folded_stats = model.predict_fixed(x, folded=True, **options)
            fixed = np.column_stack((u, v))
            folded_max_lsb = int(np.max(abs(fixed - np.column_stack((a, b))))*32768)
            if folded_max_lsb != 0 or parallel_stats != folded_stats:
                raise AssertionError("Folded dispatch differs from two parallel modal engines")
            row = {"bits": bits, "fractional_bits": frac, "independent_state": independent_state,
                   "parallel_folded_max_lsb": folded_max_lsb, **parallel_stats}
            if (bits, frac) == (18, 14) and not independent_state:
                actual = np.rint(32768*np.stack((fixed.real, fixed.imag), axis=-1)).astype(np.int64)
                row["legacy_oracle_max_lsb"] = int(np.max(abs(actual - gold)))
                if row["legacy_oracle_max_lsb"] != 0 or row["coefficient_clipped_components"] < 2:
                    raise AssertionError("Q18.14 oracle parity or coefficient clipping check failed")
            checks.append(row)
    reconstructed = float(np.max(abs(u1+u2-x)))
    # A pure one-sample CM delay gives zero at reset and cannot see the record tail.
    impulse = np.zeros((2, 4, 4), complex)
    impulse[0, 1, 0] = 1
    delayed, _ = SSMFModel("R0", impulse, np.empty((2, 0)), 0).predict(x)
    causal_error = float(np.max(abs(delayed - np.r_[0, c[:-1]])))
    if max(fit_error, float_equivalence, reconstructed, complement_error, causal_error) > 1e-12:
        raise AssertionError("Float fit, command decomposition, complement or causal indexing differs")
    return {"seed": seed, "samples": len(x), "decomposition_max_abs": reconstructed,
            "command_complement_max_abs": complement_error, "direct_fit_max_abs": fit_error,
            "independent_shared_float_max_abs": float_equivalence,
            "causal_delay_max_abs": causal_error, "integer_cases": checks}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    data = json.dumps(verify(), indent=2, allow_nan=False)
    if args.output is None:
        print(data)
    else:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(data + "\n", encoding="utf-8")
