"""Constrained local inverses of the original OPA at selected equal-output powers."""
import argparse
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize

from experiment import export_csv, waveform
from rf_model import OPA
from trajectory import search


HEADROOM_V = .45   # Same continuous drain-voltage margin as trajectory.Inverse.
FRACTIONS = np.array([.3, 1., 2., 3.5, 4.5, 6., 8., 12., 16., 20.]) / 20.


def _vars(w1, w2, rf):
    u = np.array([abs(w1) / rf.model.w_ref, abs(w2) / rf.model.w_ref,
                  np.angle(w1 * np.conj(w2)) / np.pi])
    if u[0] == 0 or u[1] == 0:
        u[2] = 0.
    return u


def _equal_power_seed(inv, target, peak, rf, measure):
    """Refine the same smooth drive law to an equal-power point, without interpolation error."""
    initial = _vars(*inv.drives(np.sqrt(target / peak)), rf)
    initial_load = initial[0] / inv.law.main_full

    def error(load):
        return measure(_vars(*inv.law.drives(load), rf))[0] - target

    width = 1 / 160.
    lo, hi = max(0., initial_load - width), min(1., initial_load + width)
    while error(lo) * error(hi) > 0 and width < 1:
        width *= 2
        lo, hi = max(0., initial_load - width), min(1., initial_load + width)
    exact = brentq(error, lo, hi, xtol=1e-12)
    return _vars(*inv.law.drives(exact), rf)


def run_pointwise(output_dir, rf, refs, peak_w, driver_efficiency):
    """Write pointwise_reference.csv; refs are the three selected trajectory.Inverse objects.

    Optimize two branch amplitudes and signed differential phase. Eliminate the
    common phase analytically by rotating the complex PA output to the real target.
    Each problem retains its feasible smooth reference as a fallback.
    """
    if peak_w <= 0 or not 0 < driver_efficiency <= 1:
        raise ValueError("peak_w must be positive and driver_efficiency in (0,1]")
    ref_power = rf.model.p_in_ref_w
    off_cutoff = -rf.model.b[1] / (rf.model.kappa_g[1] * rf.model.w_ref)
    # u[0:2] are fractions of the reference amplitudes; u[2] is delta/pi.
    limits = np.sqrt(1. / ref_power)
    if off_cutoff >= limits[1]:
        raise ValueError("Class-C turn-on must be reachable below the 1 W input limit")

    @lru_cache(maxsize=16384)
    def evaluate(u):
        p = ref_power * np.square(u[:2])
        z = rf.evaluate(*p, 180.*u[2])
        dc = float(z["p_dc_w"])
        return np.array([float(z["p_out_w"]), float(z["vds_min_v"]),
                         dc, dc + np.sum(p) / driver_efficiency])

    def measure(u):
        return evaluate(tuple(u))

    m1, m2, ph = np.meshgrid(np.linspace(.03, limits[0], 13),
                             np.linspace(off_cutoff + .003, limits[1], 10),
                             np.linspace(-1., 1., 25), indexing="ij")
    coarse = np.column_stack((m1.ravel(), m2.ravel(), ph.ravel()))
    c = rf.evaluate(ref_power[0]*coarse[:, 0]**2, ref_power[1]*coarse[:, 1]**2,
                    180.*coarse[:, 2])
    valid = c["safe"] & (c["vds_min_v"] >= HEADROOM_V)
    axes = coarse[valid]
    cp = c["p_out_w"][valid]
    cdc = c["p_dc_w"][valid]
    csupply = cdc + c["p_in_w"][valid] / driver_efficiency
    ramp = np.linspace(0., limits[0], 161)
    ab_power = rf.evaluate(ref_power[0]*ramp**2, 0., 0.)["p_out_w"]
    previous = {}
    rows = []
    for target in (FRACTIONS * peak_w)[::-1]:
        seeds = {name: _equal_power_seed(ref, target, peak_w, rf, measure)
                 for name, ref in refs.items()}
        bounds = [(0., limits[0]), (off_cutoff, limits[1]), (-1., 1.)]
        single = []
        for k in np.flatnonzero((ab_power[:-1]-target)*(ab_power[1:]-target) <= 0):
            root = brentq(lambda a: measure((a, 0., 0.))[0]-target,
                          ramp[k], ramp[k+1], xtol=1e-12)
            single.append(np.array([root, 0., 0.]))
        for name, idx, ccost in (("min_pa", 2, cdc), ("min_supply", 3, csupply)):
            tol_w = 2e-7 * max(1., target)

            def feasible(u):
                if np.any(u[:2] < 0) or np.any(u[:2] > limits + 1e-10):
                    return False
                val = measure(u)
                return abs(val[0]-target) <= tol_w and val[1] >= HEADROOM_V-1e-7

            def constraints(u):
                val = measure(u)
                return (val[0]-target)/max(1., target), (val[1]-HEADROOM_V)/rf.model.VDD

            # Select distinct seeds close in output power and good in the objective.
            rank = ccost / max(1., target) + 8.*np.abs(np.log(np.maximum(cp, 1e-12)/target))
            starts = []
            originals = list(seeds.values())
            if name in previous:
                originals.insert(0, previous[name])
            for candidate in originals:
                v = np.clip(candidate, [b[0] for b in bounds], [b[1] for b in bounds])
                if all(np.linalg.norm(v-s) > .03 for s in starts):
                    starts.append(v)
            coarse_starts = 0
            for j in np.argsort(rank):
                v = axes[j]
                if all(np.linalg.norm(v-s) >= .22 for s in starts):
                    starts.append(v)
                    coarse_starts += 1
                    if coarse_starts == 3:
                        break
            candidates = [(f"smooth_{key}", v) for key, v in seeds.items() if feasible(v)]
            candidates.extend(("single_AB", v) for v in single if feasible(v))
            n_converged = 0
            for start in starts:
                solve = minimize(lambda u: measure(u)[idx]/max(1., target), start,
                                 bounds=bounds, method="SLSQP",
                                 constraints=[{"type":"eq", "fun":lambda u:constraints(u)[0]},
                                              {"type":"ineq", "fun":lambda u:constraints(u)[1]}],
                                 options={"ftol":2e-9, "maxiter":45, "eps":1e-6})
                if solve.success and feasible(solve.x):
                    candidates.append(("SLSQP", solve.x))
                    n_converged += 1
            if not feasible(seeds[name]) or not candidates:
                raise ArithmeticError(f"equal-output reference is infeasible at {target:g} W")
            best_cost = min(measure(v)[idx] for _, v in candidates)
            # Choose the lowest RF input in ties at the numerical objective tolerance.
            method, best = min(((origin, v) for origin, v in candidates
                                if measure(v)[idx] <= best_cost + 1e-8),
                               key=lambda item: np.dot(ref_power, item[1][:2]**2))
            previous[name] = best
            pin = ref_power * best[:2]**2
            pout, de, pae, d = rf.reference(*pin, float(best[2]*180.))
            min_vds = rf.model.VDD - np.max(abs(d["vb"]))
            if (abs(pout-target) > tol_w or min_vds < HEADROOM_V-1e-7
                    or d["residual_norm"] > 1e-7 or np.min(d["P_diss"]) < -1e-8
                    or d["net_power_balance_err"] > 1e-7):
                raise ArithmeticError("independent scalar OPA validation failed")
            smooth = measure(seeds[name])
            dc = d["P_DC_W"]
            supply = dc + pin.sum()/driver_efficiency
            value = dc if name == "min_pa" else supply
            if value > smooth[idx] + 1e-7:
                raise ArithmeticError("optimizer lost its own feasible reference")
            psi = -np.angle(d["vo"])
            drives = rf.model.w_ref * best[:2] * np.exp(1j*(psi + np.array([1, -1])*best[2]*np.pi/2))
            replay = rf.forward(*drives)
            waveform_error = abs(replay["y"] - np.sqrt(target))
            if not replay["safe"] or waveform_error > 3e-6 * max(1., np.sqrt(target)):
                raise ArithmeticError("positive-real complex target reconstruction failed")
            rows.append(dict(target_rf_w=float(target), objective=name, best_method=method,
                             starts=len(starts), successful_SLSQP=n_converged,
                             feasible_candidates=len(candidates), driver_eta=driver_efficiency,
                             pin1_w=pin[0], pin2_w=pin[1], phi1_minus_phi2_deg=best[2]*180.,
                             common_phase_deg=np.rad2deg(psi), w1_re=drives[0].real,
                             w1_im=drives[0].imag, w2_re=drives[1].real, w2_im=drives[1].imag,
                             tx_rf_w=pout, output_error_w=pout-target,
                             complex_target_error_sqrt_w=float(waveform_error),
                             min_vds_v=min_vds, idc2_a=d["IDC"][1],
                             pa_dc_w=dc, pa_driver_dc_w=supply, de_pct=de, pae_pct=pae,
                             smooth_pa_dc_w=smooth[2], smooth_pa_driver_dc_w=smooth[3],
                             smooth_pin1_w=ref_power[0]*seeds[name][0]**2,
                             smooth_pin2_w=ref_power[1]*seeds[name][1]**2,
                             smooth_delta_deg=180.*seeds[name][2],
                             smooth_objective_w=smooth[idx], best_objective_w=value,
                             saved_vs_smooth_w=smooth[idx]-value))
    rows.sort(key=lambda row:(row["target_rf_w"], row["objective"]))
    out = Path(output_dir)
    out.mkdir(exist_ok=True, parents=True)
    export_csv(out/"pointwise_reference.csv", rows)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent/"results")
    parser.add_argument("--peak-w", type=float, default=20.)
    parser.add_argument("--driver-eta", type=float, default=.4)
    args = parser.parse_args()
    radio = OPA()
    references, _, _ = search(radio, waveform(7301, 4), args.peak_w, args.driver_eta)
    run_pointwise(args.out, radio, references, args.peak_w, args.driver_eta)
