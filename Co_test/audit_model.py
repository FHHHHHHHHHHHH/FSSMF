"""Reproduce the numerical and physical checks in model_audit.md."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from rf_model import OPA
from sources.opa_model import AsymmetricChireixOPA, opa


def _carrier_grid(n_theta):
    model = AsymmetricChireixOPA()
    model.N_theta = n_theta
    model.theta = 2 * np.pi * np.arange(n_theta) / n_theta
    model.dtheta = 2 * np.pi / n_theta
    model.exp_jtheta = np.exp(1j * model.theta)
    model.exp_minus_jtheta = model.exp_jtheta.conj()
    return model


def _reference_check(radio, points):
    batch = radio.evaluate(*points.T)
    errors = {"y_sqrt_w": [], "pout_w": [], "pdc_w": [], "de_pp": [], "pae_pp": []}
    for i, (p1, p2, delta) in enumerate(points):
        pout, de, pae, detail = radio.reference(p1, p2, delta)
        expected_y = np.sqrt(radio.model.YL / 2) * detail["vo"]
        errors["y_sqrt_w"].append(abs(batch["y"][i] - expected_y))
        errors["pout_w"].append(abs(batch["p_out_w"][i] - pout))
        errors["pdc_w"].append(abs(batch["p_dc_w"][i] - detail["P_DC_W"]))
        errors["de_pp"].append(abs(batch["de_pct"][i] - de))
        errors["pae_pp"].append(abs(batch["pae_pct"][i] - pae))
    return {key: float(np.max(samples)) for key, samples in errors.items()}


def run_audit(output_dir):
    radio = OPA()
    m = radio.model
    root = Path(__file__).resolve().parent
    source = root / "sources" / "opa_model.py"
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261128)
    anchors = [[1., 1., 40.], [1., 1., 50.], [1., 1., -40.], [1., 1., 0.],
               [10**(-.6), 10**(-.7), 100.], [10**(-1.07), 0., 0.],
               [10**(-1.45), 0., 0.], [0., .1, 180.], [0., 0., 0.]]
    random_points = rng.uniform([0., 0., -180.], [1., 1., 180.], size=(96, 3))
    points = np.vstack((anchors, random_points))
    scalar_errors = _reference_check(radio, points)
    for key in scalar_errors:
        assert scalar_errors[key] < 1e-7, key
    custom = OPA(combiner_mode="symmetric", p_in_ref_dbm=(28., 29.), h=(4., 6.))
    custom_errors = _reference_check(custom, points[:20])
    assert max(custom_errors.values()) < 1e-7

    p1, p2, angle = np.array(anchors).T
    samples = radio.evaluate(p1, p2, angle)
    cases = []
    metrics = ("p_out_w", "p_dc_w", "de_pct", "pae_pct", "vds_min_v", "idc2_a")
    for i in range(len(p1)):
        cases.append(dict(pin1_w=p1[i], pin2_w=p2[i], delta_deg=angle[i],
                          **{key: float(samples[key][i]) for key in metrics},
                          safe=bool(samples["safe"][i])))
    dbm_result = opa(30., 30., 40., power_unit="dBm")
    dbm_error_w = abs(10**((dbm_result[0] - 30.) / 10.) - samples["p_out_w"][0])
    assert dbm_error_w < 1e-8 and abs(dbm_result[1] - samples["de_pct"][0]) < 1e-7
    assert samples["safe"][0] and not samples["safe"][2]
    assert abs(samples["p_dc_w"][-1] - .658) < 1e-6
    assert samples["p_out_w"][-1] < 1e-20
    cutoff_mag = -m.b[1] / m.kappa_g[1]
    cutoff_w = m.p_in_ref_w[1] * (cutoff_mag / m.w_ref)**2
    threshold = radio.evaluate(.1, np.array([.99, 1.01]) * cutoff_w, 0.)
    assert threshold["idc2_a"][0] == 0 and threshold["idc2_a"][1] > 0

    # A physical common rotation leaves powers unchanged. Direct rotations on
    # the fixed carrier-integration grid show the finite angular quadrature error.
    phase_diff = np.deg2rad(random_points[:, 2])
    common = rng.uniform(-np.pi, np.pi, len(random_points))
    w = m.w_ref * np.sqrt(random_points[:, :2])
    w1 = w[:, 0] * np.exp(1j * (common + .5*phase_diff))
    w2 = w[:, 1] * np.exp(1j * (common - .5*phase_diff))
    rotated = radio.forward(w1, w2)
    canonical = radio.evaluate(*random_points.T)
    rotations = np.abs(rotated["y"] - canonical["y"] * np.exp(1j*common))
    assert rotations.max() < 1e-9
    grid512 = _carrier_grid(512)
    grid_error = []
    absolute_rotation_error = []
    for i, (a, b) in enumerate(zip(w1, w2)):
        if not rotated["safe"][i]:
            continue
        direct = m.solve_operating_point(a, b)
        fine = grid512.solve_operating_point(w[i, 0]*np.exp(.5j*phase_diff[i]),
                                             w[i, 1]*np.exp(-.5j*phase_diff[i]))
        absolute_rotation_error.append(abs(np.sqrt(m.YL / 2) * direct["vo"] - rotated["y"][i]))
        grid_error.append((abs(fine["P_out_W"] - rotated["p_out_w"][i]),
                           abs(fine["DE"] - rotated["de_pct"][i])))
    assert grid_error
    edges = np.deg2rad([179.9999, -179.9999, 180., -180.])
    edge_y = radio.forward(.25 * np.exp(1j*edges), np.full(4, .17))["y"]
    edge_delta = np.max(np.abs(edge_y - edge_y[0]))
    assert edge_delta < 2e-5

    # Fixed Cartesian grid in power, with both signs of differential phase.
    powers = np.linspace(0., 1., 11)
    delta_deg = np.arange(-180., 180., 5.)
    p1g, p2g, dg = np.meshgrid(powers, powers, delta_deg, indexing="ij")
    grid = radio.evaluate(p1g, p2g, dg)
    ok = grid["safe"]
    assert np.any(ok) and np.any(~ok)
    assert grid["net_error_w"].max() < 1e-7
    assert np.all(grid["vds_grid_min_v"] + 1e-12 >= grid["vds_min_v"])
    assert np.all(grid["pae_pct"][ok] <= grid["de_pct"][ok] + 1e-10)
    assert np.max(grid["de_pct"][ok]) <= 100
    full_delta = np.arange(-180., 181., 1.)
    full = radio.evaluate(1., 1., full_delta)
    eligible = np.flatnonzero(full["safe"])
    hi_rf = eligible[np.argmax(full["p_out_w"][eligible])]
    hi_de = eligible[np.argmax(full["de_pct"][eligible])]
    hermitian_y = .5 * (m.Y3x3 + m.Y3x3.conj().T)
    eig = np.linalg.eigvalsh(hermitian_y)
    assert np.min(eig) >= 0 and abs(m.Y_in1_off.imag) < 1e-12
    results = dict(
        source="OPA建模/class_OPA/opa_model.py", sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        carrier_bins=m.N_theta, default_h_w=radio.h.tolist(), independent_seed=20261128,
        reference_points=len(points), max_abs_scalar_errors=scalar_errors,
        custom_reference_points=20, custom_max_abs_scalar_errors=custom_errors,
        anchor_points=cases, dbm_vs_w_error_w=float(dbm_error_w),
        aux_gate_threshold_mag=float(cutoff_mag), aux_gate_threshold_pin_w=float(cutoff_w),
        cutoff_99_and_101_pct_idc2_a=threshold["idc2_a"].tolist(),
        off_main_load_ohm=float(1/m.Y_in1_off.real),
        off_main_susceptance_s=float(m.Y_in1_off.imag),
        passive_conductance_eigenvalues_s=eig.tolist(), bc1_s=float(m.Bc1),
        max_common_phase_covariance_error_sqrt_w=float(rotations.max()),
        max_wrapped_edge_variation_sqrt_w=float(edge_delta),
        safe_random_quadrature_points=len(grid_error),
        max_direct_vs_rotated_128_y_error_sqrt_w=float(np.max(absolute_rotation_error)),
        max_128_vs_512_pout_error_w=float(np.max(grid_error, axis=0)[0]),
        max_128_vs_512_de_error_pp=float(np.max(grid_error, axis=0)[1]),
        cartesian_grid=dict(pin_each_w=powers.tolist(), delta_deg_exclusive_stop=[-180, 180, 5],
                            count=ok.size, safe=int(ok.sum()),
                            max_residual_a=float(grid["residual_a"].max()),
                            max_combiner_balance_error_w=float(grid["net_error_w"].max()),
                            max_voltage_grid_optimism_v=float(
                                np.max(grid["vds_grid_min_v"] - grid["vds_min_v"]))),
        full_power_1deg_sweep=dict(safe_count=len(eligible), n=len(full_delta),
                                   safe_angle_min_deg=float(full_delta[eligible[0]]),
                                   safe_angle_max_deg=float(full_delta[eligible[-1]]),
                                   peak_pout_angle_deg=float(full_delta[hi_rf]),
                                   peak_pout_w=float(full["p_out_w"][hi_rf]),
                                   peak_de_angle_deg=float(full_delta[hi_de]),
                                   peak_de_pct=float(full["de_pct"][hi_de])))
    with (out / "opa_audit.json").open("w", encoding="utf-8") as handle:
        json.dump(results, handle, indent=2, ensure_ascii=False, allow_nan=False)
        handle.write("\n")
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "results")
    audit = run_audit(parser.parse_args().out)
    print(f"OPA audit passed at {audit['reference_points']} default scalar operating points.")
