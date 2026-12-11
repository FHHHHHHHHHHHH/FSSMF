"""Verify a completed run from its saved coefficients, sample words and RF/power data."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

from hardware_evidence import ARCHIVE, INDEX, audit, power_fields, usage
from rf_model import OPA
from sources.rectifier_model import NonlinearRectifierModel
from sources.ssmf_core import fixed_model
from ssmf_operator import SSMFModel, commands
from trajectory import BASELINE, Inverse


HERE = Path(__file__).resolve().parent


def rows(file):
    with file.open(encoding="utf-8-sig", newline="") as source:
        return list(csv.DictReader(source))


def close(actual, expected, label, rtol=2e-9, atol=1e-13):
    if not np.allclose(actual, expected, rtol=rtol, atol=atol):
        largest = float(np.max(abs(np.asarray(actual) - np.asarray(expected))))
        raise ValueError(f"{label} differs; maximum absolute error {largest:.8g}")


def check(condition, label):
    if not condition:
        raise ValueError(label)


def check_scalar_samples(radio, w1, w2, response):
    # Use the unmodified scalar top function at records spanning the drive range.
    samples = (0, len(w1)//2, len(w1)-1, np.argmin(abs(w1)), np.argmax(abs(w2)))
    m = radio.model
    for i in np.unique(samples):
        a, b = w1[i], w2[i]
        p1, p2 = m.p_in_ref_w * (np.abs([a,b])/m.w_ref)**2
        delta = np.angle(a*np.conj(b)) if a and b else 0.
        psi = np.angle(a)-delta/2 if a else np.angle(b)+delta/2
        prf, de, pae, detail = radio.reference(p1, p2, np.rad2deg(delta))
        y = detail["vo"] * np.sqrt(m.YL/2) * np.exp(1j*psi)
        close(y, response["y"][i], "scalar opa() complex envelope", atol=2e-10)
        close([prf, detail["P_DC_W"], de, pae],
              [response[k][i] for k in ("p_out_w", "p_dc_w", "de_pct", "pae_pct")],
              "scalar opa() power and efficiency", atol=1e-8)


def check_record(out, seed, settings, records, model, radio, rectifier):
    q15_scale = 2**15
    with np.load(out/f"waveforms_{seed}.npz", allow_pickle=False) as data:
        x = data["x"]
        check(len(x) == settings["fft"]*settings["symbols"], f"Unmatched record length {seed}")
        target = np.sqrt(settings["peak_target_w"])*x
        close(data["target_sqrt_w"], target, "complex target")
        pair = np.column_stack(commands(x))
        close(pair.sum(axis=1), x, "command reconstruction")
        command_words = np.rint(np.stack((pair.real, pair.imag), axis=-1)*q15_scale).astype(np.int64)
        iq1, iq2 = fixed_model(model.rtl_coefficients(), command_words[:, 0], command_words[:, 1])
        fixed = (iq1[:, 0]+1j*iq1[:, 1])/q15_scale, (iq2[:, 0]+1j*iq2[:, 1])/q15_scale
        loads = {}
        for case in ("R4_18_14", "balanced_rx_matched", "balanced_inverse", "supply_inverse"):
            row = records[(int(seed), case)]
            check(int(row["n"]) == len(x), f"Wrong CSV sample count {seed}/{case}")
            w1, w2 = data[case+"_w1"], data[case+"_w2"]
            if case == "R4_18_14":
                for expected, actual in zip(fixed, (w1, w2)):
                    check(np.array_equal(expected, actual), f"Legacy RTL word mismatch {seed}")
            response = radio.forward(w1, w2)
            for key in ("y", "p_in_w", "p_out_w", "p_dc_w", "vds_min_v"):
                close(response[key], data[case+"_"+key], f"OPA sample trace {seed}/{case}/{key}")
            check(np.all(response["safe"]) and np.array_equal(response["safe"], data[case+"_safe"]),
                  f"Unsafe operating point {seed}/{case}")
            check(response["vds_min_v"].min() >= .45-1e-8, f"Drain-voltage headroom lost {seed}/{case}")
            check(max(np.max(response[k]) for k in ("pin1_w", "pin2_w")) <= 1 + 1e-10,
                  f"Branch exceeds 1 W {seed}/{case}")
            if case == "R4_18_14":
                check_scalar_samples(radio, w1, w2, response)
            y = response["y"]
            p_rf = abs(y)**2
            pout = np.mean(p_rf)
            close(p_rf, response["p_out_w"], "complex envelope power identity")
            pin = np.mean(2*(abs(w1)**2 + abs(w2)**2))  # default 1 W per reference drive
            pdc = np.mean(response["p_dc_w"])
            rx = p_rf*10**(-settings["path_loss_db"]/10)
            efficiency = rectifier.efficiency_cw(10*np.log10(np.maximum(rx, 1e-15)*1000))
            harvested = np.mean(rx*efficiency)
            loads[case] = harvested
            drv_dc = pin/settings["driver_eta"]
            summary = {"target_rf_w": np.mean(abs(target)**2), "tx_rf_w": pout, "pin_rf_w": pin,
                       "pa_dc_w": pdc, "driver_dc_w": drv_dc, "de_pct": 100*pout/pdc,
                       "pae_pct": 100*(pout-pin)/pdc, "rx_rf_w": np.mean(rx),
                       "rx_dc_w": harvested, "eh_pct": 100*harvested/np.mean(rx),
                       "eta_pa_driver_e2e_pct": 100*harvested/(pdc+drv_dc)}
            for field, value in summary.items():
                close(float(row[field]), value, f"CSV {seed}/{case}/{field}", atol=1e-17)
        close(loads["balanced_rx_matched"], loads["R4_18_14"], f"Matched RX DC {seed}",
              rtol=1e-7, atol=1e-18)


def check_reference_table(out, radio, peak):
    source = rows(out/"reference_trajectories.csv")
    for key in ("balanced", "min_pa", "min_supply"):
        group = [row for row in source if row["reference"] == key]
        check(len(group) >= 2, f"Missing reference grid {key}")
        def column(name):
            return np.array([float(row[name]) for row in group])
        x = column("radius")
        check(x[0] == 0 and x[-1] == 1 and np.all(np.diff(x) > 0), "Reference radius grid")
        close(column("target_rf_w"), peak*x*x, "Reference power grid")
        response = radio.forward(column("w1_re")+1j*column("w1_im"), column("w2_re")+1j*column("w2_im"))
        for field, rfkey in (("pin1_w", "pin1_w"), ("pin2_w", "pin2_w"), ("tx_rf_w", "p_out_w"),
                             ("pa_dc_w", "p_dc_w"), ("de_pct", "de_pct"), ("pae_pct", "pae_pct"),
                             ("min_vds_v", "vds_min_v")):
            close(column(field), response[rfkey], f"Reference {key}/{field}")
        check(np.all(response["safe"]) and min(response["vds_min_v"]) >= .45-1e-8
              and max(column("pin1_w").max(), column("pin2_w").max()) <= 1 + 1e-10,
              f"Infeasible reference {key}")


def checksum(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def check_current(out):
    info = json.loads((out/"hardware_current.json").read_text(encoding="utf-8"))
    check(info["complete"] and checksum(out/"R4.npz") == info["model_sha256"]
          and checksum(out/"rtl_input.npz") == info["input_sha256"], "Stale current hardware data")
    inputs = out/"hardware_current"/"inputs"
    check(checksum(inputs/"config.hex") == info["config_sha256"], "RTL coefficient digest")
    expected = (inputs/"expected.hex").read_text().splitlines()
    check(len(expected) == 544, "RTL replay length")
    seen = {}
    for row in info["records"]:
        folder = out/row["reports"]
        raw = power_fields((folder/"power_saif.rpt").read_text())
        util = usage((folder/"resources.rpt").read_text())
        for key in ("dynamic_w", "total_on_chip_w", "matched_nets", "total_nets"):
            close(row[key], raw[key], f"Current SAIF {key}")
        for key in util:
            check(util[key] == row[key], f"Current routed resource {key}")
        check((folder/"rtl_output.hex").read_text().lower().splitlines() == expected
              and row["integer_word_mismatches"] == 0, "Current RTL replay mismatch")
        with gzip.open(folder/"activity.saif.gz", "rb") as source:
            check(hashlib.sha256(source.read()).hexdigest() == row["saif_sha256"], "Current SAIF digest")
        seen[row["architecture"], row["profile"]] = row["dynamic_w"]
    check(set(seen) == {("B","high"), ("B","low"), ("C","high"), ("C","low")}, "Missing B/C power profile")
    return seen


def check_current_budget(out, settings, power, radio, rectifier):
    budget = rows(out/"energy_current.csv")
    check(len(budget) == 4 and {(r["architecture"], r["rate"]) for r in budget} == set(power),
          "Missing current energy operating point")
    initial_seed = int(settings["test_seeds"][0])
    with (np.load(out/"rtl_input.npz", allow_pickle=False) as rtl,
          np.load(out/f"waveforms_{initial_seed}.npz", allow_pickle=False) as full):
        sample_window = slice(128, 2176)
        for k in ("x", "w1", "w2"):
            key = k if k == "x" else "R4_18_14_"+k
            check(np.array_equal(rtl[k][sample_window], full[key][sample_window]),
                  f"RTL sample window differs from held-out seed for {k}")
        x, w1, w2 = (rtl[k][sample_window] for k in ("x", "w1", "w2"))
    check(len(x) == 2048, "Missing SAIF-window input")
    scale = float(budget[0]["base_command_scale"])
    load = np.linspace(0., 1., 161)
    baseline = Inverse(BASELINE, radio.forward(*BASELINE.drives(load)), load, settings["peak_target_w"])
    selected = radio.forward(w1, w2)
    balanced = radio.forward(*baseline.drives(x*scale))

    def supplies(result):
        check(np.all(result["safe"]), "Unsafe drives in matched hardware window")
        rx = np.abs(result["y"])**2 * 10**(-settings["path_loss_db"]/10)
        eff = rectifier.efficiency_cw(10*np.log10(1000*np.maximum(rx, 1e-15)))
        return (np.mean(rx*eff), np.mean(result["p_dc_w"]),
                np.mean(result["p_in_w"])/settings["driver_eta"], np.mean(result["p_out_w"]))
    rx, pa, driver, rf = supplies(selected)
    base_rx, base_pa, base_driver, base_rf = supplies(balanced)
    close(base_rx, rx, "Hardware-window matched RX DC", rtol=1e-7, atol=1e-18)
    common = settings["common_w"]
    base_supply = base_pa + base_driver + common
    current_info = json.loads((out/"hardware_current.json").read_text(encoding="utf-8"))
    rates = {(r["architecture"],r["profile"]):r["sample_rate_hz"] for r in current_info["records"]}
    for row in budget:
        key = row["architecture"], row["rate"]
        check(int(row["seed"]) == initial_seed and int(row["samples"]) == 2048
              and int(row["first_sample"]) == 128, "Wrong current budget window")
        core = power[key]
        total = pa + driver + core + common
        expected = {"rx_dc_w": rx, "base_rx_dc_w": base_rx, "base_command_scale": scale,
                    "core_dyn_w": core, "base_incremental_core_w": 0, "sample_rate_hz": rates[key],
                    "dynamic_nj_per_pair": 1e9*core/rates[key], "common_w": common,
                    "tx_rf_w": rf, "base_tx_rf_w": base_rf, "pa_dc_w": pa, "driver_dc_w": driver,
                    "base_pa_dc_w": base_pa, "base_driver_dc_w": base_driver,
                    "modeled_supply_w": total, "base_modeled_supply_w": base_supply,
                    "source_saved_vs_base_w": base_supply-total, "breakeven_core_w": base_supply-pa-driver-common,
                    "source_saving_pct": 100*(base_supply-total)/base_supply,
                    "eta_dc_to_dc_pct": 100*rx/total, "base_eta_dc_to_dc_pct": 100*base_rx/base_supply,
                    "source_j_per_rx_mj": .001*total/rx}
        for field, value in expected.items():
            close(float(row[field]), value, f"Current power budget {key}/{field}", atol=1e-16)


def verify(out):
    settings = json.loads((out/"run_manifest.json").read_text(encoding="utf-8"))
    archived = rows(out/"test_metrics.csv")
    records = {(int(r["seed"]),r["case"]):r for r in archived}
    check(len(records) == len(archived) == settings["rows"], "Duplicate or missing RF metric rows")
    radio, rectifier = OPA(), NonlinearRectifierModel()
    model = SSMFModel.load(out/"R4.npz")
    check(model.coefficient_count == 36 and model.structure == "R4", "Unexpected deployment model")
    for coeff in (model.main, model.cross):
        words = np.rint(np.stack((coeff.real, coeff.imag))*16384)
        check(words.min() >= -131072 and words.max() <= 131071, "Q18.14 coefficients clipped")
    for seed in settings["test_seeds"]:
        check_record(out, seed, settings, records, model, radio, rectifier)
    check_reference_table(out, radio, settings["peak_target_w"])
    checked = []
    if ARCHIVE.exists() and INDEX.exists():
        historical = audit()
        saved = json.loads(INDEX.read_text(encoding="utf-8"))
        check(saved == historical, "Historical hardware index differs from archived reports")
        checked.append("historical routed reports")
    if (out/"energy_historical.csv").exists():
        with_power = json.loads(INDEX.read_text(encoding="utf-8"))["profiles"]
        core = {(r["architecture"],r["profile"]):r["dynamic_w"] for r in with_power
                if r["base"] == "M4K3S2_q18"}
        for row in rows(out/"energy_historical.csv"):
            reference = records[(int(row["seed"]), row["case"])]
            dynamic = 0 if row["case"] == "balanced_rx_matched" else core[row["architecture"], row["rate"]]
            total = float(reference["pa_dc_w"]) + float(reference["driver_dc_w"]) + settings["common_w"] + dynamic
            harvested = float(reference["rx_dc_w"])
            for field, value in (("core_dyn_w", dynamic), ("modeled_supply_w", total),
                                 ("rx_dc_w", harvested), ("eta_dc_to_dc_pct", 100*harvested/total),
                                 ("source_j_per_rx_mj", .001*total/harvested)):
                close(float(row[field]), value, f"Historical power balance {field}", atol=1e-16)
        checked.append("historical energy budget")
    if (out/"hardware_current.json").exists():
        current = check_current(out)
        checked.append("current XSim outputs and routed SAIF")
        if (out/"energy_current.csv").exists():
            check_current_budget(out, settings, current, radio, rectifier)
            checked.append("matched SAIF-window budget")
    elif (out/"energy_current.csv").exists():
        raise ValueError("Current energy budget lacks its hardware_current.json evidence")
    print(f"Verified {len(settings['test_seeds'])} test records: Q18.14 words, OPA, DE, PAE, "
          f"RX DC, matched loads and 3 reference grids. Power evidence: {', '.join(checked) or 'none present'}.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE/"results", help="Completed run directory to verify")
    verify(p.parse_args().out.resolve())
