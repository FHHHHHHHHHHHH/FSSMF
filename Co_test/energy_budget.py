"""Equal-harvest comparison and reconciliation of current RTL activity with PA samples."""
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from experiment import export_csv
from rf_model import OPA
from sources.rectifier_model import NonlinearRectifierModel
from trajectory import BASELINE, Inverse


def match_load(rf, rect, inverse, x, link_gain, desired_rx_dc_w):
    if not np.isfinite(desired_rx_dc_w) or desired_rx_dc_w <= 0:
        raise ValueError("equal-load comparison requires positive harvested DC")
    def residual(scale):
        if scale == 0:
            return -desired_rx_dc_w
        y = rf.forward(*inverse.drives(x*scale))["y"]
        return rect.harvest_from_waveform(np.sqrt(link_gain)*y)[1] - desired_rx_dc_w
    upper = 1/np.max(abs(x))
    # For usual link budgets RX DC is monotone over the bracket. Strong signals
    # can put the rectifier into roll-off; in that case keep the root nearest unity.
    if residual(upper) >= 0:
        return brentq(residual, 0, upper, xtol=1e-10)
    grid = np.linspace(0, upper, 25)
    delta = np.array([residual(scale) for scale in grid])
    pairs = np.flatnonzero(delta[1:]*delta[:-1] <= 0)
    if not pairs.size:
        raise ValueError("balanced reference cannot match harvested DC over its calibrated amplitude range")
    i = min(pairs, key=lambda k: abs(0.5*(grid[k]+grid[k+1])-1))
    return brentq(residual, grid[i], grid[i+1], xtol=1e-10)


def current_budget(out, manifest):
    """Use only the same capture's DC supplies and the checked RTL stimulus."""
    out = Path(out)
    current = out/"hardware_current.json"
    target_output = out/"energy_current.csv"
    if not current.exists():
        target_output.unlink(missing_ok=True)
        return []
    hw = json.loads(current.read_text(encoding="utf-8"))
    for field, filename in (("model_sha256","R4.npz"),("input_sha256","rtl_input.npz")):
        digest = hashlib.sha256((out/filename).read_bytes()).hexdigest()
        if hw.get(field) != digest:
            target_output.unlink(missing_ok=True)
            print("Current hardware capture uses different inputs; run --rtl for this configuration.")
            return []
    if not hw.get("complete") or {(h["architecture"],h["profile"]) for h in hw["records"]} != {
        (arch, rate) for arch in ("B","C") for rate in ("low","high")}:
        raise ValueError("incomplete B/C RTL activity records")
    with np.load(out/"rtl_input.npz") as data:
        sample_window = slice(128, 2176)
        x, w1, w2 = (data[k][sample_window] for k in ("x", "w1", "w2"))
    if x.size != 2048:
        raise ValueError("insufficient samples for routed SAIF acquisition window")
    rf, rect = OPA(), NonlinearRectifierModel()
    loss = 10**(-manifest["path_loss_db"]/10)
    eta, common = manifest["driver_eta"], manifest["common_w"]
    chosen = rf.forward(w1, w2)
    rx_w = rect.harvest_from_waveform(np.sqrt(loss)*chosen["y"])[1]
    load = np.linspace(0., 1., 161)
    inv = Inverse(BASELINE, rf.forward(*BASELINE.drives(load)), load, manifest["peak_target_w"])
    scale = match_load(rf, rect, inv, x, loss, rx_w)
    base = rf.forward(*inv.drives(scale*x))
    base_rx = rect.harvest_from_waveform(np.sqrt(loss)*base["y"])[1]
    if not np.all(chosen["safe"] & base["safe"]) or not np.isclose(base_rx, rx_w, atol=0, rtol=1e-7):
        raise ArithmeticError("load equality or OPA domain check failed for hardware window")
    def mean_supply(response):
        return float(np.mean(response["p_dc_w"])), float(np.mean(response["p_in_w"]))/eta
    pa, driver = mean_supply(chosen)
    bpa, bdriver = mean_supply(base)
    supply_base = bpa+bdriver+common
    rows = []
    for r in sorted(hw["records"], key=lambda h:(h["profile"]=="high",h["architecture"])):
        core = r["dynamic_w"]
        supply = pa+driver+common+core
        rows.append(dict(seed=manifest["test_seeds"][0],first_sample=128,samples=len(x),
            architecture=r["architecture"],rate=r["profile"],sample_rate_hz=r["sample_rate_hz"],
            rx_dc_w=rx_w,base_rx_dc_w=base_rx,base_command_scale=scale,common_w=common,
            tx_rf_w=float(np.mean(chosen["p_out_w"])),base_tx_rf_w=float(np.mean(base["p_out_w"])),
            pa_dc_w=pa,driver_dc_w=driver,core_dyn_w=core,dynamic_nj_per_pair=1e9*core/r["sample_rate_hz"],
            base_pa_dc_w=bpa,base_driver_dc_w=bdriver,base_incremental_core_w=0,
            breakeven_core_w=bpa+bdriver-pa-driver, modeled_supply_w=supply,
            base_modeled_supply_w=supply_base,source_saved_vs_base_w=supply_base-supply,
            source_saving_pct=100*(supply_base-supply)/supply_base,
            eta_dc_to_dc_pct=100*rx_w/supply,base_eta_dc_to_dc_pct=100*base_rx/supply_base,
            source_j_per_rx_mj=.001*supply/rx_w))
    export_csv(target_output, rows)
    return rows
