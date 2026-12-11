"""Signal generation and power accounting for the OPA/SSMF experiment."""
import csv
from pathlib import Path

import numpy as np
from scipy.signal import welch


FFT = 1024
ACTIVE = 28
FS = 737.28e6


def waveform(seed, symbols):
    """Independent rectangular OFDM symbols, 28 centered non-DC QPSK bins."""
    rng = np.random.default_rng(seed)
    half = ACTIVE // 2
    tones = np.r_[np.arange(-half, 0), np.arange(1, half+1)]
    iq = 2 * rng.integers(2, size=(symbols, len(tones), 2)) - 1
    grid = np.zeros((symbols, FFT), dtype=complex)
    grid[:, tones] = (iq[..., 0] + 1j * iq[..., 1]) / np.sqrt(2)
    x = np.fft.ifft(grid, axis=1).ravel()
    # This is command scaling before the PA. All methods get this identical target.
    return 0.95 * x / np.max(np.abs(x))


def metrics(x, target, drives, reference_drives, response, rectifier, loss_db, driver_eta):
    y = response["y"]
    error = np.mean(abs(y-target)**2) / np.mean(abs(target)**2)
    w1, w2 = drives
    r1, r2 = reference_drives
    drive_err = np.mean(abs(w1-r1)**2 + abs(w2-r2)**2) / np.mean(abs(r1)**2 + abs(r2)**2)
    # The link has no CP/window. Overlapping windows include transitions between
    # symbols; a separate aligned FFT measures distortion within each symbol.
    _, continuous = welch(y, fs=FS, window="hann", nperseg=FFT, noverlap=FFT//2,
                          nfft=FFT, return_onesided=False, detrend=False, scaling="density")
    in_symbol = np.mean(abs(np.fft.fft(y.reshape(-1, FFT), axis=1))**2, axis=0)
    bins = np.fft.fftfreq(FFT)*FFT
    half = ACTIVE // 2
    db = lambda ratio: float(10*np.log10(max(float(ratio), 1e-30)))

    def adjacent(spectrum):
        # All three bands have 29 bins (20.88 MHz at the configured sample rate).
        main = spectrum[np.abs(bins) <= half].sum()
        if not np.isfinite(main) or main <= 0:
            raise ValueError("No finite nonzero in-band RF output power for ACPR")
        left = spectrum[(bins >= -3*half-1) & (bins < -half)].sum()
        right = spectrum[(bins > half) & (bins <= 3*half+1)].sum()
        return db(left/main), db(right/main)

    acpr_left, acpr_right = adjacent(continuous)
    symbol_left, symbol_right = adjacent(in_symbol)
    pout = float(np.mean(response["p_out_w"]))
    pin = float(np.mean(response["p_in_w"]))
    pdc = float(np.mean(response["p_dc_w"]))
    gain = 10**(-loss_db/10)
    rx = y * np.sqrt(gain)
    eh, harvested, received = rectifier.harvest_from_waveform(rx)
    if received <= 0 or harvested <= 0:
        raise ValueError("Receiver RF/DC power collapsed to zero. Check the link loss and "
                         "target power; the rectifier treats mean RF power <= 1e-15 W as zero.")
    rx_inst = abs(rx)**2
    invalid_eh = (rx_inst < 1e-8) | (rx_inst > 10.)
    budgets = np.array((0., harvested, received, pout, pdc))
    tol = 1e-12 + 1e-12*np.maximum(abs(budgets[:-1]), abs(budgets[1:]))
    if not np.all(np.isfinite(budgets)) or np.any(np.diff(budgets) < -tol):
        raise ArithmeticError("RF/DC power balance failed")
    row = dict(n=len(x), target_rf_w=float(np.mean(abs(target)**2)), tx_rf_w=pout,
               pin_rf_w=pin, pa_dc_w=pdc, driver_dc_w=pin/driver_eta,
               de_pct=100*pout/pdc, pae_pct=100*(pout-pin)/pdc,
               rx_rf_w=received, rx_dc_w=harvested, eh_pct=100*eh,
               eta_pa_driver_e2e_pct=100*harvested/(pdc+pin/driver_eta),
               drive_nmse_db=db(drive_err), out_nmse_db=db(error), evm_pct=100*np.sqrt(error),
               acpr_welch_left_dbc=acpr_left, acpr_welch_right_dbc=acpr_right,
               symbol_bin_leakage_left_dbc=symbol_left, symbol_bin_leakage_right_dbc=symbol_right,
               unsafe_samples=int(np.sum(~response["safe"])),
               overdrive_samples=int(np.sum(np.maximum(response["pin1_w"],response["pin2_w"])>1+1e-10)),
               min_vds_v=float(np.min(response["vds_min_v"])),
               max_residual_a=float(np.max(response["residual_a"])),
               peak_pin1_w=float(np.max(response["pin1_w"])), peak_pin2_w=float(np.max(response["pin2_w"])),
               aux_off_pct=float(np.mean(response["idc2_a"] < 1e-12)*100),
               eh_out_of_range_samples=int(np.sum(invalid_eh)),
               eh_out_of_range_power_fraction=float(rx_inst[invalid_eh].sum()/rx_inst.sum()))
    return row


def export_csv(path, rows):
    rows = list(rows)
    with Path(path).open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
