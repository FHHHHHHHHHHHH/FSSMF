"""Offline inverse search over smooth mixed-mode AB/C drive laws."""
from dataclasses import asdict, dataclass
from itertools import product

import numpy as np
from scipy.interpolate import PchipInterpolator


@dataclass(frozen=True)
class DriveLaw:
    main_full: float
    aux_full: float
    aux_exponent: float
    angle_low_deg: float
    angle_high_deg: float

    def drives(self, load):
        """load=1 uses the indicated fractions of the 1 W branch amplitudes."""
        angle = self.angle_low_deg + (self.angle_high_deg - self.angle_low_deg) * load
        half = np.exp(0.5j * np.deg2rad(angle))
        return (self.main_full * load * half / np.sqrt(2),
                self.aux_full * load**self.aux_exponent * half.conj() / np.sqrt(2))


BASELINE = DriveLaw(1.0, 1.0, 1.0, 40.0, 40.0)


class Inverse:
    def __init__(self, law, result, load, peak_w):
        amp = np.sqrt(result["p_out_w"])
        amp[0] = 0.0
        # The usable branch is contiguous from rest; an unsafe gap cannot be crossed.
        invalid = (~result["safe"]) | (result["vds_min_v"] < 0.45)
        invalid[1:] |= np.diff(amp) <= 0
        bad = np.flatnonzero(invalid)
        end = bad[0] if len(bad) else len(load)
        if end < 2 or amp[end-1] < np.sqrt(peak_w):
            raise ValueError("trajectory does not cover requested output with headroom")
        self.law = law
        self.peak_w = peak_w
        axis = amp[:end] / np.sqrt(peak_w)
        self._load = PchipInterpolator(axis, load[:end], extrapolate=False)
        phase = np.angle(result["y"][:end])
        phase[0] = phase[1]
        self._phase = PchipInterpolator(axis, np.unwrap(phase), extrapolate=False)
        self._pdc = PchipInterpolator(axis, result["p_dc_w"][:end], extrapolate=False)
        self._pin = PchipInterpolator(axis, result["p_in_w"][:end], extrapolate=False)

    def drives(self, x):
        radius = np.abs(x)
        if np.any(radius > 1 + 1e-12) or not np.all(np.isfinite(x)):
            raise ValueError("normalized target must be finite and in the unit disk")
        radius = np.minimum(radius, 1.0)
        rot = np.exp(1j*(np.angle(x) - self._phase(radius)))
        w1, w2 = self.law.drives(self._load(radius))
        return w1*rot, w2*rot

    def cost(self, r, driver_efficiency):
        pdc, pin = self._pdc(r), self._pin(r)
        return pdc, pdc + pin / driver_efficiency


def search(rf, calibration_x, peak_w, driver_efficiency):
    # The exact baseline is a member of the candidate set.
    laws = [DriveLaw(*p) for p in product((0.70, 0.85, 1.0), (0.75, 1.0),
                                         (0.65, 1.0, 1.6, 2.2),
                                         (20., 40., 70., 100., 130.), (30., 40., 60.))]
    load = np.linspace(0., 1., 161)
    pool, rows = {}, []
    radius = np.abs(calibration_x)
    for law in laws:
        result = rf.forward(*law.drives(load))
        try:
            inv = Inverse(law, result, load, peak_w)
        except ValueError:
            rows.append({**asdict(law), "feasible": False, "mean_pa_dc_w": None,
                         "mean_pa_driver_dc_w": None})
            continue
        pdc, supply = inv.cost(radius, driver_efficiency)
        rows.append({**asdict(law), "feasible": True, "mean_pa_dc_w": float(np.mean(pdc)),
                     "mean_pa_driver_dc_w": float(np.mean(supply))})
        pool[law] = (inv, np.mean(pdc), np.mean(supply))
    if BASELINE not in pool:
        raise ValueError("equal-drive baseline cannot safely reach the requested peak")
    pa = min(pool.values(), key=lambda row: row[1])[0]
    supply = min(pool.values(), key=lambda row: row[2])[0]
    grid = np.linspace(0., 1., 129)
    pdc_rows, supply_rows = zip(*(v[0].cost(grid, driver_efficiency) for v in pool.values()))
    envelope = {"radius": grid, "min_family_pa_dc_w": np.min(pdc_rows, axis=0),
                "min_family_pa_driver_dc_w": np.min(supply_rows, axis=0)}
    return {"balanced": pool[BASELINE][0], "min_pa": pa, "min_supply": supply}, rows, envelope
