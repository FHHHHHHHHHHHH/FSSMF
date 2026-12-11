"""Batch OPA bridge. Normalized complex drives in, watts and sqrt(watt) out.

The component values and the scalar reference solver come from the unchanged
sources/opa_model.py. The batch solver evaluates its carrier-grid residual and
analytic Jacobian. No gain/efficiency curve is fitted or interpolated.
"""
import numpy as np

from sources.opa_model import AsymmetricChireixOPA, opa


class OPA:
    def __init__(self, combiner_mode="asymmetric", p_in_ref_dbm=(30., 30.),
                 h=(0., 0.), chunk_size=256):
        self.mode = combiner_mode
        self.ref_dbm = tuple(p_in_ref_dbm)
        self.h = np.asarray(h, dtype=float)
        if self.h.shape != (2,) or not np.all(np.isfinite(self.h) & (self.h >= 0)):
            raise ValueError("h must contain two finite, nonnegative dissipation states in W")
        if (np.shape(self.ref_dbm) != (2,) or not np.all(np.isfinite(self.ref_dbm))
                or not isinstance(chunk_size, int) or chunk_size < 1):
            raise ValueError("two finite calibration powers in dBm and a positive chunk size required")
        self.model = m = AsymmetricChireixOPA(combiner_mode, self.ref_dbm)
        self.chunk_size = chunk_size
        self.carrier = np.column_stack((np.cos(m.theta), -np.sin(m.theta)))
        self.curvatures = np.column_stack((self.carrier[:, 0] ** 2,
                                           self.carrier[:, 0] * self.carrier[:, 1],
                                           self.carrier[:, 1] ** 2))
        self.y_real = np.empty((4, 4))
        self.y_real[0::2, 0::2] = self.y_real[1::2, 1::2] = m.Yred.real
        self.y_real[0::2, 1::2] = -m.Yred.imag
        self.y_real[1::2, 0::2] = m.Yred.imag
        self.y_inv = np.linalg.inv(m.Yred)

    def reference(self, pin1_w, pin2_w, delta_deg):
        """Unmodified scalar opa() at zero common phase; returns its detailed tuple."""
        return opa(pin1_w, pin2_w, delta_deg, power_unit="W",
                   combiner_mode=self.mode, p_in_ref_dbm=self.ref_dbm,
                   h=self.h, return_details=True)

    def _current(self, x, id0):
        m = self.model
        # v(t) = VDD + Re(vb)*cos(theta) - Im(vb)*sin(theta).
        vds = m.VDD + x.reshape(-1, 2, 2) @ self.carrier.T
        knee = np.tanh(vds / m.Vknee[:, None])
        current = id0 * knee
        # Minus the injected complex current in interleaved real coordinates.
        minus_j = (2 / m.N_theta) * (current @ self.carrier)
        residual = x @ self.y_real.T + minus_j.reshape(-1, 4)
        return residual, knee, current, vds

    def _solve_chunk(self, p, delta):
        m = self.model
        phi = np.column_stack((delta / 2, -delta / 2))
        a = m.kappa_g * m.w_ref * np.sqrt(p / m.p_in_ref_w)
        g = m.gm / (1 + m.beta * self.h / m.Pref)
        gate = m.b[:, None] + a[:, :, None] * np.cos(m.theta + phi[:, :, None])
        id0 = g[:, None] * np.maximum(gate, 0)
        minus_j0 = (2 / m.N_theta) * (id0 @ self.carrier)
        vb = -(minus_j0[..., 0] + 1j * minus_j0[..., 1]) @ self.y_inv.T
        vb *= np.minimum(1., .92 * m.VDD / np.maximum(np.abs(vb), 1e-100))
        x = np.stack((vb.real, vb.imag), axis=-1).reshape(-1, 4)
        for _ in range(24):
            residual, knee, _, _ = self._current(x, id0)
            norms = np.linalg.norm(residual, axis=1)
            if np.all(norms < 2e-12):
                break
            slope = id0 * (1 - knee ** 2) / m.Vknee[:, None]
            local = (2 / m.N_theta) * (slope @ self.curvatures)
            jac = np.broadcast_to(self.y_real, (len(x), 4, 4)).copy()
            for i in (0, 1):
                k = 2 * i
                jac[:, k, k] += local[:, i, 0]
                jac[:, k, k + 1] += local[:, i, 1]
                jac[:, k + 1, k] += local[:, i, 1]
                jac[:, k + 1, k + 1] += local[:, i, 2]
            step = np.linalg.solve(jac, residual[..., None])[..., 0]
            trial = x - step
            for _ in range(10):
                next_norm = np.linalg.norm(self._current(trial, id0)[0], axis=1)
                worse = (next_norm > norms) & (next_norm > 2e-12)
                if not np.any(worse):
                    break
                step[worse] *= .5
                trial[worse] = x[worse] - step[worse]
            x = trial
        residual, _, current, vds = self._current(x, id0)
        for idx in np.flatnonzero(np.linalg.norm(residual, axis=1) > 1e-9):
            # Rare difficult points: fall back to the reference Powell/LM root.
            _, _, _, detail = self.reference(*p[idx], np.rad2deg(delta[idx]))
            x[idx] = np.column_stack((detail["vb"].real, detail["vb"].imag)).ravel()
        residual, _, current, vds = self._current(x, id0)
        residual_a = np.linalg.norm(residual, axis=1)
        if np.any(~np.isfinite(residual_a)) or np.any(residual_a > 1e-7):
            raise ArithmeticError("OPA current residual exceeds 1e-7 A")

        vb = x[:, ::2] + 1j * x[:, 1::2]
        vo = (vb @ m.H_vo.T)[:, 0]
        y = np.sqrt(m.YL / 2.) * vo
        pout = np.abs(y) ** 2
        idc = np.mean(current, axis=-1)
        pdc_branch = m.VDD * idc
        pdc = pdc_branch.sum(axis=-1)
        pin = p.sum(axis=-1)
        minus_j = (2 / m.N_theta) * (current @ self.carrier)
        j = -(minus_j[..., 0] + 1j * minus_j[..., 1])
        prf_branch = .5 * np.real(vb * np.conj(j))
        diss = pdc_branch - prf_branch
        vall = np.column_stack((vb, vo))
        ploss = .5 * np.sum((vall.conj() * (vall @ m.Y3x3.real.T)).real, axis=1)
        err = np.abs(prf_branch.sum(axis=1) - pout - ploss)
        # Exact minimum over a continuous RF period for the sinusoidal vds.
        vds_min = m.VDD - np.abs(vb).max(axis=1)
        safe = ((vds_min >= -1e-9) & (np.min(diss, axis=1) >= -1e-8)
                & (pdc >= 0) & (err <= 1e-7) & (residual_a <= 1e-7))
        return dict(y=y, p_out_w=pout, p_dc_w=pdc, p_in_w=pin,
                    pin1_w=p[:, 0], pin2_w=p[:, 1],
                    de_pct=np.divide(100*pout, pdc, out=np.zeros_like(pdc), where=pdc>1e-9),
                    pae_pct=np.divide(100*(pout-pin), pdc, out=np.zeros_like(pdc), where=pdc>1e-9),
                    vds_min_v=vds_min, vds_grid_min_v=vds.min(axis=(1, 2)),
                    safe=safe, residual_a=residual_a, net_error_w=err,
                    p_loss_w=ploss, p_diss1_w=diss[:, 0], p_diss2_w=diss[:, 1],
                    idc1_a=idc[:, 0], idc2_a=idc[:, 1])

    def evaluate(self, pin1_w, pin2_w, delta_deg):
        """Input branch powers [W] and signed phi1-phi2 [deg], zero common phase.

        Values broadcast; a safety flag accompanies every solved point. Drives
        above the nominal reference are returned so overdrive can be counted.
        """
        p1, p2, angle = np.broadcast_arrays(np.asarray(pin1_w, dtype=float),
                                            np.asarray(pin2_w, dtype=float),
                                            np.asarray(delta_deg, dtype=float))
        if (not np.all(np.isfinite(p1) & np.isfinite(p2) & np.isfinite(angle))
                or np.any(p1 < 0) or np.any(p2 < 0)):
            raise ValueError("finite angles and finite nonnegative RF powers in watts required")
        if not p1.size:
            raise ValueError("OPA needs at least one operating point")
        p = np.column_stack((p1.ravel(), p2.ravel()))
        rad = np.deg2rad(angle.ravel())
        parts = [self._solve_chunk(p[i:i+self.chunk_size], rad[i:i+self.chunk_size])
                 for i in range(0, len(rad), self.chunk_size)]
        return {k: np.concatenate([part[k] for part in parts]).reshape(p1.shape)
                for k in parts[0]}

    def forward(self, w1, w2):
        """Apply the scalar interface's signed-angle convention to complex drives.

        Restore the common phase with an anchored unit phasor. Averaging
        wrapped angles would introduce a 180-degree discontinuity at +/-pi.
        """
        w1, w2 = np.broadcast_arrays(np.asarray(w1, dtype=complex),
                                     np.asarray(w2, dtype=complex))
        if not np.all(np.isfinite(w1) & np.isfinite(w2)):
            raise ValueError("both branch drives must be finite")
        p1 = self.model.p_in_ref_w[0] * (np.abs(w1) / self.model.w_ref) ** 2
        p2 = self.model.p_in_ref_w[1] * (np.abs(w2) / self.model.w_ref) ** 2
        delta = np.angle(w1 * np.conj(w2))
        delta = np.where((p1 == 0) | (p2 == 0), 0., delta)
        psi = np.where(p1 > 0, np.angle(w1) - delta / 2, np.angle(w2) + delta / 2)
        result = self.evaluate(p1, p2, np.rad2deg(delta))
        result["y"] = result["y"] * np.exp(1j * psi)
        return result
