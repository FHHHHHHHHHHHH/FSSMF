"""Read the EEsof v4 dataset layout used by the supplied OPA sweep.

This is a restricted, read-only reader, not a general ADS replacement. It reads
the file's directory, named streams, string table and variable descriptors;
no numerical arrays are found by searching for expected floating point values.
Unsupported storage/layouts fail explicitly. No ADS executable is required.
"""
from __future__ import annotations

from pathlib import Path
import hashlib
import math
import struct

import numpy as np


class ADSDatasetV4:
    def __init__(self, path):
        self.path = Path(path).resolve()
        self.data = self.path.read_bytes()
        if not self.data.startswith(b"EEsof dataset\r\n\x1a"):
            raise ValueError("Not an EEsof dataset")
        if self.data[32:36] != b"DCBA" or self._u32(self.data, 36) != 4:
            raise ValueError("Only little-endian EEsof dataset version 4 is supported")
        self.block_size = self._u32(self.data, 48)
        if self.block_size != 1024:
            raise ValueError("Unsupported ADS block size")
        count = self._u64(self.data, 72)
        root = self._block(0)
        if root[:4] != b"LINK":
            raise ValueError("Missing root link")
        capacity = (self.block_size - 20) // 24
        self.entries = []
        for i in range(math.ceil(count / capacity)):
            directory = self._block(self._u64(root, 44 + 8 * i))
            if directory[:4] != b"DIR*":
                raise ValueError("Invalid directory block")
            self.entries.extend(
                struct.unpack_from("<3Q", directory, 20 + 24 * j)
                for j in range(capacity)
            )
        self.entries = self.entries[:count]
        index, names = self.stream(0), self.stream(1)
        if self._u32(index, 0) != 2:
            raise ValueError("Unsupported named-stream index")
        self.named = {}
        for i in range(self._u64(index, 20)):
            offset, length, stream_id = struct.unpack_from("<3Q", index, 64 + 24 * i)
            name = self._cstring(names, offset, length)
            if name in self.named or stream_id >= count:
                raise ValueError("Invalid named-stream index entry")
            self.named[name] = stream_id
        table = self.named_stream("STRINGDATA")
        table_start = self._u64(table, 4)
        nstrings = self._u64(table, 20)
        capacity = self._u64(table, table_start)
        if nstrings > capacity:
            raise ValueError("Invalid string-table capacity")
        self.strings = []
        for i in range(nstrings):
            entry = table_start + 8 + 25 * i
            used = table[entry]
            offset, length, allocated = struct.unpack_from("<3Q", table, entry + 1)
            self.strings.append(self._cstring(table, offset, length) if used else None)

    @staticmethod
    def _u32(data, offset):
        return struct.unpack_from("<I", data, offset)[0]

    @staticmethod
    def _u64(data, offset):
        return struct.unpack_from("<Q", data, offset)[0]

    @staticmethod
    def _cstring(data, offset, length):
        if offset == 0 and length == 0:
            return ""  # The string pool may contain an empty sentinel.
        if length < 1 or offset + length > len(data):
            raise ValueError("String outside its stream")
        value = data[offset:offset + length]
        if not value.endswith(b"\0"):
            raise ValueError("Unterminated ADS string")
        return value[:-1].decode("utf-8")

    def _block(self, number, extent=1):
        start = 512 + self.block_size * number
        end = start + self.block_size * extent
        if start < 512 or end > len(self.data):
            raise ValueError("ADS block extent outside file")
        return self.data[start:end]

    def stream(self, stream_id):
        link_id, length, extent = self.entries[stream_id]
        if extent not in (1, 8):
            raise ValueError("Unsupported ADS extent size")
        link = self._block(link_id)
        if link[:4] != b"LINK" or self._u64(link, 4) != stream_id:
            raise ValueError("Invalid ADS stream link")
        n = math.ceil(length / (self.block_size * extent))
        if n > (self.block_size - 44) // 8:
            raise ValueError("Chained ADS links are not supported by this reader")
        result = b"".join(self._block(self._u64(link, 44 + 8 * i), extent) for i in range(n))
        return result[:length]

    def named_stream(self, name):
        return self.stream(self.named[name])

    def _variable_group(self, data, offset, length):
        start = offset
        if self._u32(data, offset) != 3:
            raise ValueError("Unsupported variable descriptor group")
        count = self._u64(data, offset + 4)
        offset += 12
        names = []
        for _ in range(count):
            dtype, string_id, _, item_size, _, _, attribute_bytes = struct.unpack_from(
                "<IQQQIQQ", data, offset
            )
            if dtype not in (300, 400, 500) or item_size != 24:
                raise ValueError("Unsupported numeric variable encoding")
            if not 1 <= string_id <= len(self.strings):
                raise ValueError("Invalid variable name reference")
            names.append(self.strings[string_id - 1])
            offset += 48 + attribute_bytes
        if offset != start + length or not all(names) or len(set(names)) != len(names):
            raise ValueError("Variable descriptor length/name mismatch")
        return names

    def variable_names(self, top_index):
        data = self.named_stream(f"HPvar_top_{top_index}")
        if self._u32(data, 0) != 5:
            raise ValueError("Unsupported top-level metadata")
        independent_bytes = self._u64(data, 16)
        dependent_bytes = self._u64(data, 24)
        independent = self._variable_group(data, 56, independent_bytes)
        dependent = self._variable_group(data, 56 + independent_bytes, dependent_bytes)
        return independent, dependent

    def values(self, name):
        data = self.named_stream(name)
        if len(data) % 24:
            raise ValueError("Invalid numeric record length")
        dtype = np.dtype([("real", "<f8"), ("imag", "<f8"), ("flags", "<u8")])
        records = np.frombuffer(data, dtype=dtype)
        if np.any(records["flags"] != 1 << 32):
            raise ValueError("Missing or unsupported ADS numeric samples")
        result = records["real"] + 1j * records["imag"]
        if not np.all(np.isfinite(result)):
            raise ValueError("Nonfinite ADS samples")
        return result


def load_opa_sweep(path):
    """Extract and independently cross-check RF and supply power at every angle."""
    ds = ADSDatasetV4(path)
    theta = ds.values("DNS_I=2=0").real
    indep, dep = ds.variable_names(0)
    if indep != ["theta", "freq"]:
        raise ValueError(f"Unexpected HB axes: {indep}")
    frequencies = ds.values("DNS_I=2=0,0").real.reshape(len(theta), -1)
    if not np.all(frequencies == frequencies[0]):
        raise ValueError("HB frequency grid varies with angle")
    freq = frequencies[0]
    positive = np.flatnonzero(freq > 0)
    fundamental = positive[np.argmin(freq[positive])]
    dc = int(np.flatnonzero(freq == 0)[0])
    hb = ds.values("DNS_D=2=0,0").reshape(len(theta), len(freq), len(dep))
    variables = {name: hb[:, :, i] for i, name in enumerate(dep)}
    requested = {"Pdel_W", "Pdel_dBm", "Pdc", "DE", "P_In_Watts"}
    curves = {}
    for key in ds.named:
        if not key.startswith("HPvar_top_"):
            continue
        top = int(key.rsplit("_", 1)[1])
        independent, dependent = ds.variable_names(top)
        if independent == ["theta"] and len(dependent) == 1 and dependent[0] in requested:
            axis = ds.values(f"DNS_I=1={top}").real
            np.testing.assert_array_equal(axis, theta)
            curves[dependent[0]] = ds.values(f"DNS_D=1={top}").real
    if set(curves) != requested or np.any(np.diff(theta) <= 0):
        raise ValueError("Required sweep curves missing or angle grid is not increasing")
    vload = variables["Vload"][:, fundamental]
    iload = variables["Iload.i"][:, fundamental]
    p_voltage = abs(vload) ** 2 / 100.0
    p_vi = .5 * np.real(vload * iload.conj())
    pdc_vi = sum(np.real(variables[v][:, dc] * variables[i][:, dc]) for v, i in (
        ("Vs_high", "Is_high.i"), ("Vs_low", "Is_low.i"),
        ("Vs_high1", "Is_high1.i"), ("Vs_low1", "Is_low1.i")))
    pin_vi = sum(.5 * np.real(variables[v][:, fundamental] * variables[i][:, fundamental].conj())
                 for v, i in (("Vinput", "I_input.i"), ("Vinput1", "I_input1.i")))
    for actual, expected in ((p_voltage, curves["Pdel_W"]), (p_vi, curves["Pdel_W"]),
                             (pdc_vi, curves["Pdc"]), (pin_vi, curves["P_In_Watts"]),
                             (10 * np.log10(curves["Pdel_W"]) + 30, curves["Pdel_dBm"]),
                             (100 * curves["Pdel_W"] / curves["Pdc"], curves["DE"])):
        np.testing.assert_allclose(actual, expected, rtol=1e-8, atol=1e-9)
    if np.any(curves["Pdc"] <= 0) or np.any(curves["Pdel_W"] > curves["Pdc"]):
        raise ValueError("Unexpected OPA power range")
    audit = {
        "source": str(ds.path), "sha256": hashlib.sha256(ds.data).hexdigest(),
        "reader": "restricted EEsof v4 native reader", "points": len(theta),
        "carrier_hz": float(freq[fundamental]), "load_ohm": 50.,
        "pout_from_voltage_max_error_w": float(np.max(abs(p_voltage-curves["Pdel_W"]))),
        "pout_from_vi_max_error_w": float(np.max(abs(p_vi-curves["Pdel_W"]))),
        "pdc_from_supplies_max_error_w": float(np.max(abs(pdc_vi-curves["Pdc"]))),
        "pin_from_vi_max_error_w": float(np.max(abs(pin_vi-curves["P_In_Watts"]))),
    }
    return {"theta_deg": theta, "vload_v": vload, **curves}, audit
