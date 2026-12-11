"""Verify that the shared scalar OPA API returns the same result in dBm and W."""

from math import isclose
from pathlib import Path
import sys

REPOSITORY = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPOSITORY))
from Co_test.sources.opa_model import opa


def main():
    out_dbm, de_dbm, pae_dbm = opa(30.0, 30.0, 100.0)
    out_w, de, pae, details = opa(1.0, 1.0, 100.0, power_unit="W", return_details=True)
    assert isclose(out_w, 10.0 ** ((out_dbm - 30.0) / 10.0), rel_tol=1e-12)
    assert isclose(de, de_dbm, rel_tol=1e-12)
    assert isclose(pae, pae_dbm, rel_tol=1e-12)
    assert isclose(de, 100.0 * out_w / details["P_DC_W"], rel_tol=1e-12)
    assert isclose(pae, 100.0 * (out_w - 2.0) / details["P_DC_W"], rel_tol=1e-12)
    print(f"OPA scalar check passed: {out_w:.6f} W, DE {de:.4f}%, PAE {pae:.4f}%")


if __name__ == "__main__":
    main()
