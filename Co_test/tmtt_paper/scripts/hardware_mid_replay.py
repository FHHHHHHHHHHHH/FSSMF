"""Replay the frozen R4 stimulus at 368.64 MS/s on the routed B/C kernels."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
from pathlib import Path
import re
import shutil
import sys
from tempfile import TemporaryDirectory

PAPER = Path(__file__).resolve().parents[1]
CO_TEST = PAPER.parent
sys.path.insert(0, str(CO_TEST))

from hardware_evidence import power_fields, usage
from run_rtl import DCP_HASHES, POWER_LOCK, RTL, RTL_NAMES, R4_HASHES, check, sha, tool


def replay(architecture, bin_dir, inputs, destination, same_clock=False):
    folded = int(architecture == "C")
    doubled_clock = folded and not same_clock
    half_period = 1.356337 if doubled_clock else 2.712674
    gap = 4 if doubled_clock else 2
    n_capture = 512
    period = 2 * half_period
    duration_ns = n_capture * gap * period
    output = destination / architecture
    output.mkdir(exist_ok=True, parents=True)
    dcp = CO_TEST / "data" / "hardware_dcp" / architecture / "routed.dcp"
    check(sha(dcp) == DCP_HASHES[architecture], f"{architecture} checkpoint hash")
    print(f"Starting XSim for {architecture} at {500/half_period:.2f} MHz, one beat every {gap} clocks", flush=True)
    with TemporaryDirectory(dir=output, prefix="replay_") as tmp:
        work = Path(tmp)
        for name in ("input.hex", "expected.hex", "config.hex", "replay_meta.txt"):
            shutil.copyfile(inputs / name, work / name)
        beats, config_words = map(int, (work/"replay_meta.txt").read_text().split())
        check(beats == 544, f"Unexpected replay size of {beats}")
        tb = (RTL/"tb_r4.sv").read_text()
        tb = tb.replace("@FOLDED@", str(folded)).replace("@GAP@", str(gap)).replace("@HALF_PERIOD@", str(half_period))
        (work/"tb.sv").write_text(tb, encoding="ascii")
        start_ns = (9 + 2*config_words + 32*gap) * period + .001
        (work/"activity.tcl").write_text(
            f"run {start_ns:.9f} ns\n"
            'if {[get_value /tb_tradeoff/power_window] != 1} {error {SAIF outside data window}}\n'
            "open_saif activity.saif\nlog_saif [get_objects -r /tb_tradeoff/dut/*]\n"
            f"run {duration_ns:.9f} ns\nclose_saif\nrun all\nquit\n", encoding="ascii")
        tool([bin_dir/"xvlog.bat", "-sv", *[RTL/name for name in RTL_NAMES], "tb.sv"], work, "compile")
        tool([bin_dir/"xelab.bat", "tb_tradeoff", "-s", "replay", "-mt", "2", "-debug", "typical"], work, "elaboration")
        tool([bin_dir/"xsim.bat", "replay", "-tclbatch", "activity.tcl", "-log", "simulate.log"],
             work, "sim_launcher", True)
        log = (work/"simulate.log").read_text(errors="replace")
        check("TRADEOFF RTL PASS" in log and "$finish called" in log and "Fatal:" not in log, log[-2200:])
        observed = (work/"rtl_output.hex").read_text().lower().splitlines()
        expected = (work/"expected.hex").read_text().splitlines()
        check(len(observed) == beats and observed == expected, f"{architecture}: word mismatch")
        saif = work/"activity.saif"
        with saif.open() as stream:
            header = stream.read(200000)
        elapsed = int(re.search(r"\(DURATION\s+(\d+)\)", header).group(1))
        tc = int(re.search(r"\(clk [^\n]+\(TC (\d+)\)", header).group(1))
        check(re.search(r"\(TIMESCALE\s+1 fs\)", header) and abs(elapsed/1e6-duration_ns) <= 2e-6,
              f"{architecture}: SAIF duration mismatch")
        check(tc == 2*n_capture*gap, f"{architecture}: SAIF clock transition mismatch")
        for net, val in (("resetn", 1), ("cfg_valid", 0), ("m_ready", 1)):
            prefix = f"({net} (T0 {(1-val)*elapsed}) (T1 {val*elapsed})"
            check(prefix + " (TX 0) (TZ 0) (TB 0) (TC 0))" in header, f"{architecture}: {net} changed")
        print(f"{architecture} verified {beats*4} dual-branch samples. Estimating routed power.", flush=True)
        with POWER_LOCK:
            tool([bin_dir/"vivado.bat", "-mode", "batch", "-notrace", "-source", RTL/"power_r4.tcl",
                  "-tclargs", dcp, str(period)], work, "power")
        check("CURRENT_R4_POWER_COMPLETE" in (work/"power.log").read_text(errors="replace"), "Incomplete analysis")
        power = power_fields((work/"power_saif.rpt").read_text())
        resources = usage((work/"resources.rpt").read_text())
        timing = (work/"timing.rpt").read_text()
        match = re.search(r"WNS\(ns\).+?\n[^\n]+\n([^\n]+)", timing)
        wns = float(match.group(1).split()[0])
        check(wns >= 0 and "All user specified timing constraints are met" in timing, "Internal timing failure")
        check(power["matched_nets"] > 0 and resources["dsp"] == (228 if folded else 436), "Wrong DCP or SAIF")
        for name in ("tb.sv", "activity.tcl", "rtl_output.hex", "simulate.log", "power.log", "power_saif.rpt",
                     "resources.rpt", "timing.rpt"):
            shutil.copyfile(work/name, output/name)
        with saif.open("rb") as stream, gzip.open(output/"activity.saif.gz", "wb", compresslevel=5) as archive:
            shutil.copyfileobj(stream, archive)
        rate = 4e9 / (gap * period)
        record = dict(
            architecture=architecture, profile="mid_same_clock" if same_clock else "mid", **power, **resources, wns_ns=wns,
            clock_mhz=500/half_period, sample_rate_hz=rate, accepted_beat_every_cycles=gap,
            dynamic_nj_per_pair=1e9*power["dynamic_w"]/rate,
            samples=beats*4, warmup_samples=128, captured_samples=n_capture*4, capture_ns=duration_ns,
            input_window_start=128, input_window_end_exclusive=2176, integer_word_mismatches=0,
            saif_sha256=sha(saif), dcp_sha256=DCP_HASHES[architecture],
            reports=output.relative_to(destination.parent).as_posix(),
        )
    print(f"{architecture} at {rate/1e6:.2f} MS/s: {power['dynamic_w']:.3f} W dynamic", flush=True)
    return record


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--vivado", type=Path, default=Path("E:/Xilinx/Vivado/2020.2"))
    ap.add_argument("--out", type=Path)
    ap.add_argument("--same-clock", action="store_true",
                    help="Folded C at 184.32 MHz for comparison with the existing midpoint B record")
    args = ap.parse_args()
    out_dir = args.out or PAPER/"data"/("hardware_mid_equal_clock" if args.same_clock else "hardware_mid")
    inputs = CO_TEST/"results"/"hardware_current"/"inputs"
    endpoint = json.loads((CO_TEST/"results"/"hardware_current.json").read_text(encoding="utf-8"))
    input_sha = {p.name: sha(p) for p in inputs.iterdir() if p.is_file()}
    fingerprint = json.loads((inputs.parent/"B_high"/"activity_input_sha256.json").read_text(encoding="utf-8"))
    check(all(input_sha.get(k) == fingerprint[k] for k in ("input.hex", "expected.hex", "config.hex", "replay_meta.txt")),
          "Stimulus is no longer identical to the endpoint experiment")
    check(endpoint["config_sha256"] == input_sha["config.hex"], "Configuration provenance mismatch")
    for name, digest in zip(RTL_NAMES, R4_HASHES):
        check(sha(RTL/name) == digest, f"Changed routed RTL: {name}")
    out_dir.mkdir(exist_ok=True, parents=True)
    if args.same_clock:
        rows = [replay("C", args.vivado/"bin", inputs, out_dir, same_clock=True)]
    else:
        with ThreadPoolExecutor(max_workers=2) as pool:
            jobs = [pool.submit(replay, a, args.vivado/"bin", inputs, out_dir) for a in ("B", "C")]
            rows = [j.result() for j in jobs]
    summary = dict(tool="Vivado 2020.2 / XSim", origin="Frozen holdout and R4 18/14 endpoint inputs",
                   model_sha256=endpoint["model_sha256"], input_sha256=endpoint["input_sha256"],
                   packed_input_sha256=input_sha, records=rows)
    (out_dir/"summary.json").write_text(json.dumps(summary, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
