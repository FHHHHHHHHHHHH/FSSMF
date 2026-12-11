"""Replay held-out R4 Q4.14 words in XSim and estimate routed B/C power with that SAIF."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from functools import partial
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory
from threading import Lock
import time

import numpy as np

from hardware_evidence import check, power_fields, usage
from ssmf_operator import SSMFModel, commands


HERE = Path(__file__).resolve().parent
RTL = HERE / "sources/hardware"
RTL_NAMES = ("cm_dm_state_4lane.sv", "cm_dm_mode_engine.sv", "cm_dm_dpd_shared_core.sv")
R4_HASHES = ("de764a6aa6314b07be07371672511380eab8842a44b70edab1507c1af97e8c0e",
             "cac6f5358214e7e82ffd99ddd3a5b9b1c0da051ca33b6cf097f1b258d95b61b6",
             "a3b8936b45f704690b60916c1b00a6b441649f631d2b7dbbe8a72e4bbb518940")
DCP_HASHES = {"B": "1ca832be24cd2c1a243bab01f56990e59f38f045a5e8e71fba10978454e6b5ff",
              "C": "1983edb1e0c4a1325ce3124a0813abffe35568cae20023d96b2480f3e023f13a"}
POWER_LOCK = Lock()  # One routed checkpoint in memory at a time.
HIDDEN = getattr(subprocess, "CREATE_NO_WINDOW", 0)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_config(model, target):
    q = model.rtl_coefficients()
    def pair(z):
        return (int(z[0]) & 0x3ffff) | ((int(z[1]) & 0x3ffff) << 18)
    words = []
    for t in (0, 1):
        for m, coeffs in enumerate(q["main"][t]):
            for k, z in enumerate(coeffs):
                words.append((1 << 61) | ((16*t + 4*m + k) << 53) | pair(z))
        for j, entry in enumerate(q["slots"][t]):
            payload = ((int(entry["enable"]) << 40) | (entry["delay"] << 38) |
                       (entry["power"] << 36) | pair(entry["coefficient"]))
            words.append((1 << 62) | (1 << 61) | ((4*t+j) << 53) | payload)
    words.append(0xa000000000000000)  # Commit bank 1
    target.write_text("".join(f"{word:016x}\n" for word in words), encoding="ascii")
    return len(words)


def save_words(z1, z2, file):
    packed = []
    for z in (z1, z2):
        iq = np.rint(np.column_stack((z.real, z.imag)) * 32768)
        check(np.all((iq >= -32768) & (iq <= 32767)), "Input or output cannot be packed as Q1.15")
        packed.append(iq.astype("<i2").reshape(-1, 4, 2))
    with file.open("w", encoding="ascii") as stream:
        for a, b in zip(*packed):
            stream.write((a.tobytes()+b.tobytes())[::-1].hex() + "\n")


def prepare(root):
    with np.load(root / "rtl_input.npz", allow_pickle=False) as source:
        x, w1, w2 = (source[k][:2176] for k in ("x", "w1", "w2"))
    check(len(x) == len(w1) == len(w2) == 2176, "Need at least 2176 contiguous held-out samples")
    model = SSMFModel.load(root / "R4.npz")
    y1, y2, stats = model.predict_fixed(x, bits=18, frac=14)
    check(np.array_equal(y1, w1) and np.array_equal(y2, w2), "Saved model and held-out output disagree")
    check(stats["coefficient_clipped_components"] == 0, "Q4.14 cannot encode the selected R4")
    shared = root / "hardware_current/inputs"
    shared.mkdir(exist_ok=True, parents=True)
    save_words(*commands(x), shared/"input.hex")
    save_words(w1, w2, shared/"expected.hex")
    count = write_config(model, shared/"config.hex")
    (shared/"replay_meta.txt").write_text(f"544 {count}\n", encoding="ascii")
    return shared, count


def tool(command, folder, label, check_sim=False):
    log = folder / (label + ".log")
    env = dict(os.environ, TEMP=str(folder), TMP=str(folder))
    with log.open("w", encoding="utf-8") as output:
        process = subprocess.Popen(list(map(str, command)), cwd=folder, env=env,
                                   stdout=output, stderr=subprocess.STDOUT, creationflags=HIDDEN)
        start, terminated, closed = time.monotonic(), None, False
        while process.poll() is None:
            if check_sim:
                sim_log = folder / "simulate.log"
                s = sim_log.read_text(errors="replace") if sim_log.exists() else ""
                if terminated is None and ("$finish called" in s or "Fatal:" in s):
                    terminated = time.monotonic()
            if terminated is not None and time.monotonic() - terminated > 4:
                subprocess.run(["taskkill", "/PID", str(process.pid), "/T", "/F"],
                               capture_output=True, creationflags=HIDDEN)
                closed = True
                break
            if time.monotonic() - start > 900:
                subprocess.run(["taskkill", "/PID", str(process.pid), "/T", "/F"],
                               capture_output=True, creationflags=HIDDEN)
                raise TimeoutError(f"{label} exceeded 900s")
            time.sleep(.25)
        code = process.wait(timeout=30)
    log_text = log.read_text(errors="replace")
    if (code and not closed) or re.search(r"^(ERROR:|Fatal:)", log_text, re.M):
        raise RuntimeError(f"{label} failed\n{log_text[-2700:]}")


def run_case(task, *, bin_dir, dcp_dir, results, shared, count, reuse_activity):
    arch, mode = task
    folded = int(arch == "C")
    half = 5. if mode == "low" else (1.356337 if folded else 2.712674)
    gap = 400 if mode == "low" else (2 if folded else 1)
    capture = 512 * gap * 2 * half
    dcp = dcp_dir / arch / "routed.dcp"
    output = results / "hardware_current" / f"{arch}_{mode}"
    output.mkdir(parents=True, exist_ok=True)
    print(f"{arch}_{mode} preparing RTL activity", flush=True)
    with TemporaryDirectory(dir=output, prefix="work_") as tmp:
        cwd = Path(tmp)
        for path in shared.iterdir():
            shutil.copyfile(path, cwd/path.name)
        tb = (RTL/"tb_r4.sv").read_text().replace("@FOLDED@",str(folded)).replace("@GAP@",str(gap)).replace("@HALF_PERIOD@",str(half))
        (cwd/"tb.sv").write_text(tb, encoding="ascii")
        start = (9 + 2*count + 32*gap)*2*half + .001
        (cwd/"activity.tcl").write_text(
            f"run {start:.9f} ns\nif {{[get_value /tb_tradeoff/power_window] != 1}} {{error {{SAIF outside data window}}}}\n"
            f"open_saif activity.saif\nlog_saif [get_objects -r /tb_tradeoff/dut/*]\nrun {capture:.9f} ns\n"
            "close_saif\nrun all\nquit\n", encoding="ascii")
        fingerprint = {n: sha(cwd/n) for n in ("tb.sv", "input.hex", "expected.hex", "config.hex", "replay_meta.txt", "activity.tcl")}
        activity_record = output/"activity_input_sha256.json"
        reused = (reuse_activity and activity_record.exists()
                  and json.loads(activity_record.read_text()) == fingerprint)
        if reused:
            for n in ("simulate.log", "rtl_output.hex"):
                shutil.copyfile(output/n, cwd/n)
            with gzip.open(output/"activity.saif.gz","rb") as src, (cwd/"activity.saif").open("wb") as dest:
                shutil.copyfileobj(src, dest)
        else:
            tool([bin_dir/"xvlog.bat", "-sv", *[RTL/n for n in RTL_NAMES], "tb.sv"], cwd, "compile")
            tool([bin_dir/"xelab.bat", "tb_tradeoff","-s","replay","-mt","2","-debug","typical"], cwd, "elaboration")
            tool([bin_dir/"xsim.bat", "replay","-tclbatch","activity.tcl","-log","simulate.log"], cwd, "sim_launcher", True)
        log = (cwd/"simulate.log").read_text(errors="replace")
        check("TRADEOFF RTL PASS" in log and "$finish called" in log and "Fatal:" not in log, log[-2200:])
        expected = (shared/"expected.hex").read_text().splitlines()
        actual = (cwd/"rtl_output.hex").read_text().lower().splitlines()
        check(actual == expected and len(actual) == 544, f"RTL replay failed {task}")
        saif = cwd/"activity.saif"
        with saif.open() as stream:
            header = stream.read(200000)
        duration = int(re.search(r"\(DURATION\s+(\d+)\)", header).group(1))
        check(re.search(r"\(TIMESCALE\s+1 fs\)", header) and abs(duration/1e6 - capture) <= 2e-6, "Unexpected SAIF length")
        clock_transitions = re.search(r"\(clk [^\n]+\(TC (\d+)\)", header)
        check(clock_transitions and int(clock_transitions.group(1)) == 2*512*gap,
              "SAIF clock transitions do not match scheduled beat rate")
        for net, val in (("resetn", 1), ("cfg_valid", 0), ("m_ready", 1)):
            check(f"({net} (T0 {(1-val)*duration}) (T1 {val*duration}) (TX 0) (TZ 0) (TB 0) (TC 0))" in header,
                  f"SAIF capture window: {net}")
        if not reused:
            for n in ("simulate.log", "rtl_output.hex"):
                shutil.copyfile(cwd/n, output/n)
            with saif.open("rb") as src, gzip.open(output/"activity.saif.gz", "wb", compresslevel=5) as dest:
                shutil.copyfileobj(src, dest)
            activity_record.write_text(json.dumps(fingerprint,indent=2)+"\n", encoding="utf-8")
        print(f"{arch}_{mode} RTL verified 2176 samples. Estimating routed power.", flush=True)
        with POWER_LOCK:
            tool([bin_dir/"vivado.bat","-mode","batch","-notrace","-source",RTL/"power_r4.tcl",
                  "-tclargs",dcp, str(2*half)], cwd, "power")
        check("CURRENT_R4_POWER_COMPLETE" in (cwd/"power.log").read_text(errors="replace"), "Missing power completion")
        for n in ("power_saif.rpt","timing.rpt","resources.rpt"):
            shutil.copyfile(cwd/n, output/n)
        power = power_fields((output/"power_saif.rpt").read_text())
        resources = usage((output/"resources.rpt").read_text())
        timing = (output/"timing.rpt").read_text()
        match = re.search(r"WNS\(ns\).+?\n[^\n]+\n([^\n]+)", timing)
        wns = float(match.group(1).split()[0])
        check(wns >= 0 and "All user specified timing constraints are met" in timing, "Internal timing failure")
        check(power["matched_nets"] > 0 and resources["dsp"] == (228 if folded else 436), "Wrong routed design or SAIF")
        rate = 4e9 / (gap * 2 * half)
        row = dict(base="M4K3S2_q18", architecture=arch, profile=mode, **power, **resources, wns_ns=wns,
                   clock_mhz=500/half,sample_rate_hz=rate,accepted_beat_every_cycles=gap,
                   dynamic_nj_per_pair=power["dynamic_w"]*1e9/rate,mode_engines=4 if folded else 8,
                   samples=2176,warmup_samples=128,captured_samples=2048,capture_ns=capture,
                   input_window_start=128,input_window_end_exclusive=2176,
                   integer_word_mismatches=0, saif_sha256=sha(saif), dcp_sha256=sha(dcp),
                   reports=str(output.relative_to(results)).replace("\\","/"))
    print(f"{arch}_{mode} {power['dynamic_w']:.3f} W dynamic", flush=True)
    return row


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results",type=Path,default=HERE/"results")
    parser.add_argument("--vivado",type=Path,default=Path("E:/Xilinx/Vivado/2020.2"))
    parser.add_argument("--dcp-dir",type=Path,default=HERE/"data/hardware_dcp")
    parser.add_argument("--reuse-activity",action="store_true",help="Reuse stored XSim captures after verifying DUT source and input fingerprints")
    args=parser.parse_args()
    results=args.results.resolve()
    for n, expected in zip(RTL_NAMES, R4_HASHES):
        check(sha(RTL/n)==expected, f"RTL differs from historical routed build: {n}")
    for arch, digest in DCP_HASHES.items():
        check(sha(args.dcp_dir/arch/"routed.dcp") == digest, f"Wrong R4 checkpoint for {arch}")
    model_hash = sha(results/"R4.npz")
    input_hash = sha(results/"rtl_input.npz")
    shared,count=prepare(results)
    run=partial(run_case,bin_dir=args.vivado.resolve()/"bin",dcp_dir=args.dcp_dir.resolve(),results=results,
                shared=shared,count=count,reuse_activity=args.reuse_activity)
    # XSim jobs can overlap. Vivado processes share one memory slot on a desktop.
    with ThreadPoolExecutor(max_workers=2) as pool:
        rows=list(pool.map(run,[("C","low"),("B","high"),("B","low"),("C","high")]))
    check(model_hash == sha(results/"R4.npz") and input_hash == sha(results/"rtl_input.npz"), "Inputs changed during RTL replay")
    out=dict(complete=True, model_sha256=model_hash,input_sha256=input_hash,
             config_sha256=sha(shared/"config.hex"),tool="Vivado 2020.2 / XSim",source="current_R4_SAIF",
             rtl_sha256=dict(zip(RTL_NAMES,R4_HASHES)),records=rows)
    (results/"hardware_current.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
