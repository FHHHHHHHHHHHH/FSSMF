"""Read and audit the historical routed FPGA and RTL activity records (stdlib only)."""
import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
from zipfile import ZipFile, ZIP_DEFLATED

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
ARCHIVE = DATA / "hardware_reports.zip"
INDEX = DATA / "hardware_profiles.json"
R4 = "M4K3S2_q18"
GROUPS = "Work3_DPD/1015/hardware"
STUDY = "Work5_SSMF/tradeoff_study_1022"


def read_text(archive, path):
    return archive.read(path).decode("utf-8-sig")


def check(condition, description):
    if not condition:
        raise ValueError(description)


def model_folders(record):
    base, arch, case, mode = (record[key] for key in ("base", "architecture", "id", "profile"))
    impl = (f"Work3_DPD/1013/priority_experiments/reports/experiment3/{arch}" if base == R4 else
            f"{STUDY}/hardware/reports_structural/{case}")
    activity = "activity" if base == R4 else "activity_structural"
    return impl, f"{STUDY}/hardware/{activity}/{case}/{mode}", f"{STUDY}/hardware/power_structural/{case}/{mode}"


def import_archive(work3, work5):
    """Freeze key original reports and checked RTL words without duplicating DCPs or SAIFs."""
    roots = {"Work3_DPD": work3, "Work5_SSMF": work5}
    def original(name):
        head, tail = name.split("/", 1)
        return roots[head] / tail

    summary = f"{STUDY}/results/hardware_results.json"
    names = {summary, f"{GROUPS}/four_group_results.json"}
    for arch in "ABCD":
        folder = f"{GROUPS}/reports/experiment3/{arch}"
        names.update(f"{folder}/{name}" for name in
                     ("utilization_routed.rpt", "utilization_hier_routed.rpt", "power_estimate.rpt"))
    for record in json.loads(original(summary).read_text(encoding="utf-8"))["records"]:
        impl, replay, power = model_folders(record)
        names.add(f"{impl}/utilization_routed.rpt")
        names.update(f"{replay}/{name}" for name in ("replay.json", "rtl_output.hex", "expected.hex"))
        names.update(f"{power}/{name}" for name in ("power_saif.rpt", "timing.rpt"))
        raw_saif = original(f"{replay}/activity.saif")
        check(hashlib.sha256(raw_saif.read_bytes()).hexdigest() == record["replay"]["saif_sha256"],
              f"SAIF checksum mismatch: {raw_saif}")
    DATA.mkdir(exist_ok=True)
    with ZipFile(ARCHIVE, "w", compression=ZIP_DEFLATED, compresslevel=6) as archive:
        for name in sorted(names):
            archive.write(original(name), name)


def cell(report, name):
    match = re.search(r"^\|\s*" + re.escape(name) + r"\*?\s*\|\s*([^|]+)", report, re.M)
    if not match:
        raise ValueError(f"Missing Vivado report field {name}")
    return match.group(1).strip()


def usage(report):
    return {name: int(cell(report, label)) for name, label in
            (("dsp", "DSPs"), ("lut", "CLB LUTs"), ("ff", "CLB Registers"))}


def power_fields(report):
    match = re.search(r"\((\d+)/(\d+)\)", cell(report, "Design Nets Matched"))
    matched, nets = map(int, match.groups())
    return {"dynamic_w": float(cell(report, "Dynamic (W)")), "static_w": float(cell(report, "Device Static (W)")),
            "total_on_chip_w": float(cell(report, "Total On-Chip Power (W)")), "confidence": cell(report, "Confidence Level"),
            "matched_nets": matched, "total_nets": nets, "matched_pct": 100 * matched / nets}


def audit(archive_path=ARCHIVE):
    profiles, groups = [], []
    with ZipFile(archive_path) as archive:
        abcd = json.loads(read_text(archive, f"{GROUPS}/four_group_results.json"))
        for arch, record in abcd["architectures"].items():
            folder = f"{GROUPS}/reports/experiment3/{arch}"
            utilization = f"{folder}/utilization_routed.rpt"
            raw_power = f"{folder}/power_estimate.rpt"
            util = usage(read_text(archive, utilization))
            check(all(v == record[k] for k, v in util.items()), f"{arch}: routed resources disagree")
            rows = record["hierarchy"]
            modes = [r for r in rows if r["module"].startswith("cm_dm_mode_engine")]
            state = next(r for r in rows if r["instance"] == "state_i")
            check(sum(r["dsp"] for r in modes) + state["dsp"] == util["dsp"], f"{arch}: DSP attribution")
            for name in (utilization, f"{folder}/utilization_hier_routed.rpt", raw_power):
                expected = record["report_sha256"][PurePosixPath(name).name]
                check(hashlib.sha256(archive.read(name)).hexdigest() == expected, name)
            groups.append({"architecture": arch, "base": R4, "shared_state": not bool(record["INDEPENDENT"]),
                           "folded": bool(record["FOLDED"]), "mode_engines": len(modes), **util,
                           "state_dsp": state["dsp"], "mode_dsp": sum(r["dsp"] for r in modes),
                           "clock_mhz": record["target_clock_mhz"], "ii_cycles": record["initiation_interval_cycles"],
                           "wns_ns": record["timing"]["wns_ns"], "sample_rate_hz": record["nominal_sample_rate_msps_per_branch"] * 1e6,
                           "vectorless_dynamic_w": float(cell(read_text(archive, raw_power), "Dynamic (W)")),
                           "raw_report_dir": folder})
        s = json.loads(read_text(archive, f"{STUDY}/results/hardware_results.json"))
        for rec in s["records"]:
            base, arch, mode = (rec[k] for k in ("base", "architecture", "profile"))
            impl, replay, power = model_folders(rec)
            util = usage(read_text(archive, f"{impl}/utilization_routed.rpt"))
            check(util == rec["routed"], f"{base}/{arch}: resource disagreement")
            p_report = read_text(archive, f"{power}/power_saif.rpt")
            p = power_fields(p_report)
            check(all(rec["power"][k] == p[k] for k in ("dynamic_w", "static_w", "total_on_chip_w", "matched_nets", "total_nets")),
                  f"{base}/{arch}/{mode}: power disagreement")
            check(cell(p_report, "Simulation Activity File").replace("\\", "/").endswith(replay + "/activity.saif"),
                  f"{base}/{arch}/{mode}: unexpected SAIF")
            sim = json.loads(read_text(archive, f"{replay}/replay.json"))
            expect = sim["samples"] // 4
            actual = read_text(archive, f"{replay}/rtl_output.hex").lower().splitlines()
            reference = read_text(archive, f"{replay}/expected.hex").lower().splitlines()
            check(len(actual) == expect and actual == reference and sim["passed"], f"{base}/{arch}/{mode}: replay mismatch")
            gap = 400 if mode == "low" else (1 if arch == "B" else 2)
            rate = sim["sample_rate_hz"]
            check(abs(sim["clock_mhz"] * 4e6 / gap / rate - 1) < 1e-6, "Rate and input gap disagree")
            profiles.append({"base": base, "architecture": arch, "profile": mode, **util, **p,
                             "clock_mhz": sim["clock_mhz"], "sample_rate_hz": rate, "samples_per_beat": 4,
                             "accepted_beat_every_cycles": gap, "mode_engines": 8 if arch == "B" else 4,
                             "dynamic_nj_per_pair": p["dynamic_w"] * 1e9 / rate,
                             "wns_ns": rec["timing"]["wns_ns"], "replay_samples": sim["samples"],
                             "captured_samples": sim["captured_samples"], "integer_word_mismatches": 0,
                             "activity_sha256": rec["replay"]["saif_sha256"], "raw_power_report_dir": power,
                             "raw_utilization_dir": impl, "raw_activity_dir": replay})
    check(len(profiles) == 16 and len(groups) == 4, "Incomplete archive")
    return {"device": abcd["device"], "tool": abcd["tool"], "formats": abcd["formats"],
            "scope": "Historical routed OOC arithmetic cores and historical RTL stimuli",
            "abcd": groups, "profiles": profiles}


def profile(base, architecture, activity_profile):
    """Return a historical activity estimate for a documented topology and throughput."""
    data = json.loads(INDEX.read_text(encoding="utf-8"))
    matches = [r for r in data["profiles"] if (r["base"], r["architecture"], r["profile"]) ==
               (base, architecture, activity_profile)]
    if len(matches) != 1:
        raise ValueError(f"No historical hardware estimate for {(base, architecture, activity_profile)}")
    return matches[0]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--import-reports", action="store_true", help="Refresh the local archive from the original projects")
    parser.add_argument("--work3", type=Path, default=HERE.parent)
    parser.add_argument("--work5", type=Path, default=HERE.parent.parent / "Work5_SSMF")
    args = parser.parse_args()
    if args.import_reports:
        import_archive(args.work3, args.work5)
    result = audit()
    INDEX.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"Audited {len(result['abcd'])} routed architectures and {len(result['profiles'])} historical SAIF reports.")
