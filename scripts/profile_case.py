"""Profile one registered workload per process. Run as python -m scripts.profile_case."""

from __future__ import annotations

import argparse
import cProfile
import hashlib
import json
import os
import platform
import pstats
import resource
import statistics
import subprocess
import sys
import time
import tracemalloc
from datetime import datetime, timezone
from pathlib import Path
from tempfile import mkdtemp

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "cases/baseline_configs.json"


def fingerprint(result):
    """Compare selected histories exactly, outside the measured interval."""
    summary = result["summary"]
    if summary["termination_code"] not in (0, 1, 2) or not summary["steps"]:
        raise ValueError(f"Unusable run: {summary['termination']}")
    digest = hashlib.sha256()
    for key in ("time", "P_head", "massflow"):
        values = result[key]
        digest.update(values.dtype.str.encode())
        digest.update(memoryview(values).cast("B"))
    return {
        "sha256": digest.hexdigest(),
        "steps": int(summary["steps"]),
        "cells": int(summary["cells"]),
        "termination": summary["termination"],
        "duration_s": float(summary["t_burn"]),
        "peak_pa": float(summary["P_peak"]),
    }


def process_peak_bytes():
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak if sys.platform == "darwin" else peak * 1024


def measure(run, phase, output):
    profiler = cProfile.Profile() if phase == "profile" else None
    tracing = phase == "allocations"
    if tracing:
        tracemalloc.start()
    try:
        if profiler:
            profiler.enable()
        start = time.perf_counter()
        cpu = time.process_time()
        result = run()
        cpu = time.process_time() - cpu
        wall = time.perf_counter() - start
        if profiler:
            profiler.disable()
        sample = dict(phase=phase, wall_s=wall, cpu_s=cpu,
                      process_peak_bytes=process_peak_bytes())
        if tracing:
            current, peak = tracemalloc.get_traced_memory()
            sample.update(traced_current_bytes=current, traced_peak_bytes=peak)
            stats = tracemalloc.take_snapshot().statistics("lineno")
            sample["live_allocations"] = sum(row.count for row in stats)
            sample["largest_live_sites"] = [str(row) for row in stats[:10]]
    finally:
        if profiler:
            profiler.disable()
        if tracing:
            tracemalloc.stop()

    if profiler:
        profiler.dump_stats(str(output / "functions.prof"))
        with (output / "functions.txt").open("w", encoding="utf-8") as stream:
            stats = pstats.Stats(profiler, stream=stream)
            for order in ("tottime", "cumulative"):
                stats.sort_stats(order).print_stats(20)
    sample["output"] = fingerprint(result)
    return sample


def benchmark(run, repeats, output, report):
    if repeats < 2:
        raise ValueError("At least two timed runs are required")
    samples = report["samples"] = []
    target = output / "report.json"

    def save():
        temporary = target.with_suffix(".tmp")
        temporary.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n",
                             encoding="utf-8")
        temporary.replace(target)

    try:
        phases = ["warmup"] + ["timed"] * repeats + ["profile", "allocations"]
        for phase in phases:
            report.update(status="running", phase=phase)
            save()
            sample = measure(run, phase, output)
            samples.append(sample)
            reference = samples[0]["output"]
            observed = sample["output"]
            sample["deltas"] = {
                key: observed[key] - reference[key]
                for key in ("steps", "duration_s", "peak_pa")
            }
            if observed != reference:
                raise ValueError(f"Output mismatch during {phase}")
            print(phase, sample["wall_s"], flush=True)
        report["timing"] = {}
        for key in ("wall_s", "cpu_s"):
            values = [row[key] for row in samples if row["phase"] == "timed"]
            report["timing"][key] = {
                "median": statistics.median(values),
                "sample_stdev": statistics.stdev(values),
            }
        report.update(status="complete", speedup=None)
    except BaseException as error:
        report.update(status="failed", error=f"{type(error).__name__}: {error}")
        raise
    finally:
        save()


def main():
    cases = json.loads(CONFIG.read_text(encoding="utf-8"))["cases"]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=cases)
    parser.add_argument("--cells", type=int, required=True)
    parser.add_argument("--phase", choices=("startup", "transient", "full"), required=True)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--cpu-model", help="CPU label if host discovery is restricted")
    parser.add_argument("--output-root", type=Path, default=ROOT / "artifacts")
    args = parser.parse_args()
    if args.cells < 1 or args.repeats < 2:
        parser.error("Require positive cells and at least two repeats")

    from srm_1d.openmotor_adapter import run_from_ric
    from scripts.run_cadence_sensitivity import _git_value, _runtime_versions, _sha256

    config = cases[args.case]
    path = ROOT / config["motor_path"]
    options = dict(config["run_options"], target_propellant_cells=args.cells,
                   verbose=False, print_interval=0.0)
    if args.phase != "full":
        options["t_max"] = {"startup": 0.05, "transient": 0.25}[args.phase]
    if config["transport"].get("transport_path"):
        options["transport_path"] = str(ROOT / config["transport"]["transport_path"])

    args.output_root.mkdir(parents=True, exist_ok=True)
    output = Path(mkdtemp(prefix=f"perf01-{args.case}-{args.phase}-{args.cells}-",
                          dir=args.output_root))
    print(output, flush=True)
    cpu = platform.processor()
    if sys.platform == "darwin" and not args.cpu_model:
        model = subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"],
                               capture_output=True, text=True)
        cpu = model.stdout.strip() or cpu
    report = {
        "created": datetime.now(timezone.utc).isoformat(),
        "command": [sys.executable, "-m", "scripts.profile_case", *sys.argv[1:]],
        "commit": _git_value("rev-parse", "HEAD"),
        "status_at_start": _git_value("status", "--short"),
        "script_sha256": _sha256(Path(__file__)),
        "python": sys.version, "platform": platform.platform(),
        "cpu": args.cpu_model or cpu, "logical_cpus": os.cpu_count(),
        "versions": _runtime_versions(),
        "case": args.case, "window": args.phase, "repeats": args.repeats,
        "input": config["motor_path"], "input_sha256": _sha256(path),
        "config_sha256": _sha256(CONFIG), "options": options,
    }
    companion = os.environ.get("SRM1D_OPENMOTOR_PATH")
    if companion and Path(companion).is_dir():
        report["companion_commit"] = _git_value("rev-parse", "HEAD", cwd=Path(companion))
        report["companion_status"] = _git_value("status", "--short", cwd=Path(companion))

    def run():
        return run_from_ric(str(path), **options)[0]

    benchmark(run, args.repeats, output, report)


if __name__ == "__main__":
    main()
