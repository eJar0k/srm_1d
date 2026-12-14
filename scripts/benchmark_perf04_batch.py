#!/usr/bin/env python3
"""PERF-04: Batch throughput, parallelism, and resource budgets benchmark.

Benchmarks `srm_1d.openmotor_adapter.run_from_ric` via `srm_1d.batch_runner`:
- Serial vs ProcessPoolExecutor vs ThreadPoolExecutor across bounded worker counts
- Startup overhead (ProcessPool cold spawn vs warm serial)
- Per-worker peak RSS memory
- Determinism across worker counts (P_peak, I_total, t_burn)
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import statistics
import time
from pathlib import Path

import numpy as np

from srm_1d.batch_runner import BatchTask, run_batch
from srm_1d.openmotor_adapter import run_from_ric

_REPO_ROOT = Path(__file__).resolve().parent.parent
_DEFAULT_MOTOR = _REPO_ROOT / "motors" / "hasegawa_a.ric"


def _run_motor_task(task: BatchTask) -> dict:
    """Picklable worker running a single representative motor simulation."""
    motor_path = str(task.payload["motor_path"])
    kappa = float(task.payload.get("kappa", 0.45))
    t_max = float(task.payload.get("t_max", 0.4))
    result, perf = run_from_ric(
        motor_path,
        gas_props={"mu": 8.842e-5, "k": 0.3685, "Cp": 2060.0},
        kappa=kappa,
        t_max=t_max,
        P_cutoff=0.05e6,
        cfl_target=0.3,
        verbose=False,
    )
    summary = result["summary"]
    return {
        "P_peak": float(summary["P_peak"]),
        "I_total": float(summary["I_total"]),
        "t_burn": float(summary["t_burn"]),
        "steps": int(perf.get("steps", 0)),
    }


def _bench_mode(
    tasks: list[BatchTask], mode: str, max_workers: int, repeats: int
) -> tuple[dict, list[dict]]:
    wall_ms: list[float] = []
    last_outputs: list[dict] = []
    peak_rss_list: list[float] = []
    for _ in range(repeats):
        t0 = time.perf_counter()
        results = run_batch(tasks, _run_motor_task, mode=mode, max_workers=max_workers)
        wall_ms.append((time.perf_counter() - t0) * 1000.0)
        last_outputs = [r.result for r in results]
        peak_rss_list = [r.worker_peak_rss_mb for r in results]

    q75, q25 = np.percentile(wall_ms, [75, 25])
    stats = {
        "mode": mode,
        "requested_workers": max_workers,
        "effective_workers": min(max_workers, max(1, os.cpu_count() or 1)),
        "median_ms": float(statistics.median(wall_ms)),
        "mean_ms": float(statistics.mean(wall_ms)),
        "iqr_ms": float(q75 - q25),
        "min_ms": float(min(wall_ms)),
        "max_ms": float(max(wall_ms)),
        "max_worker_rss_mb": float(max(peak_rss_list)) if peak_rss_list else 0.0,
    }
    return stats, last_outputs


def run_benchmark(
    motor_path: Path = _DEFAULT_MOTOR, n_tasks: int = 4, repeats: int = 2, t_max: float = 0.4
) -> dict:
    tasks = [
        BatchTask(
            task_id=f"sim_{i:02d}",
            seed=1000 + i,
            payload={"motor_path": str(motor_path), "kappa": 0.45, "t_max": t_max},
        )
        for i in range(n_tasks)
    ]

    serial_stats, serial_outs = _bench_mode(tasks, "serial", 1, repeats)
    serial_median = serial_stats["median_ms"]

    modes: list[dict] = [serial_stats]
    serial_stats["speedup_vs_serial"] = 1.0

    max_cpu = max(1, os.cpu_count() or 1)
    worker_counts = [w for w in (1, 2, 4) if w <= max_cpu]
    if not worker_counts:
        worker_counts = [1]

    determinism_ok = True
    for mode in ("process", "thread"):
        for w in worker_counts:
            stats, outs = _bench_mode(tasks, mode, w, repeats)
            stats["speedup_vs_serial"] = (
                serial_median / stats["median_ms"] if stats["median_ms"] > 0 else 0.0
            )
            if outs != serial_outs:
                determinism_ok = False
            modes.append(stats)

    return {
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "machine": platform.machine(),
            "cpu_count": max_cpu,
            "numpy": np.__version__,
            "motor_fixture": motor_path.name,
            "n_tasks": n_tasks,
            "repeats": repeats,
        },
        "determinism_exact_across_modes": determinism_ok,
        "benchmarks": modes,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="PERF-04 batch throughput benchmark")
    parser.add_argument("--tasks", type=int, default=4, help="Tasks per batch")
    parser.add_argument("--repeats", type=int, default=2, help="Repeats per configuration")
    parser.add_argument("--t-max", type=float, default=0.4, help="Simulation t_max [s]")
    parser.add_argument("--out", type=Path, default=None, help="Optional JSON output path")
    args = parser.parse_args()

    report = run_benchmark(n_tasks=args.tasks, repeats=args.repeats, t_max=args.t_max)
    text = json.dumps(report, indent=2)
    print(text)
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(text + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
