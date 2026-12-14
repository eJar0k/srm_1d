#!/usr/bin/env python3
"""PERF-03: Compiled kernel feasibility and fallback benchmark.

Benchmarks isolated solver kernels (`compute_dt_cfl`, `piso_step`) across:
1. Numba `@njit(cache=True, fastmath=True)` (warm cache + cold-start subprocess)
2. Pure-Python fallback (`.py_func` / uncompiled Python)
3. Vectorized NumPy (for `compute_dt_cfl`)

Reports wall-time median, IQR/std, peak memory (`tracemalloc`), speedup,
and numerical precision deltas without altering solver defaults.
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import statistics
import subprocess
import sys
import time
import tracemalloc
from pathlib import Path

import numpy as np

from srm_1d import solver


def _numpy_compute_dt_cfl(
    u: np.ndarray, a_sound: float, dx: float, N: int, cfl_target: float, dt_max: float
) -> float:
    """Vectorized NumPy implementation of `solver.compute_dt_cfl`."""
    max_speed = float(np.max(np.abs(u[:N])) + a_sound)
    if max_speed <= 0.0:
        return dt_max
    return min(cfl_target * dx / max_speed, dt_max)


def _make_piso_inputs(N: int = 206):
    """Create representative 1-D motor flow state arrays for `piso_step`."""
    rho = np.full(N, 5.0, dtype=np.float64)
    u = np.linspace(0.0, 220.0, N + 1, dtype=np.float64)
    P = np.linspace(4.2e6, 3.8e6, N, dtype=np.float64)
    T = np.full(N, 2800.0, dtype=np.float64)
    A_port = np.full(N, 0.0025, dtype=np.float64)
    D_hyd = np.full(N, 0.056, dtype=np.float64)
    mass_source = np.full(N, 12.0, dtype=np.float64)
    thermal_source = np.full(N, 3.0e7, dtype=np.float64)
    momentum_source = np.zeros(N, dtype=np.float64)
    f_darcy = np.full(N, 0.02, dtype=np.float64)
    gamma_arr = np.full(N, 1.22, dtype=np.float64)
    R_arr = np.full(N, 320.0, dtype=np.float64)
    Cp_arr = np.full(N, 1774.0, dtype=np.float64)
    T_ceiling_arr = np.full(N, 3200.0, dtype=np.float64)
    return (
        rho, u, P, T, A_port, D_hyd,
        mass_source, thermal_source, momentum_source, f_darcy,
        0.005, 2.0e-6, gamma_arr, R_arr, Cp_arr, T_ceiling_arr,
        0.0008, 101325.0, 300.0, N, 0.0,
    )


def _time_callable(fn, args, repeats: int = 15, copy_arrays: bool = False):
    """Time `fn(*args)` over `repeats` iterations and measure peak memory."""
    times_ms: list[float] = []
    tracemalloc.start()
    last_out = None
    for _ in range(repeats):
        call_args = tuple(a.copy() if (copy_arrays and isinstance(a, np.ndarray)) else a for a in args)
        t0 = time.perf_counter()
        last_out = fn(*call_args)
        t1 = time.perf_counter()
        times_ms.append((t1 - t0) * 1000.0)
    _, peak_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()

    q75, q25 = np.percentile(times_ms, [75, 25])
    return {
        "median_ms": float(statistics.median(times_ms)),
        "mean_ms": float(statistics.mean(times_ms)),
        "std_ms": float(statistics.stdev(times_ms)) if len(times_ms) > 1 else 0.0,
        "iqr_ms": float(q75 - q25),
        "min_ms": float(min(times_ms)),
        "max_ms": float(max(times_ms)),
        "peak_mem_kib": float(peak_bytes / 1024.0),
    }, last_out


def _measure_cold_vs_warm_subprocess(N: int = 206) -> dict[str, float]:
    """Measure first-call JIT/import overhead in a fresh Python subprocess."""
    code = (
        "import time, numpy as np\n"
        "t0 = time.perf_counter()\n"
        "from srm_1d import solver\n"
        "t_import = time.perf_counter() - t0\n"
        f"N = {N}\n"
        "u = np.linspace(0.0, 220.0, N + 1, dtype=np.float64)\n"
        "t1 = time.perf_counter()\n"
        "solver.compute_dt_cfl(u, 950.0, 0.005, N, 0.3, 1e-4)\n"
        "t_cfl_first = time.perf_counter() - t1\n"
        "print(f'{t_import*1000:.3f},{t_cfl_first*1000:.3f}')\n"
    )
    proc = subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        check=True,
    )
    t_import_ms, t_cfl_first_ms = [float(x) for x in proc.stdout.strip().splitlines()[-1].split(",")]
    return {
        "subprocess_import_ms": t_import_ms,
        "subprocess_first_cfl_ms": t_cfl_first_ms,
    }


def run_benchmark(N: int = 206, repeats: int = 15) -> dict:
    has_numba = getattr(solver, "HAS_NUMBA", False)
    results: dict = {
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "machine": platform.machine(),
            "numpy": np.__version__,
            "has_numba": bool(has_numba),
            "N_cells": N,
            "repeats": repeats,
        },
        "startup": _measure_cold_vs_warm_subprocess(N=N),
        "kernels": {},
    }

    # 1. compute_dt_cfl
    u = np.linspace(0.0, 220.0, N + 1, dtype=np.float64)
    cfl_args = (u, 950.0, 0.005, N, 0.3, 1e-4)
    # Warmup
    solver.compute_dt_cfl(*cfl_args)
    _numpy_compute_dt_cfl(*cfl_args)

    cfl_numba_stats, cfl_numba_val = _time_callable(solver.compute_dt_cfl, cfl_args, repeats=repeats)
    cfl_numpy_stats, cfl_numpy_val = _time_callable(_numpy_compute_dt_cfl, cfl_args, repeats=repeats)

    cfl_entry: dict = {
        "numba_warm": cfl_numba_stats,
        "numpy_vectorized": cfl_numpy_stats,
        "delta_numba_vs_numpy_abs": abs(float(cfl_numba_val) - float(cfl_numpy_val)),
    }
    if has_numba and hasattr(solver.compute_dt_cfl, "py_func"):
        py_fn = solver.compute_dt_cfl.py_func
        cfl_py_stats, cfl_py_val = _time_callable(py_fn, cfl_args, repeats=repeats)
        cfl_entry["python_fallback"] = cfl_py_stats
        cfl_entry["speedup_numba_vs_python"] = (
            cfl_py_stats["median_ms"] / cfl_numba_stats["median_ms"]
            if cfl_numba_stats["median_ms"] > 0
            else None
        )
        cfl_entry["delta_numba_vs_python_abs"] = abs(float(cfl_numba_val) - float(cfl_py_val))
    results["kernels"]["compute_dt_cfl"] = cfl_entry

    # 2. piso_step
    piso_args = _make_piso_inputs(N=N)
    # Warmup
    solver.piso_step(*(a.copy() if isinstance(a, np.ndarray) else a for a in piso_args))

    piso_numba_stats, piso_numba_out = _time_callable(
        solver.piso_step, piso_args, repeats=repeats, copy_arrays=True
    )
    piso_entry: dict = {"numba_warm": piso_numba_stats}

    if has_numba and hasattr(solver.piso_step, "py_func"):
        py_piso = solver.piso_step.py_func
        piso_py_stats, piso_py_out = _time_callable(
            py_piso, piso_args, repeats=max(3, min(repeats, 5)), copy_arrays=True
        )
        piso_entry["python_fallback"] = piso_py_stats
        piso_entry["speedup_numba_vs_python"] = (
            piso_py_stats["median_ms"] / piso_numba_stats["median_ms"]
            if piso_numba_stats["median_ms"] > 0
            else None
        )
        max_abs = max(
            float(np.max(np.abs(a - b))) for a, b in zip(piso_numba_out, piso_py_out)
        )
        max_rel = max(
            float(np.max(np.abs(a - b) / np.maximum(np.abs(b), 1e-12)))
            for a, b in zip(piso_numba_out, piso_py_out)
        )
        piso_entry["delta_numba_vs_python_max_abs"] = max_abs
        piso_entry["delta_numba_vs_python_max_rel"] = max_rel

    results["kernels"]["piso_step"] = piso_entry
    return results


def main() -> int:
    parser = argparse.ArgumentParser(description="PERF-03 kernel feasibility benchmark")
    parser.add_argument("--cells", type=int, default=206, help="Number of grid cells")
    parser.add_argument("--repeats", type=int, default=15, help="Timing repeats")
    parser.add_argument("--out", type=Path, default=None, help="Optional JSON output path")
    args = parser.parse_args()

    report = run_benchmark(N=args.cells, repeats=args.repeats)
    text = json.dumps(report, indent=2)
    print(text)
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(text + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
