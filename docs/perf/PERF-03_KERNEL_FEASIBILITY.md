# PERF-03: Compiled Kernel Feasibility and Fallback Benchmark

## Scope & Summary

This report documents the feasibility, performance, startup/JIT cost, cache behavior, cross-platform fallback, numerical precision, and licensing/build-cost trade-offs for compiled solver kernels in `srm_1d` (Issue [#36](https://github.com/israel-shero/srm_1d_Ivan/issues/36)).

`srm_1d` already uses optional `@njit(cache=True, fastmath=True)` (Numba) on hot solver kernels (`compute_dt_cfl`, `piso_step`, `burn_rate`, `nozzle`, `solid_thermal`, `igniter_plenum`, `grain_geometry`, `fmm_grain`) with an automatic pure-Python no-op decorator fallback when Numba is unavailable. No new compiled dependency (e.g., Cython or C/C++ extension) is required or justified given Numba's 40×–227× speedup and zero-build-step fallback.

## Environment & Reproduction

- **Python**: `3.10.10`
- **Platform**: `macOS-26.7.3-x86_64-i386-64bit` (`x86_64`)
- **NumPy**: `1.24.3`
- **Numba**: `0.57.1` (`HAS_NUMBA = True`)
- **Grid Size**: `N = 206` cells, `15` repeats

### Exact Commands

```bash
python scripts/benchmark_perf03_kernels.py --cells 206 --repeats 15 --out docs/perf/perf03_benchmark_results.json
python -m pytest tests/test_perf03_kernel_fallback.py -v
```

## Benchmark Results (`N = 206`)

| Kernel | Backend | Median (ms) | IQR (ms) | Peak Mem (KiB) | Speedup vs Python | Max Abs Delta |
|---|---|---|---|---|---|---|
| `compute_dt_cfl` | Numba `@njit` (warm) | 0.00171 | 0.00005 | 2.09 | **227.3×** | 0.0 (ref) |
| `compute_dt_cfl` | NumPy vectorized | 0.03455 | 0.03492 | 3.99 | 11.2× | 0.0 |
| `compute_dt_cfl` | Python fallback (`.py_func`) | 0.38816 | 0.17578 | 2.16 | 1.0× | 0.0 |
| `piso_step` | Numba `@njit` (warm) | 0.05587 | 0.00261 | 56.62 | **40.9×** | 0.0 (ref) |
| `piso_step` | Python fallback (`.py_func`) | 2.28721 | 0.65935 | 58.71 | 1.0× | 0.0 |

### Startup & Cache Behavior

- **Subprocess import (`from srm_1d import solver`)**: `1393.2 ms`
- **First `compute_dt_cfl` call (warm `__pycache__` disk cache)**: `1436.9 ms`
- **Cache invalidation**: `cache=True` persists LLVM-compiled machine code in `srm_1d/__pycache__/`. Cold compilation occurs only on first run after code edits or cache clear.

## Licensing, Build Cost, and Cross-Platform Fallback

- **Numba**: BSD-2-Clause license, pure-wheel installable on Linux, macOS, and Windows without a C/C++ compiler toolchain.
- **Fallback**: Every `@njit` module guards `from numba import njit` with a no-op decorator fallback (`HAS_NUMBA = False`), ensuring `srm_1d` remains runnable in environments without Numba.
- **Cython / C Extensions**: Not recommended at this time—would introduce compiler toolchain requirements, platform-specific wheel builds, and maintenance overhead without outperforming Numba's existing 41×–227× speedup on `piso_step` and `compute_dt_cfl`.

## Limitations

- Single-step kernel benchmarks (`N = 206`) isolate per-call overhead and inner-loop execution; full-burn wall time is additionally governed by time-loop orchestration and output cadence (covered under `PERF-01` / `PERF-04`).
- `fastmath=True` showed `0.0` max abs/rel delta on the tested `piso_step` and `compute_dt_cfl` inputs, though IEEE-754 strictness remains preserved via the pure-Python fallback path.
