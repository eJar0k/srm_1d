# PERF-04: Batch Throughput, Parallelism, and Resource Budgets

## Scope & Summary

This report documents the implementation and benchmark results for **PERF-04** (Issue [#37](https://github.com/israel-shero/srm_1d_Ivan/issues/37)): bounded batch execution, process vs. thread parallelism, startup overhead, per-worker memory, cooperative cancellation, incremental JSONL checkpointing, and deterministic parity across worker counts.

## Implementation

- [`srm_1d/batch_runner.py`](../../srm_1d/batch_runner.py):
  - **Bounded Concurrency**: `_clamp_workers()` restricts worker counts to `[1, os.cpu_count()]`.
  - **No Oversubscription**: `ProcessPoolExecutor` workers initialize `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`, `NUMEXPR_NUM_THREADS=1`, and `NUMBA_NUM_THREADS=1`.
  - **Bounded Queueing**: Submits at most `max_workers` tasks in flight (`FIRST_COMPLETED` loop) rather than eagerly queuing entire large sweeps.
  - **Failed Sample Retention**: Exceptions are caught per `BatchTask` and returned as `BatchResult(status="failed", error=...)` without aborting the batch.
  - **Cooperative Cancellation**: Supports `threading.Event` and `max_wall_s` wall-time budgets, marking unstarted tasks `"canceled"`.
  - **Checkpointing & Resume**: Appends completed `"ok"` records to a JSONL file and skips already-completed `task_id`s on resume.
- [`scripts/benchmark_perf04_batch.py`](../../scripts/benchmark_perf04_batch.py): Reproducible batch benchmark on `motors/hasegawa_a.ric`.
- [`tests/test_perf04_batch_runner.py`](../../tests/test_perf04_batch_runner.py): Unit tests covering worker clamping, serial/process/thread determinism, failed-sample retention, cancellation, and checkpoint/resume.

## Environment & Reproduction

- **Python**: `3.10.10`
- **Platform**: `macOS-26.7.3-x86_64-i386-64bit` (`x86_64`, `cpu_count = 12`)
- **NumPy**: `1.24.3`
- **Motor Fixture**: `motors/hasegawa_a.ric` (`n_tasks = 4`, `repeats = 2`, `t_max = 0.4s`)

### Exact Commands

```bash
python -m pytest tests/test_perf04_batch_runner.py -v
PYTHONPATH=. python scripts/benchmark_perf04_batch.py --tasks 4 --repeats 2 --t-max 0.4 --out docs/perf/perf04_benchmark_results.json
```

## Benchmark Results (`4` tasks × `hasegawa_a.ric`, `t_max = 0.4s`)

| Mode | Workers | Median (ms) | IQR (ms) | Speedup vs Serial | Max Worker RSS (MiB) |
|---|---:|---:|---:|---:|---:|
| `serial` | 1 | 26,312.2 | 1,903.7 | 1.00× | 175.9 |
| `process` | 1 | 27,602.2 | 729.5 | 0.95× | 194.3 |
| `process` | 2 | 15,094.3 | 990.1 | 1.74× | 194.7 |
| `process` | 4 | 13,872.3 | 1,236.3 | 1.90× | 194.4 |
| `thread` | 1 | 28,531.1 | 1,217.0 | 0.92× | 175.9 |
| `thread` | 2 | 17,069.5 | 12.2 | 1.54× | 222.3 |
| `thread` | 4 | **10,971.3** | 298.7 | **2.40×** | 372.6 (shared proc) |

- **Determinism Across Modes**: `determinism_exact_across_modes = true` (identical `P_peak`, `I_total`, `t_burn`, and `steps` across `serial`, `process`, and `thread` for all worker counts).
- **Process vs. Thread Trade-off**: Because `srm_1d.simulation._run_time_loop` compiles with `@njit(..., nogil=True)`, `ThreadPoolExecutor(max_workers=4)` avoids ~1.3s/worker process-spawn and module-import overhead and achieves **2.40×** speedup with **~372.6 MiB** total RSS (vs ~778 MiB aggregate across 4 separate processes). `ProcessPoolExecutor` remains preferable when strict memory/fault isolation per run is required.

## Limitations

- Benchmark used `t_max = 0.4s` on `hasegawa_a.ric` to bound runtime across 7 worker configurations; full-burn runs (`t_max = 10.0s`) will amortize process-spawn overhead further.
- `run_batch` requires picklable top-level callables when `mode="process"`.
