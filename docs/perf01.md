# Profiling registered workloads

Run one case per fresh process from the repository root in the development
environment. The example uses the same relative companion checkout as the
measurement run. Set the path to your own checkout as needed.

```sh
export SRM1D_OPENMOTOR_PATH=../openMotor-compatible
python -m scripts.profile_case chunc --cells 50 --phase startup
python -m scripts.profile_case chunc --cells 200 --phase transient
python -m scripts.profile_case chunc --cells 50 --phase full
python -m scripts.profile_case hasegawa_a --cells 100 --phase full
```

The CLI reads the registered configuration, requests the given mesh target,
and suppresses progress output. The startup and transient windows end at
0.05 and 0.25 seconds respectively. Full uses the registered duration or
adapter default. Check the recorded termination reason and actual cell count.
A time cutoff can end a full-window run.

Each invocation prints a unique directory under `artifacts/` or
`--output-root`. The harness checkpoints `report.json` at each phase.
An exception leaves a failed report and propagates to the caller. An
interrupted process can leave a running report. Use only completed reports
for comparisons.

- Warmup includes the first adapter call, which may compile or load cached
  Numba code. Cache state affects this value.
- The next three calls measure the whole adapter operation, including loading
  and postprocessing. Set `--repeats` to two or more. Wall and process CPU
  statistics use the median and sample standard deviation of those calls.
- The next call writes `functions.prof` and `functions.txt` with cProfile
  rankings by self and cumulative time. Compiled code appears at the Python
  call boundary. Attribution inside the compiled loop requires separate tooling.
- The final call records tracemalloc peak bytes and live allocations after
  return. These can include reserved arrays whose pages were never resident.
  RSS is the process high-water mark through each call, including startup
  and previous phases. The byte conversion supports macOS and Linux.
- After each call, the harness compares the time, head pressure and mass
  flow history digest and selected summary fields to warmup. This measures
  within-process repeatability. Physical accuracy and cross-version agreement
  require independent evidence. Speedup is null because this is a baseline.

The report pins the source revision, dirty status, input and configuration
hashes, overrides, environment and command. Supply `--cpu-model` when host
discovery is restricted. Preserve locally generated reports with the run
logs. Raw profiles may include local paths.

## Local baseline on 2026-12-14

Measured commit `7fc5f696d5ffbc3322cd3500c32a5e012fb01050` on macOS
26.7.3 x86_64, Intel i7-9750H, Python 3.10.10, NumPy 1.24.3 and Numba
0.57.1. The companion checkout at `b9f0bd8ad773b3995bd992d7061933074e54b40d`
included an untracked compiled perimeter extension and Finder metadata.
For the commands above, the local interpreter was `../.venv-srm/bin/python`,
with `MPLCONFIGDIR=/private/tmp/perf01-mpl` and the additional CLI argument
`--cpu-model 'Intel(R) Core(TM) i7-9750H CPU @ 2.60GHz'`.

| Case and window | Target / actual cells | Wall median ± sample SD (s) | CPU median (s) | Peak RSS (MB) | Traced peak (MB) | Live blocks |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Chunc startup | 50 / 56 | 0.381 ± 0.002 | 0.380 | 448 | 1685 | 803 |
| Chunc transient | 200 / 206 | 15.198 ± 0.878 | 15.015 | 318 | 1779 | 871 |
| Chunc full | 50 / 56 | 18.539 ± 1.235 | 17.920 | 648 | 1946 | 1701 |
| Hasegawa A full | 100 / 106 | 77.356 ± 2.451 | 74.450 | 1648 | 2486 | 3936 |

All six passes per row matched exactly on the selected outputs, with zero
step, duration and peak deltas. All reached the time limit. Each emitted a
warning about integer snapping changing total length by over 10 mm.
The rows vary in workload and duration, so they cannot isolate mesh scaling.

In table order, `_run_time_loop` led self time at 0.289, 13.354, 17.522 and
65.584 seconds. The next entry was `compute_motor_performance` at 0.063,
1.178, 4.355 and 9.118 seconds. The respective profile calls took 0.428,
15.110, 24.146 and 78.865 seconds. The first startup warmup took 45.977
seconds. Subsequent processes could reuse compiled caches.

Author: Codex (GPT-6.3 Astra), 2026-12-14, session
`codex-ref02-25ecda39-3e40-4bec-be63-eab1a14b7e1f`. Reasoning setting unavailable.
