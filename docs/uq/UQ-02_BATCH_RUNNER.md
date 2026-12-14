# UQ-02: Reproducible Batch Runner, Failure Taxonomy, and Checkpointing

## Scope & Architecture

[`srm_1d/uq_batch.py`](../../srm_1d/uq_batch.py) implements a solver-independent batch execution interface for UQ workloads (Issue [#19](https://github.com/israel-shero/srm_1d_Ivan/issues/19)), building on the bounded concurrency and worker-pinning primitives in [`srm_1d/batch_runner.py`](../../srm_1d/batch_runner.py):

- **Deterministic Cache Keys**: `compute_sample_cache_key()` hashes `(solver_id, code_sha, config, seed, params)` via canonical sorted JSON (`SHA-256`). Any change to solver ID, commit SHA, config, seed, or sample parameters invalidates stale checkpoint entries.
- **Failure Taxonomy (`FailureCategory`)**:
  - `model_domain`: Physical/domain input violations (`ModelDomainError`, `ValueError`, `KeyError`, `TypeError`).
  - `numerical`: Solver convergence or floating-point failures (`NumericalDivergenceError`, `ArithmeticError`, `FloatingPointError`).
  - `system`: I/O, OS, or unexpected runtime errors.
  - `canceled`: Cooperative cancellation or wall-time budget expiration.
- **No Silent Exclusion**: `len(manifest.outcomes) == len(samples)` is strictly preserved; failed and canceled samples are always retained with their `failure_category`, `error_type`, `error_message`, and `cache_key`.
- **Pinned Provenance**: `capture_provenance()` records `git_sha`, `git_dirty`, `python`, `platform`, `numpy`, and UTC timestamp.
- **Resumable Checkpointing**: JSONL checkpoints keyed by `cache_key` allow safe interruption recovery without replaying stale results across config or commit changes.

## Verification

```bash
python -m pytest tests/test_uq02_batch_runner.py tests/test_perf04_batch_runner.py -v
```
