"""Deterministic tests for PERF-04 batch runner, concurrency, and checkpointing."""

from __future__ import annotations

import os
import threading
import time
from pathlib import Path

from srm_1d.batch_runner import BatchTask, _clamp_workers, run_batch


def _deterministic_worker(task: BatchTask) -> dict:
    """Picklable worker function for testing process/thread/serial parity."""
    if task.payload.get("fail"):
        raise ValueError(f"intentional failure for {task.task_id}")
    delay = float(task.payload.get("sleep_s", 0.0))
    if delay > 0:
        time.sleep(delay)
    x = float(task.payload["x"])
    return {"value": x * x + task.seed}


def test_clamp_workers_bounds_oversubscription():
    cpu = max(1, os.cpu_count() or 1)
    assert _clamp_workers(0) == 1
    assert _clamp_workers(-5) == 1
    assert _clamp_workers(10_000) == cpu


def test_serial_process_thread_determinism():
    tasks = [BatchTask(task_id=f"t{i}", seed=100 + i, payload={"x": i * 1.5}) for i in range(6)]
    res_serial = run_batch(tasks, _deterministic_worker, mode="serial", max_workers=1)
    res_thread = run_batch(tasks, _deterministic_worker, mode="thread", max_workers=2)
    res_proc = run_batch(tasks, _deterministic_worker, mode="process", max_workers=2)

    assert [r.result for r in res_serial] == [r.result for r in res_thread]
    assert [r.result for r in res_serial] == [r.result for r in res_proc]
    assert all(r.status == "ok" for r in res_proc)


def test_failed_sample_retention():
    tasks = [
        BatchTask(task_id="ok1", seed=1, payload={"x": 2.0}),
        BatchTask(task_id="bad", seed=2, payload={"x": 3.0, "fail": True}),
        BatchTask(task_id="ok2", seed=3, payload={"x": 4.0}),
    ]
    results = run_batch(tasks, _deterministic_worker, mode="thread", max_workers=2)
    assert [r.status for r in results] == ["ok", "failed", "ok"]
    assert results[1].error is not None and "ValueError" in results[1].error
    assert results[0].result == {"value": 5.0}
    assert results[2].result == {"value": 19.0}


def test_cooperative_cancellation():
    cancel = threading.Event()
    cancel.set()
    tasks = [BatchTask(task_id=f"c{i}", seed=i, payload={"x": float(i)}) for i in range(4)]
    results = run_batch(tasks, _deterministic_worker, mode="serial", cancel_event=cancel)
    assert all(r.status == "canceled" for r in results)


def test_checkpoint_and_resume(tmp_path: Path):
    ckpt = tmp_path / "batch.jsonl"
    tasks = [
        BatchTask(task_id="k1", seed=10, payload={"x": 2.0}),
        BatchTask(task_id="k2", seed=20, payload={"x": 3.0, "fail": True}),
    ]
    first = run_batch(tasks, _deterministic_worker, mode="serial", checkpoint_path=ckpt)
    assert [r.status for r in first] == ["ok", "failed"]
    assert ckpt.exists()

    # Fix k2 and resume; k1 should load from checkpoint without re-running
    resumed_tasks = [
        BatchTask(task_id="k1", seed=10, payload={"x": 999.0}),  # ignored because cached
        BatchTask(task_id="k2", seed=20, payload={"x": 3.0, "fail": False}),
    ]
    second = run_batch(resumed_tasks, _deterministic_worker, mode="serial", checkpoint_path=ckpt)
    assert [r.status for r in second] == ["ok", "ok"]
    # k1 retained original cached value (2^2 + 10 = 14.0, not 999^2 + 10)
    assert second[0].result == {"value": 14.0}
    assert second[1].result == {"value": 29.0}
