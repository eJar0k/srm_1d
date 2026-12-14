"""PERF-04: Bounded, deterministic batch execution with checkpointing and cancellation.

Provides a lightweight batch runner for UQ / parameter-sweep workloads with:
- Bounded concurrency (clamped to available CPU count, no oversubscription)
- ProcessPoolExecutor, ThreadPoolExecutor, and serial execution modes
- Deterministic task ordering and seed propagation
- Failed sample retention (exceptions recorded per task without aborting batch)
- Cooperative cancellation via threading.Event or wall-time budget
- Incremental JSONL checkpointing and resume
"""

from __future__ import annotations

import json
import os
import resource
import sys
import threading
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, ThreadPoolExecutor, wait
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Callable, Iterable


def _clamp_workers(requested: int) -> int:
    """Clamp requested worker count to [1, os.cpu_count()]."""
    cpu_count = max(1, os.cpu_count() or 1)
    return max(1, min(int(requested), cpu_count))


def _worker_init_no_oversubscription() -> None:
    """Pin BLAS/OpenMP/Numba thread pools to 1 inside worker processes."""
    for var in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "NUMBA_NUM_THREADS",
    ):
        os.environ.setdefault(var, "1")


def _get_max_rss_mb() -> float:
    """Return current process peak RSS in MiB (platform-aware)."""
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == "darwin":
        return float(rss) / (1024.0 * 1024.0)
    return float(rss) / 1024.0


@dataclass(frozen=True)
class BatchTask:
    """A single unit of work in a deterministic batch."""

    task_id: str
    seed: int
    payload: dict[str, Any]


@dataclass
class BatchResult:
    """Outcome of a single BatchTask, including failures and resource metrics."""

    task_id: str
    status: str  # "ok" | "failed" | "canceled"
    seed: int
    result: Any = None
    error: str | None = None
    elapsed_ms: float = 0.0
    worker_peak_rss_mb: float = 0.0

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _execute_task(fn: Callable[[BatchTask], Any], task: BatchTask) -> BatchResult:
    """Execute one task, retaining any exception as a failed BatchResult."""
    t0 = time.perf_counter()
    try:
        out = fn(task)
        elapsed_ms = (time.perf_counter() - t0) * 1000.0
        return BatchResult(
            task_id=task.task_id,
            status="ok",
            seed=task.seed,
            result=out,
            error=None,
            elapsed_ms=elapsed_ms,
            worker_peak_rss_mb=_get_max_rss_mb(),
        )
    except Exception as exc:  # noqa: BLE001
        elapsed_ms = (time.perf_counter() - t0) * 1000.0
        return BatchResult(
            task_id=task.task_id,
            status="failed",
            seed=task.seed,
            result=None,
            error=f"{type(exc).__name__}: {exc}",
            elapsed_ms=elapsed_ms,
            worker_peak_rss_mb=_get_max_rss_mb(),
        )


def _load_checkpoint(checkpoint_path: Path) -> dict[str, BatchResult]:
    """Load previously completed 'ok' task results from a JSONL checkpoint."""
    completed: dict[str, BatchResult] = {}
    if not checkpoint_path.exists():
        return completed
    for line in checkpoint_path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        data = json.loads(line)
        if data.get("status") == "ok":
            completed[data["task_id"]] = BatchResult(**data)
    return completed


def _append_checkpoint(checkpoint_path: Path, record: BatchResult) -> None:
    checkpoint_path.parent.mkdir(parents=True, exist_ok=True)
    with checkpoint_path.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(record.to_dict()) + "\n")


def run_batch(
    tasks: Iterable[BatchTask],
    fn: Callable[[BatchTask], Any],
    *,
    mode: str = "serial",
    max_workers: int = 1,
    checkpoint_path: Path | None = None,
    cancel_event: threading.Event | None = None,
    max_wall_s: float | None = None,
) -> list[BatchResult]:
    """Run a batch of tasks with bounded concurrency, cancellation, and checkpointing.

    Parameters
    ----------
    tasks:
        Iterable of ``BatchTask`` items. Output is returned in the input order.
    fn:
        Top-level picklable callable accepting ``BatchTask`` and returning a
        JSON-serializable result.
    mode:
        ``"serial"``, ``"process"``, or ``"thread"``.
    max_workers:
        Requested concurrency; clamped to ``[1, os.cpu_count()]``.
    checkpoint_path:
        Optional JSONL file for incremental checkpointing and resume.
    cancel_event:
        Optional ``threading.Event`` for cooperative cancellation.
    max_wall_s:
        Optional wall-time budget in seconds; remaining tasks are marked
        ``"canceled"`` once exceeded.
    """
    if mode not in {"serial", "process", "thread"}:
        raise ValueError(f"Unsupported mode: {mode!r}")

    task_list = list(tasks)
    workers = _clamp_workers(max_workers)
    t_start = time.perf_counter()

    cached = _load_checkpoint(checkpoint_path) if checkpoint_path is not None else {}
    results_by_id: dict[str, BatchResult] = {}
    pending_tasks: list[BatchTask] = []

    for t in task_list:
        if t.task_id in cached:
            results_by_id[t.task_id] = cached[t.task_id]
        else:
            pending_tasks.append(t)

    def _is_canceled() -> bool:
        if cancel_event is not None and cancel_event.is_set():
            return True
        if max_wall_s is not None and (time.perf_counter() - t_start) >= max_wall_s:
            return True
        return False

    if mode == "serial" or workers == 1 and mode == "serial":
        for t in pending_tasks:
            if _is_canceled():
                results_by_id[t.task_id] = BatchResult(
                    task_id=t.task_id, status="canceled", seed=t.seed
                )
                continue
            res = _execute_task(fn, t)
            results_by_id[t.task_id] = res
            if checkpoint_path is not None and res.status == "ok":
                _append_checkpoint(checkpoint_path, res)
    else:
        pool_cls = ProcessPoolExecutor if mode == "process" else ThreadPoolExecutor
        pool_kwargs: dict[str, Any] = {"max_workers": workers}
        if mode == "process":
            pool_kwargs["initializer"] = _worker_init_no_oversubscription

        with pool_cls(**pool_kwargs) as executor:
            future_to_task = {}
            task_iter = iter(pending_tasks)

            # Prime up to `workers` tasks (bounded queue, no eager flood)
            for t in task_iter:
                if _is_canceled():
                    results_by_id[t.task_id] = BatchResult(
                        task_id=t.task_id, status="canceled", seed=t.seed
                    )
                    break
                fut = executor.submit(_execute_task, fn, t)
                future_to_task[fut] = t
                if len(future_to_task) >= workers:
                    break

            while future_to_task:
                done, _ = wait(
                    future_to_task.keys(), timeout=0.05, return_when=FIRST_COMPLETED
                )
                for fut in done:
                    t = future_to_task.pop(fut)
                    res = fut.result()
                    results_by_id[t.task_id] = res
                    if checkpoint_path is not None and res.status == "ok":
                        _append_checkpoint(checkpoint_path, res)

                    if not _is_canceled():
                        nxt = next(task_iter, None)
                        if nxt is not None:
                            nfut = executor.submit(_execute_task, fn, nxt)
                            future_to_task[nfut] = nxt

                if _is_canceled() and not future_to_task:
                    break

            # Mark any unsubmitted tasks as canceled
            for t in task_iter:
                if t.task_id not in results_by_id:
                    results_by_id[t.task_id] = BatchResult(
                        task_id=t.task_id, status="canceled", seed=t.seed
                    )

    return [results_by_id[t.task_id] for t in task_list]
