"""UQ-02: Solver-independent reproducible batch runner, failure taxonomy, and checkpointing.

Builds on `srm_1d.batch_runner` to provide:
- Deterministic cache keys over (solver_id, code_sha, config, seed, params)
- Structured failure taxonomy separating model-domain, numerical, system, and canceled outcomes
- Pinned provenance capture (git SHA, Python/NumPy/platform versions, UTC timestamp)
- Resumable JSONL checkpointing keyed by cache_key (prevents stale replay on config/commit drift)
- Strict invariant: failed and canceled samples are always retained in the manifest
"""

from __future__ import annotations

import hashlib
import json
import platform
import subprocess
import threading
import time
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from enum import Enum
from pathlib import Path
from typing import Any, Callable, Iterable

import numpy as np

from srm_1d.batch_runner import BatchTask, _clamp_workers, run_batch


class FailureCategory(str, Enum):
    """Structured failure taxonomy for UQ batch samples."""

    MODEL_DOMAIN = "model_domain"
    NUMERICAL = "numerical"
    SYSTEM = "system"
    CANCELED = "canceled"


class ModelDomainError(ValueError):
    """Raised when sample parameters violate physical or model-domain validity."""


class NumericalDivergenceError(ArithmeticError):
    """Raised when a solver fails to converge or produces non-finite state."""


def classify_exception(exc: BaseException) -> FailureCategory:
    """Classify an exception into model_domain, numerical, or system."""
    if isinstance(exc, (ModelDomainError, ValueError, KeyError, TypeError)):
        return FailureCategory.MODEL_DOMAIN
    if isinstance(exc, (NumericalDivergenceError, ArithmeticError, FloatingPointError)):
        return FailureCategory.NUMERICAL
    return FailureCategory.SYSTEM


def compute_sample_cache_key(
    *,
    solver_id: str,
    config: dict[str, Any],
    seed: int,
    params: dict[str, Any],
    code_sha: str | None = None,
) -> str:
    """Return a deterministic SHA-256 cache key for one UQ sample."""
    canonical = json.dumps(
        {
            "solver_id": solver_id,
            "code_sha": code_sha,
            "config": config,
            "seed": int(seed),
            "params": params,
        },
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    )
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


def capture_provenance(repo_root: Path | None = None) -> dict[str, Any]:
    """Capture pinned environment and VCS provenance metadata."""
    git_sha: str | None = None
    git_dirty: bool | None = None
    try:
        cwd = str(repo_root) if repo_root is not None else None
        git_sha = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=cwd, text=True, stderr=subprocess.DEVNULL
        ).strip()
        status = subprocess.check_output(
            ["git", "status", "--porcelain"], cwd=cwd, text=True, stderr=subprocess.DEVNULL
        ).strip()
        git_dirty = bool(status)
    except Exception:  # noqa: BLE001
        pass

    return {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "git_sha": git_sha,
        "git_dirty": git_dirty,
        "python": platform.python_version(),
        "platform": platform.platform(),
        "numpy": np.__version__,
    }


@dataclass(frozen=True)
class UQSample:
    """A single solver-independent UQ sample."""

    sample_id: str
    seed: int
    params: dict[str, Any]


@dataclass
class UQSampleOutcome:
    """Structured outcome for one UQSample, preserving failures and cache keys."""

    sample_id: str
    seed: int
    cache_key: str
    status: str  # "ok" | "failed" | "canceled"
    failure_category: str | None = None
    error_type: str | None = None
    error_message: str | None = None
    result: Any = None
    elapsed_ms: float = 0.0
    worker_peak_rss_mb: float = 0.0

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class UQBatchManifest:
    """Complete reproducible UQ batch manifest with provenance and summary counts."""

    schema_version: str
    solver_id: str
    provenance: dict[str, Any]
    config: dict[str, Any]
    mode: str
    effective_workers: int
    counts: dict[str, Any]
    outcomes: list[UQSampleOutcome]

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": self.schema_version,
            "solver_id": self.solver_id,
            "provenance": self.provenance,
            "config": self.config,
            "mode": self.mode,
            "effective_workers": self.effective_workers,
            "counts": self.counts,
            "outcomes": [o.to_dict() for o in self.outcomes],
        }


class _SolverTaskAdapter:
    """Picklable callable wrapper classifying exceptions into FailureCategory."""

    def __init__(self, solver_fn: Callable[[UQSample, dict[str, Any]], Any], config: dict[str, Any]):
        self.solver_fn = solver_fn
        self.config = config

    def __call__(self, task: BatchTask) -> dict[str, Any]:
        sample = UQSample(
            sample_id=task.task_id,
            seed=task.seed,
            params=task.payload["params"],
        )
        try:
            out = self.solver_fn(sample, self.config)
            return {"ok": True, "result": out}
        except BaseException as exc:  # noqa: BLE001
            cat = classify_exception(exc)
            return {
                "ok": False,
                "failure_category": cat.value,
                "error_type": type(exc).__name__,
                "error_message": str(exc),
            }


def _load_uq_checkpoint(checkpoint_path: Path) -> dict[str, UQSampleOutcome]:
    """Load completed 'ok' outcomes keyed by cache_key."""
    cached: dict[str, UQSampleOutcome] = {}
    if not checkpoint_path.exists():
        return cached
    for line in checkpoint_path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        data = json.loads(line)
        if data.get("status") == "ok" and data.get("cache_key"):
            cached[data["cache_key"]] = UQSampleOutcome(**data)
    return cached


def _append_uq_checkpoint(checkpoint_path: Path, outcome: UQSampleOutcome) -> None:
    checkpoint_path.parent.mkdir(parents=True, exist_ok=True)
    with checkpoint_path.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(outcome.to_dict()) + "\n")


def run_uq_batch(
    samples: Iterable[UQSample],
    solver_fn: Callable[[UQSample, dict[str, Any]], Any],
    *,
    solver_id: str,
    config: dict[str, Any],
    mode: str = "serial",
    max_workers: int = 1,
    checkpoint_path: Path | None = None,
    cancel_event: threading.Event | None = None,
    max_wall_s: float | None = None,
    code_sha: str | None = None,
    repo_root: Path | None = None,
) -> UQBatchManifest:
    """Execute a solver-independent UQ batch with provenance, failure taxonomy, and checkpointing."""
    sample_list = list(samples)
    provenance = capture_provenance(repo_root=repo_root)
    effective_code_sha = code_sha if code_sha is not None else provenance.get("git_sha")
    workers = _clamp_workers(max_workers)

    cache_keys: dict[str, str] = {
        s.sample_id: compute_sample_cache_key(
            solver_id=solver_id,
            config=config,
            seed=s.seed,
            params=s.params,
            code_sha=effective_code_sha,
        )
        for s in sample_list
    }

    cached_by_key = _load_uq_checkpoint(checkpoint_path) if checkpoint_path is not None else {}
    outcomes_by_id: dict[str, UQSampleOutcome] = {}
    to_run: list[BatchTask] = []

    for s in sample_list:
        ckey = cache_keys[s.sample_id]
        if ckey in cached_by_key:
            cached = cached_by_key[ckey]
            outcomes_by_id[s.sample_id] = UQSampleOutcome(
                sample_id=s.sample_id,
                seed=s.seed,
                cache_key=ckey,
                status=cached.status,
                failure_category=cached.failure_category,
                error_type=cached.error_type,
                error_message=cached.error_message,
                result=cached.result,
                elapsed_ms=cached.elapsed_ms,
                worker_peak_rss_mb=cached.worker_peak_rss_mb,
            )
        else:
            to_run.append(
                BatchTask(
                    task_id=s.sample_id,
                    seed=s.seed,
                    payload={"params": s.params},
                )
            )

    if to_run:
        adapter = _SolverTaskAdapter(solver_fn, config)
        raw_results = run_batch(
            to_run,
            adapter,
            mode=mode,
            max_workers=workers,
            checkpoint_path=None,  # UQ checkpointing is keyed by cache_key below
            cancel_event=cancel_event,
            max_wall_s=max_wall_s,
        )
        for r in raw_results:
            ckey = cache_keys[r.task_id]
            if r.status == "canceled":
                outcome = UQSampleOutcome(
                    sample_id=r.task_id,
                    seed=r.seed,
                    cache_key=ckey,
                    status="canceled",
                    failure_category=FailureCategory.CANCELED.value,
                    elapsed_ms=r.elapsed_ms,
                    worker_peak_rss_mb=r.worker_peak_rss_mb,
                )
            elif r.status == "ok" and isinstance(r.result, dict) and r.result.get("ok"):
                outcome = UQSampleOutcome(
                    sample_id=r.task_id,
                    seed=r.seed,
                    cache_key=ckey,
                    status="ok",
                    result=r.result["result"],
                    elapsed_ms=r.elapsed_ms,
                    worker_peak_rss_mb=r.worker_peak_rss_mb,
                )
            elif r.status == "ok" and isinstance(r.result, dict):
                outcome = UQSampleOutcome(
                    sample_id=r.task_id,
                    seed=r.seed,
                    cache_key=ckey,
                    status="failed",
                    failure_category=r.result["failure_category"],
                    error_type=r.result["error_type"],
                    error_message=r.result["error_message"],
                    elapsed_ms=r.elapsed_ms,
                    worker_peak_rss_mb=r.worker_peak_rss_mb,
                )
            else:
                outcome = UQSampleOutcome(
                    sample_id=r.task_id,
                    seed=r.seed,
                    cache_key=ckey,
                    status="failed",
                    failure_category=FailureCategory.SYSTEM.value,
                    error_type="BatchExecutionError",
                    error_message=r.error,
                    elapsed_ms=r.elapsed_ms,
                    worker_peak_rss_mb=r.worker_peak_rss_mb,
                )

            outcomes_by_id[r.task_id] = outcome
            if checkpoint_path is not None and outcome.status in {"ok", "failed"}:
                _append_uq_checkpoint(checkpoint_path, outcome)

    ordered_outcomes = [outcomes_by_id[s.sample_id] for s in sample_list]
    by_cat: dict[str, int] = {}
    for o in ordered_outcomes:
        if o.failure_category is not None:
            by_cat[o.failure_category] = by_cat.get(o.failure_category, 0) + 1

    counts = {
        "total": len(ordered_outcomes),
        "ok": sum(1 for o in ordered_outcomes if o.status == "ok"),
        "failed": sum(1 for o in ordered_outcomes if o.status == "failed"),
        "canceled": sum(1 for o in ordered_outcomes if o.status == "canceled"),
        "by_failure_category": by_cat,
    }

    return UQBatchManifest(
        schema_version="1.0",
        solver_id=solver_id,
        provenance=provenance,
        config=config,
        mode=mode,
        effective_workers=workers,
        counts=counts,
        outcomes=ordered_outcomes,
    )
