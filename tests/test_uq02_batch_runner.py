"""Tests for UQ-02 reproducible batch runner, failure taxonomy, and checkpointing."""

from __future__ import annotations

import threading
from pathlib import Path

from srm_1d.uq_batch import (
    FailureCategory,
    ModelDomainError,
    NumericalDivergenceError,
    UQSample,
    compute_sample_cache_key,
    run_uq_batch,
)


def _analytic_solver(sample: UQSample, config: dict) -> dict:
    """Solver-independent analytic fixture with explicit domain & numerical errors."""
    x = float(sample.params["x"])
    if x < 0.0:
        raise ModelDomainError(f"negative physical parameter x={x}")
    if sample.params.get("diverge"):
        raise NumericalDivergenceError("non-finite residual in analytic solver")
    if sample.params.get("io_fail"):
        raise OSError("simulated disk read error")
    scale = float(config.get("scale", 1.0))
    return {"y": scale * (x ** 2) + sample.seed}


def test_cache_key_determinism_and_sensitivity():
    k1 = compute_sample_cache_key(
        solver_id="analytic", config={"a": 1, "b": 2}, seed=42, params={"x": 3.0}, code_sha="abc"
    )
    k2 = compute_sample_cache_key(
        solver_id="analytic", config={"b": 2, "a": 1}, seed=42, params={"x": 3.0}, code_sha="abc"
    )
    k3 = compute_sample_cache_key(
        solver_id="analytic", config={"a": 1, "b": 3}, seed=42, params={"x": 3.0}, code_sha="abc"
    )
    assert k1 == k2
    assert k1 != k3


def test_failure_taxonomy_preserves_all_samples():
    samples = [
        UQSample(sample_id="ok", seed=1, params={"x": 2.0}),
        UQSample(sample_id="domain_bad", seed=2, params={"x": -1.0}),
        UQSample(sample_id="num_bad", seed=3, params={"x": 1.0, "diverge": True}),
        UQSample(sample_id="sys_bad", seed=4, params={"x": 1.0, "io_fail": True}),
    ]
    manifest = run_uq_batch(
        samples,
        _analytic_solver,
        solver_id="analytic_v1",
        config={"scale": 2.0},
        mode="process",
        max_workers=2,
        code_sha="testsha",
    )
    assert manifest.counts["total"] == 4
    assert manifest.counts["ok"] == 1
    assert manifest.counts["failed"] == 3
    assert manifest.counts["by_failure_category"] == {
        FailureCategory.MODEL_DOMAIN.value: 1,
        FailureCategory.NUMERICAL.value: 1,
        FailureCategory.SYSTEM.value: 1,
    }
    assert manifest.outcomes[0].result == {"y": 9.0}
    assert manifest.outcomes[1].failure_category == FailureCategory.MODEL_DOMAIN.value
    assert manifest.outcomes[2].failure_category == FailureCategory.NUMERICAL.value
    assert manifest.outcomes[3].failure_category == FailureCategory.SYSTEM.value


def test_checkpoint_resume_and_config_invalidation(tmp_path: Path):
    ckpt = tmp_path / "uq_ckpt.jsonl"
    samples = [
        UQSample(sample_id="s1", seed=10, params={"x": 2.0}),
        UQSample(sample_id="s2", seed=20, params={"x": 3.0}),
    ]
    m1 = run_uq_batch(
        samples,
        _analytic_solver,
        solver_id="analytic_v1",
        config={"scale": 1.0},
        checkpoint_path=ckpt,
        code_sha="sha1",
    )
    assert m1.counts["ok"] == 2
    assert ckpt.exists()

    # Same config + code_sha replays from checkpoint
    m2 = run_uq_batch(
        samples,
        _analytic_solver,
        solver_id="analytic_v1",
        config={"scale": 1.0},
        checkpoint_path=ckpt,
        code_sha="sha1",
    )
    assert [o.result for o in m2.outcomes] == [o.result for o in m1.outcomes]
    assert [o.cache_key for o in m2.outcomes] == [o.cache_key for o in m1.outcomes]

    # Changed config produces different cache_key and recomputes rather than replaying stale
    m3 = run_uq_batch(
        samples,
        _analytic_solver,
        solver_id="analytic_v1",
        config={"scale": 3.0},
        checkpoint_path=ckpt,
        code_sha="sha1",
    )
    assert m3.outcomes[0].result == {"y": 22.0}
    assert m3.outcomes[0].cache_key != m1.outcomes[0].cache_key


def test_cancellation_records_canceled_category():
    cancel = threading.Event()
    cancel.set()
    samples = [UQSample(sample_id=f"c{i}", seed=i, params={"x": float(i)}) for i in range(3)]
    manifest = run_uq_batch(
        samples,
        _analytic_solver,
        solver_id="analytic_v1",
        config={"scale": 1.0},
        cancel_event=cancel,
        code_sha="sha1",
    )
    assert manifest.counts["total"] == 3
    assert manifest.counts["canceled"] == 3
    assert all(o.failure_category == FailureCategory.CANCELED.value for o in manifest.outcomes)
