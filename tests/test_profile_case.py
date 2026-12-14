import json
import tracemalloc

import numpy as np
import pytest

from scripts.profile_case import benchmark


def fixture_result():
    return {
        "summary": dict(termination_code=0, termination="done", steps=2,
                        cells=1, t_burn=1.0, P_peak=2.0),
        "time": np.arange(2.0),
        "P_head": np.ones(2),
        "massflow": np.zeros(2),
    }


def test_separate_instrumentation_and_timing(tmp_path):
    benchmark(fixture_result, 2, tmp_path, {})
    report = json.loads((tmp_path / "report.json").read_text())
    assert report["status"] == "complete"
    assert [row["phase"] for row in report["samples"]] == [
        "warmup", "timed", "timed", "profile", "allocations"
    ]
    for key in ("wall_s", "cpu_s"):
        a, b = [row[key] for row in report["samples"][1:3]]
        assert report["timing"][key]["median"] == (a + b) / 2
    assert report["samples"][-1]["traced_peak_bytes"] > 0
    assert (tmp_path / "functions.prof").stat().st_size > 0
    assert "fixture_result" in (tmp_path / "functions.txt").read_text()


@pytest.mark.parametrize("failure", ["drift", "exception", "incomplete"])
def test_failure_retains_partial_report(tmp_path, failure):
    calls = 0

    def run():
        nonlocal calls
        calls += 1
        result = fixture_result()
        if calls == 5:
            if failure == "exception":
                raise RuntimeError("injected")
            if failure == "incomplete":
                result["summary"]["termination_code"] = 3
            else:
                result["massflow"][0] = 1
        return result

    with pytest.raises((ValueError, RuntimeError)):
        benchmark(run, 2, tmp_path, {})
    report = json.loads((tmp_path / "report.json").read_text())
    assert report["status"] == "failed"
    assert report["phase"] == "allocations"
    assert "timing" not in report
    assert len(report["samples"]) >= 4
    assert not tracemalloc.is_tracing()
