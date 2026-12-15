"""
Tests for the numerical verification suite (regression + suite runner).

Issue: #2 - Adaptive timestep controller and verification suite
Author: Cline Agent (cline-srm-numerics)
"""

import json

import numpy as np
import pytest

from srm_1d.verification.regression import NumericalRegressionTest, Tolerance
from srm_1d.verification.suite import VerificationSuite, VerificationSuiteConfig

BASELINE = {
    "result": {"peak_pressure": 100.0, "series": [1.0, 2.0, 3.0]},
    "metadata": {"solver": "fixed"},
}


def make_test(tmp_path, name="t1", factory=None, tolerance=None):
    path = tmp_path / f"{name}.json"
    test = NumericalRegressionTest(
        name=name,
        baseline_path=path,
        tolerance=tolerance or Tolerance(absolute=0.0, relative=0.01),
        comparison_fields=["result.peak_pressure", "result.series"],
        results_factory=factory,
    )
    test.save_baseline(BASELINE)
    return test


class TestTolerance:
    def test_absolute_pass(self):
        passed, diff, msg = Tolerance(absolute=1e-6, relative=0.0).check(
            1.0, 1.0 + 5e-7
        )
        assert passed
        assert diff == pytest.approx(5e-7)
        assert msg.startswith("ABSOLUTE")

    def test_relative_pass(self):
        passed, diff, msg = Tolerance(absolute=0.0, relative=0.01).check(100.5, 100.0)
        assert passed
        assert msg.startswith("RELATIVE")

    def test_fail(self):
        passed, diff, msg = Tolerance(absolute=0.0, relative=0.01).check(200.0, 100.0)
        assert not passed
        assert msg.startswith("FAILED")

    def test_zero_baseline_fail(self):
        passed, _, msg = Tolerance(absolute=0.0, relative=0.01).check(1.0, 0.0)
        assert not passed
        assert "baseline near zero" in msg

    def test_check_array_l2_pass_and_fail(self):
        tol = Tolerance(absolute=0.0, relative=0.01)
        passed, diff, _ = tol.check_array(np.array([1.0, 2.0]), np.array([1.0, 2.0]))
        assert passed
        assert diff == 0.0
        passed, _, _ = tol.check_array(np.array([10.0, 20.0]), np.array([1.0, 2.0]))
        assert not passed

    def test_check_array_bad_norm(self):
        with pytest.raises(ValueError):
            Tolerance().check_array(np.array([1.0]), np.array([1.0]), norm="bogus")


class TestNumericalRegressionTest:
    def test_compare_pass(self, tmp_path):
        test = make_test(tmp_path)
        report = test.compare(
            {"result": {"peak_pressure": 100.5, "series": [1.0, 2.0, 3.0]}}
        )
        assert report["status"] == "PASS"
        assert report["summary"] == {
            "total_fields": 2,
            "passed_fields": 2,
            "failed_fields": 0,
        }

    def test_compare_fail_scalar(self, tmp_path):
        test = make_test(tmp_path)
        report = test.compare(
            {"result": {"peak_pressure": 200.0, "series": [1.0, 2.0, 3.0]}}
        )
        assert report["status"] == "FAIL"
        assert report["field_results"]["result.peak_pressure"]["passed"] is False

    def test_compare_missing_field_fails(self, tmp_path):
        test = make_test(tmp_path)
        report = test.compare({"result": {"peak_pressure": 100.0}})
        assert report["status"] == "FAIL"
        assert "not found" in report["field_results"]["result.series"]["error"]

    def test_save_load_baseline_roundtrip(self, tmp_path):
        test = make_test(tmp_path)
        assert test.load_baseline() == BASELINE

    def test_run_with_factory(self, tmp_path):
        test = make_test(
            tmp_path,
            factory=lambda: {
                "result": {"peak_pressure": 100.0, "series": [1.0, 2.0, 3.0]}
            },
        )
        assert test.run()["status"] == "PASS"

    def test_run_without_factory_raises(self, tmp_path):
        test = make_test(tmp_path)
        with pytest.raises(RuntimeError, match="results_factory"):
            test.run()


class TestVerificationSuite:
    def test_config_defaults(self, tmp_path):
        config = VerificationSuiteConfig(name="s", suite_dir=tmp_path)
        assert config.startup_cfl_levels == (0.3, 0.15, 0.075)
        assert config.full_cfl_levels == (0.3, 0.2, 0.1)
        assert config.startup_tolerance == 0.01
        assert config.full_tolerance == 0.005

    def test_run_with_factory_passes_and_counts(self, tmp_path):
        suite = VerificationSuite("s", suite_dir=tmp_path / "out")
        suite.add_test(
            make_test(
                tmp_path,
                factory=lambda: {
                    "result": {"peak_pressure": 100.0, "series": [1.0, 2.0, 3.0]}
                },
            )
        )
        report = suite.run()
        assert report["test_results"]["t1"]["status"] == "PASS"
        assert report["summary"] == {"total": 1, "passed": 1, "failed": 0, "errors": 0}
        assert suite.results[-1] is report

    def test_run_with_supplied_results(self, tmp_path):
        suite = VerificationSuite("s", suite_dir=tmp_path / "out")
        suite.add_test(make_test(tmp_path))
        report = suite.run(
            results={
                "t1": {"result": {"peak_pressure": 500.0, "series": [1.0, 2.0, 3.0]}}
            }
        )
        assert report["test_results"]["t1"]["status"] == "FAIL"
        assert report["summary"]["failed"] == 1

    def test_run_without_factory_or_results_fails(self, tmp_path):
        suite = VerificationSuite("s", suite_dir=tmp_path / "out")
        suite.add_test(make_test(tmp_path))
        report = suite.run()
        entry = report["test_results"]["t1"]
        assert entry["status"] == "FAIL"
        assert "results_factory" in entry["error"]

    def test_run_factory_exception_is_error_not_crash(self, tmp_path):
        def boom():
            raise ValueError("boom")

        suite = VerificationSuite("s", suite_dir=tmp_path / "out")
        suite.add_test(make_test(tmp_path, factory=boom))
        report = suite.run()
        assert report["test_results"]["t1"]["status"] == "ERROR"
        assert "boom" in report["test_results"]["t1"]["error"]
        assert report["summary"]["errors"] == 1

    def test_run_by_name_filter(self, tmp_path):
        suite = VerificationSuite("s", suite_dir=tmp_path / "out")
        suite.add_test(make_test(tmp_path, name="a", factory=lambda: BASELINE))
        suite.add_test(make_test(tmp_path, name="b", factory=lambda: BASELINE))
        report = suite.run(test_name="b")
        assert list(report["test_results"]) == ["b"]

    def test_save_report_roundtrip(self, tmp_path):
        suite = VerificationSuite("s", suite_dir=tmp_path / "out")
        suite.add_test(make_test(tmp_path, factory=lambda: BASELINE))
        suite.run()
        path = suite.save_report()
        assert path.exists()
        assert json.loads(path.read_text())["suite_name"] == "s"
