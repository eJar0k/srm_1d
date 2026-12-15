"""suite.py - Verification Suite"""

from __future__ import annotations

import json
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, Optional, Union

from .regression import NumericalRegressionTest


@dataclass
class VerificationSuiteConfig:
    name: str
    suite_dir: Path
    startup_cfl_levels: tuple = (0.3, 0.15, 0.075)
    full_cfl_levels: tuple = (0.3, 0.2, 0.1)
    startup_tolerance: float = 0.01
    full_tolerance: float = 0.005


class VerificationSuite:
    def __init__(
        self,
        name: str,
        suite_dir: Optional[Union[str, Path]] = None,
        config: Optional[VerificationSuiteConfig] = None,
    ):
        self.name = name
        self.suite_dir = Path(suite_dir or f"verification_results/{name}")
        self.config = config or VerificationSuiteConfig(
            name=name, suite_dir=self.suite_dir
        )
        self.tests = []
        self.results = []
        self.suite_dir.mkdir(parents=True, exist_ok=True)

    def add_test(self, test: NumericalRegressionTest) -> None:
        self.tests.append(test)

    def run(
        self,
        test_name: Optional[str] = None,
        results: Optional[Dict[str, Dict[str, Any]]] = None,
    ) -> Dict[str, Any]:
        """Execute registered tests and compare against baselines.

        New results come from ``results[test.name]`` when supplied,
        otherwise from the test's ``results_factory``. Tests with
        neither are reported as FAIL; exceptions become ERROR
        entries instead of aborting the suite.
        """
        report: Dict[str, Any] = {
            "suite_name": self.name,
            "timestamp": datetime.utcnow().isoformat(),
            "test_results": {},
        }
        tests = (
            self.tests
            if test_name is None
            else [t for t in self.tests if t.name == test_name]
        )
        passed = failed = errors = 0
        for test in tests:
            try:
                if results is not None and test.name in results:
                    result = test.compare(results[test.name])
                elif test.results_factory is not None:
                    result = test.run()
                else:
                    result = {
                        "test_name": test.name,
                        "status": "FAIL",
                        "error": (
                            "No results supplied and no results_factory configured"
                        ),
                    }
            except Exception as exc:
                result = {
                    "test_name": test.name,
                    "status": "ERROR",
                    "error": f"{type(exc).__name__}: {exc}",
                }
            report["test_results"][test.name] = result
            if result.get("status") == "PASS":
                passed += 1
            elif result.get("status") == "ERROR":
                errors += 1
            else:
                failed += 1
        report["summary"] = {
            "total": len(tests),
            "passed": passed,
            "failed": failed,
            "errors": errors,
        }
        self.results.append(report)
        return report

    def save_report(self, results: Optional[Dict] = None, fmt: str = "json") -> Path:
        if results is None:
            results = self.results[-1] if self.results else {}
        report_dir = self.suite_dir / "reports"
        report_dir.mkdir(parents=True, exist_ok=True)
        timestamp = datetime.utcnow().strftime("%Y%m%d_%H%M%S")
        if fmt == "json":
            path = report_dir / f"{self.name}_{timestamp}.json"
            with open(path, "w") as f:
                json.dump(results, f, indent=2)
        else:
            raise ValueError(f"Unknown format: {fmt}")
        return path
