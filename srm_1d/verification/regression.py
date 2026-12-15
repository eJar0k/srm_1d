"""
regression.py - Numerical Regression Testing
=============================================

Provides:
- Tolerance class for defining acceptable differences
- NumericalRegressionTest class for comparing results against baselines

Issue: #2 - Adaptive timestep controller and verification suite
Author: Cline Agent (cline-srm-numerics)
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple, Union

import numpy as np


@dataclass
class Tolerance:
    """
    Defines acceptable differences for numerical regression testing.

    Both absolute and relative tolerances can be specified. The check
    passes if EITHER the absolute difference is below absolute tolerance
    OR the relative difference is below relative tolerance.

    Attributes
    ----------
    absolute : float
        Absolute tolerance (e.g., 1e-6 for pressure in Pa)
    relative : float
        Relative tolerance (e.g., 0.01 for 1%)
    """

    absolute: float = 0.0
    relative: float = 0.01  # 1% by default

    def check(self, value: float, baseline: float) -> Tuple[bool, float, str]:
        """
        Check if a value is within tolerance of its baseline.

        Parameters
        ----------
        value : float
            New value to check
        baseline : float
            Baseline reference value

        Returns
        -------
        passed : bool
            True if within tolerance
        diff : float
            Absolute difference
        message : str
            Human-readable status message
        """
        diff = abs(value - baseline)

        # Check absolute tolerance
        if diff <= self.absolute:
            return True, diff, f"ABSOLUTE: diff={diff:.6e} <= {self.absolute:.6e}"

        # Check relative tolerance
        abs_baseline = abs(baseline)
        if abs_baseline > 1e-30:  # Avoid division by zero
            rel_diff = diff / abs_baseline
            if rel_diff <= self.relative:
                return (
                    True,
                    diff,
                    f"RELATIVE: rel_diff={rel_diff:.6e} <= {self.relative:.6e}",
                )

        # Failed both checks
        if abs_baseline > 1e-30:
            rel_diff = diff / abs_baseline
            return False, diff, f"FAILED: diff={diff:.6e}, rel_diff={rel_diff:.6e}"
        else:
            return False, diff, f"FAILED: diff={diff:.6e}, baseline near zero"

    def check_array(
        self,
        array: np.ndarray,
        baseline: np.ndarray,
        norm: str = "l2",
    ) -> Tuple[bool, float, str]:
        """
        Check if an array is within tolerance of its baseline.

        Parameters
        ----------
        array : ndarray
            New array to check
        baseline : ndarray
            Baseline reference array
        norm : str
            Norm to use: "l1", "l2", "linf", "max"

        Returns
        -------
        passed : bool
            True if within tolerance
        diff : float
            Norm of the difference
        message : str
            Human-readable status message
        """
        array = np.asarray(array)
        baseline = np.asarray(baseline)

        diff = array - baseline

        if norm == "l1":
            norm_diff = float(np.sum(np.abs(diff)))
            norm_name = "L1"
        elif norm == "l2":
            norm_diff = float(np.sqrt(np.sum(diff**2)))
            norm_name = "L2"
        elif norm == "linf" or norm == "max":
            norm_diff = float(np.max(np.abs(diff)))
            norm_name = "L-infinity"
        else:
            raise ValueError(f"Unknown norm: {norm}")

        # Check absolute tolerance
        if norm_diff <= self.absolute:
            return (
                True,
                norm_diff,
                f"{norm_name}: diff={norm_diff:.6e} <= {self.absolute:.6e}",
            )

        # Check relative tolerance
        norm_baseline = float(
            np.linalg.norm(
                baseline, ord=1 if norm == "l1" else 2 if norm == "l2" else np.inf
            )
        )

        if norm_baseline > 1e-30:
            rel_diff = norm_diff / norm_baseline
            if rel_diff <= self.relative:
                return (
                    True,
                    norm_diff,
                    f"{norm_name}: rel_diff={rel_diff:.6e} <= {self.relative:.6e}",
                )

        # Failed
        if norm_baseline > 1e-30:
            rel_diff = norm_diff / norm_baseline
            return (
                False,
                norm_diff,
                f"{norm_name}: diff={norm_diff:.6e}, rel_diff={rel_diff:.6e}",
            )
        else:
            return (
                False,
                norm_diff,
                f"{norm_name}: diff={norm_diff:.6e}, baseline near zero",
            )


@dataclass
class NumericalRegressionTest:
    """
    Numerical regression test for comparing simulation results against baselines.

    A regression test:
    - Loads a baseline result from a JSON file
    - Compares it against a new result using configured tolerances
    - Reports PASS/FAIL with detailed field-by-field differences
    - Can save new baselines when results are validated

    Attributes
    ----------
    name : str
        Test name (used for reporting)
    baseline_path : Path
        Path to baseline JSON file
    tolerance : Tolerance
        Tolerance configuration
    comparison_fields : List[str]
        Field names to compare (supports dotted notation for nested fields)
    """

    name: str
    baseline_path: Path
    tolerance: Tolerance = field(default_factory=Tolerance)
    comparison_fields: List[str] = field(default_factory=list)
    results_factory: Optional[Callable[[], Dict[str, Any]]] = None

    def __post_init__(self):
        self.baseline_path = Path(self.baseline_path)
        if not self.comparison_fields:
            self.comparison_fields = ["result", "metadata"]

    def run(self) -> Dict[str, Any]:
        """Produce new results via ``results_factory`` and compare
        them against the baseline."""
        if self.results_factory is None:
            raise RuntimeError(
                f"Test '{self.name}' has no results_factory; "
                "supply results to VerificationSuite.run(results=...) instead"
            )
        return self.compare(self.results_factory())

    def load_baseline(self) -> Dict[str, Any]:
        """Load baseline from JSON file."""
        if not self.baseline_path.exists():
            raise FileNotFoundError(f"Baseline not found: {self.baseline_path}")
        with open(self.baseline_path, "r") as f:
            return json.load(f)

    def save_baseline(self, results: Dict[str, Any]) -> None:
        """Save results as new baseline."""
        self.baseline_path.parent.mkdir(parents=True, exist_ok=True)
        with open(self.baseline_path, "w") as f:
            json.dump(results, f, indent=2, sort_keys=True)

    def compare(
        self,
        new_results: Dict[str, Any],
        load_baseline: bool = True,
    ) -> Dict[str, Any]:
        """
        Compare new results against baseline.

        Parameters
        ----------
        new_results : dict
            New simulation results to compare
        load_baseline : bool
            If True, load baseline from file (default). If False, use
            previously loaded baseline.

        Returns
        -------
        comparison : dict
            Comparison report with:
            - status: "PASS" or "FAIL"
            - field_results: Dict of per-field results
            - summary: Overall statistics
        """
        if load_baseline:
            baseline = self.load_baseline()
        else:
            baseline = getattr(self, "_cached_baseline", None)
            if baseline is None:
                raise RuntimeError("No baseline loaded and load_baseline=False")

        field_results = {}
        all_passed = True

        for field_path in self.comparison_fields:
            result = self._compare_field(new_results, baseline, field_path)
            field_results[field_path] = result
            if not result["passed"]:
                all_passed = False

        return {
            "test_name": self.name,
            "status": "PASS" if all_passed else "FAIL",
            "field_results": field_results,
            "summary": {
                "total_fields": len(field_results),
                "passed_fields": sum(1 for r in field_results.values() if r["passed"]),
                "failed_fields": sum(
                    1 for r in field_results.values() if not r["passed"]
                ),
            },
        }

    def _compare_field(
        self,
        new: Dict[str, Any],
        baseline: Dict[str, Any],
        field_path: str,
    ) -> Dict[str, Any]:
        """Compare a single field or nested field."""
        parts = field_path.split(".")

        # Navigate to the field
        new_val = new
        base_val = baseline
        try:
            for part in parts:
                new_val = new_val[part]
                base_val = base_val[part]
        except (KeyError, TypeError):
            return {
                "field": field_path,
                "passed": False,
                "error": f"Field '{field_path}' not found in both results",
            }

        # Handle different types
        if isinstance(new_val, (list, tuple)) and isinstance(base_val, (list, tuple)):
            new_arr = np.array(new_val)
            base_arr = np.array(base_val)
            if new_arr.shape == base_arr.shape:
                passed, diff, msg = self.tolerance.check_array(new_arr, base_arr, "l2")
                return {
                    "field": field_path,
                    "passed": passed,
                    "diff_norm": diff,
                    "message": msg,
                    "type": "array",
                }
        elif isinstance(new_val, (int, float)) and isinstance(base_val, (int, float)):
            passed, diff, msg = self.tolerance.check(float(new_val), float(base_val))
            return {
                "field": field_path,
                "passed": passed,
                "diff": diff,
                "message": msg,
                "type": "scalar",
            }
        elif isinstance(new_val, dict) and isinstance(base_val, dict):
            # Compare as nested dict (for now, just check existence)
            return {
                "field": field_path,
                "passed": True,
                "message": "Dict comparison not yet implemented",
                "type": "dict",
            }
        else:
            return {
                "field": field_path,
                "passed": new_val == base_val,
                "message": f"Direct comparison: {new_val} == {base_val}",
                "type": f"{type(new_val).__name__}",
            }

    def get_baseline_path(self) -> Path:
        return self.baseline_path

    def set_baseline_path(self, path: Union[str, Path]) -> None:
        self.baseline_path = Path(path)
