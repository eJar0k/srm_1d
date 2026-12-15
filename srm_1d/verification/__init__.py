"""
verification package - Numerical Verification Suite
===================================================

Issue: #2 - Adaptive timestep controller and verification suite
Author: Cline Agent (cline-srm-numerics)
"""

from .regression import NumericalRegressionTest, Tolerance
from .suite import VerificationSuite

__all__ = ["NumericalRegressionTest", "Tolerance", "VerificationSuite"]
