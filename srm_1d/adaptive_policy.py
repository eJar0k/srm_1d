"""
adaptive_policy.py - Adaptive Timestep Policy
"""
from __future__ import annotations
from dataclasses import dataclass
from typing import Any, Dict, List, Tuple
import numpy as np
from .fixed_policy import FixedPolicy
from .timestep_policy import TimestepEvent, TimestepEventType, TimestepPolicy


@dataclass
class AdaptivePolicyConfig:
    cfl_target: float = 0.3
    dt_max: float = 0.002
    source_cfl_factor: float = 0.05
    dt_floor: float = 1e-12
    error_tolerance: float = 0.01
    min_dt_factor: float = 0.5
    max_dt_factor: float = 1.5
    max_rejects_per_step: int = 5
    safety_factor: float = 0.9
    error_method: str = "density_residual"


class AdaptivePolicy(TimestepPolicy):
    POLICY_VERSION = "1.0.0"
    
    def __init__(
        self,
        cfl_target: float = 0.3,
        dt_max: float = 0.002,
        source_cfl_factor: float = 0.05,
        dt_floor: float = 1e-12,
        error_tolerance: float = 0.01,
        min_dt_factor: float = 0.5,
        max_dt_factor: float = 1.5,
        max_rejects_per_step: int = 5,
        safety_factor: float = 0.9,
        error_method: str = "density_residual",
    ):
        self.config = AdaptivePolicyConfig(
            cfl_target=cfl_target, dt_max=dt_max,
            source_cfl_factor=source_cfl_factor, dt_floor=dt_floor,
            error_tolerance=error_tolerance, min_dt_factor=min_dt_factor,
            max_dt_factor=max_dt_factor, max_rejects_per_step=max_rejects_per_step,
            safety_factor=safety_factor, error_method=error_method,
        )
        self._fixed_policy = FixedPolicy(
            cfl_target=cfl_target, dt_max=dt_max,
            source_cfl_factor=source_cfl_factor, dt_floor=dt_floor,
        )
        self._n_accepts = 0
        self._n_rejects = 0
        self._last_dt = None
        self._last_error = None
        self._consecutive_rejects = 0
        self._total_trials = 0
        self._limiters_hit = {"error": 0}

    def compute_dt(self, state: Dict[str, Any], t: float, step: int) -> Tuple[float, Dict[str, Any]]:
        dt, diagnostics = self._fixed_policy.compute_dt(state, t, step)
        if self._last_error is not None:
            error_ratio = self._last_error / self.config.error_tolerance
            if error_ratio > 1.0:
                factor = max(self.config.min_dt_factor, self.config.safety_factor / error_ratio)
            else:
                factor = min(self.config.max_dt_factor, self.config.safety_factor / max(error_ratio, 0.1))
            dt = max(self.config.dt_floor, min(dt * factor, self.config.dt_max))
            diagnostics["adaptive_factor"] = factor
        self._last_dt = dt
        return dt, diagnostics

    def should_accept(self, state_after_trial: Dict[str, Any], dt_used: float, t: float, step: int) -> Tuple[bool, str]:
        self._total_trials += 1
        if self._consecutive_rejects >= self.config.max_rejects_per_step:
            self._limiters_hit["error"] += 1
            return False, "Max consecutive rejections"
        error = self._estimate_error(state_after_trial, dt_used)
        self._last_error = error
        if error <= self.config.error_tolerance:
            self._n_accepts += 1
            self._consecutive_rejects = 0
            return True, "Error below tolerance"
        else:
            self._n_rejects += 1
            self._consecutive_rejects += 1
            return False, "Error above tolerance"

    def _estimate_error(self, state: Dict[str, Any], dt_used: float) -> float:
        if "rho" in state and "rho_prev" in state:
            rho = np.array(state["rho"])
            rho_prev = np.array(state["rho_prev"])
            residual = float(np.sum(np.abs(rho - rho_prev)))
            norm = float(np.sum(np.abs(rho_prev))) + 1e-16
            return residual / norm if norm > 0 else 0.0
        return 0.0

    def on_accept(self, t: float, step: int, dt: float) -> List[TimestepEvent]:
        self._consecutive_rejects = 0
        return [TimestepEvent(
            event_type=TimestepEventType.TIMESTEP_ACCEPTED,
            time=t, step=step, dt_proposed=dt, dt_actual=dt,
            reason="AdaptivePolicy acceptance",
        )]

    def on_reject(self, t: float, step: int, dt: float, reason: str) -> List[TimestepEvent]:
        return [TimestepEvent(
            event_type=TimestepEventType.TIMESTEP_REJECTED,
            time=t, step=step, dt_proposed=dt, dt_actual=0.0,
            reason=reason,
        )]

    def get_diagnostics(self) -> Dict[str, Any]:
        return {
            "policy_type": "AdaptivePolicy",
            "n_accepts": self._n_accepts,
            "n_rejects": self._n_rejects,
            "last_error": self._last_error,
            "config": self._get_config(),
        }

    def reset(self) -> None:
        self._n_accepts = 0
        self._n_rejects = 0
        self._consecutive_rejects = 0
        self._last_dt = None
        self._last_error = None
        self._total_trials = 0

    def _get_config(self) -> Dict[str, Any]:
        return {
            "cfl_target": self.config.cfl_target,
            "dt_max": self.config.dt_max,
            "error_tolerance": self.config.error_tolerance,
        }

