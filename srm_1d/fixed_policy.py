"""
fixed_policy.py - Fixed Timestep Policy (classic solver behaviour)

Issue: #2 - Adaptive timestep controller and verification suite
Author: Cline Agent (cline-srm-numerics)

Reproduces the classic explicit timestep selection exactly: the
wavespeed CFL step clamped by ``dt_max``, further capped by the
source-aware energy-injection limit. Formulas mirror
``solver.compute_dt_cfl`` / ``solver.compute_dt_source_cap`` (kept
here in plain NumPy so the policy layer stays import-light and
scheduler-independent).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List, Tuple

import numpy as np

from .timestep_policy import TimestepEvent, TimestepEventType, TimestepPolicy


@dataclass
class FixedPolicyConfig:
    cfl_target: float = 0.3
    dt_max: float = 0.002
    source_cfl_factor: float = 0.05
    dt_floor: float = 1e-12
    geometry_update_interval: int = 1
    snapshot_interval: float = 0.2


class FixedPolicy(TimestepPolicy):
    """Classic fixed-policy timestep selection.

    Every proposed step is accepted (``should_accept`` always
    returns True); the policy only *sizes* dt via the CFL and
    source caps. ``compute_dt`` counts as an acceptance for
    diagnostics (the fixed policy accepts by construction), as
    does an explicit ``on_accept`` call.
    """

    POLICY_VERSION = "1.0.0"

    def __init__(
        self,
        cfl_target: float = 0.3,
        dt_max: float = 0.002,
        source_cfl_factor: float = 0.05,
        dt_floor: float = 1e-12,
        geometry_update_interval: int = 1,
        snapshot_interval: float = 0.2,
    ):
        self.config = FixedPolicyConfig(
            cfl_target=cfl_target,
            dt_max=dt_max,
            source_cfl_factor=source_cfl_factor,
            dt_floor=dt_floor,
            geometry_update_interval=geometry_update_interval,
            snapshot_interval=snapshot_interval,
        )
        self._n_accepts = 0
        self._n_rejects = 0
        self._last_dt = None

    def compute_dt(self, state: Dict[str, Any], t: float, step: int) -> Tuple[float, Dict[str, Any]]:
        u = np.asarray(state["u"], dtype=float)
        a_sound = float(state["a_sound"])
        dx = float(state["dx"])

        # Wavespeed CFL (mirrors solver.compute_dt_cfl).
        max_wave_speed = a_sound
        if u.size:
            max_wave_speed = max(max_wave_speed, float(np.max(np.abs(u))) + a_sound)
        dt_cfl = self.config.cfl_target * dx / max_wave_speed

        dt = dt_cfl
        dt_max_limited = False
        if dt > self.config.dt_max:
            dt = self.config.dt_max
            dt_max_limited = True

        diagnostics: Dict[str, Any] = {
            "dt_cfl": dt_cfl,
            "dt_max_limited": dt_max_limited,
            "source_limited": False,
        }

        # Source-aware cap (mirrors solver.compute_dt_source_cap):
        # limit dt so per-step energy injection cannot raise a
        # cell's gas temperature by more than
        # source_cfl_factor * (T_flame - T_ambient).
        source_keys = ("rho", "A_port", "thermal_source", "mass_source",
                       "Cp_arr", "T_flame", "T_ambient")
        if all(key in state for key in source_keys):
            dt_source_cap = self._compute_source_cap(state)
            diagnostics["dt_source_cap"] = dt_source_cap
            if dt_source_cap < dt:
                dt = dt_source_cap
                diagnostics["source_limited"] = True

        dt = max(float(dt), self.config.dt_floor)
        self._last_dt = dt
        self._n_accepts += 1
        return float(dt), diagnostics

    def _compute_source_cap(self, state: Dict[str, Any]) -> float:
        d_t_max = self.config.source_cfl_factor * (float(state["T_flame"]) - float(state["T_ambient"]))
        if d_t_max <= 0.0:
            return 1.0e10
        rho = np.asarray(state["rho"], dtype=float)
        a_port = np.asarray(state["A_port"], dtype=float)
        thermal = np.asarray(state["thermal_source"], dtype=float)
        mass = np.asarray(state["mass_source"], dtype=float)
        cp = np.asarray(state["Cp_arr"], dtype=float)
        dt_min = 1.0e10
        for i in range(rho.size):
            if abs(thermal[i]) > 0.0 and mass[i] > 0.0:
                dt_i = d_t_max * rho[i] * a_port[i] * cp[i] / abs(thermal[i])
                if dt_i < dt_min:
                    dt_min = dt_i
        if dt_min < self.config.dt_floor:
            dt_min = self.config.dt_floor
        return float(dt_min)

    def should_accept(self, state_after_trial: Dict[str, Any], dt_used: float, t: float, step: int) -> Tuple[bool, str]:
        return True, "FixedPolicy always accepts (classic fixed stepping)"

    def on_accept(self, t: float, step: int, dt: float) -> List[TimestepEvent]:
        self._n_accepts += 1
        self._last_dt = dt
        return [TimestepEvent(
            event_type=TimestepEventType.TIMESTEP_ACCEPTED,
            time=t, step=step, dt_proposed=dt, dt_actual=dt,
            reason="FixedPolicy acceptance",
        )]

    def on_reject(self, t: float, step: int, dt: float, reason: str) -> List[TimestepEvent]:
        self._n_rejects += 1
        return [TimestepEvent(
            event_type=TimestepEventType.TIMESTEP_REJECTED,
            time=t, step=step, dt_proposed=dt, dt_actual=0.0,
            reason=reason,
        )]

    def get_diagnostics(self) -> Dict[str, Any]:
        return {
            "policy_type": "FixedPolicy",
            "n_accepts": self._n_accepts,
            "n_rejects": self._n_rejects,
            "last_dt": self._last_dt,
            "config": self._get_config(),
        }

    def reset(self) -> None:
        self._n_accepts = 0
        self._n_rejects = 0
        self._last_dt = None

    def _get_config(self) -> Dict[str, Any]:
        return {
            "cfl_target": self.config.cfl_target,
            "dt_max": self.config.dt_max,
            "source_cfl_factor": self.config.source_cfl_factor,
            "dt_floor": self.config.dt_floor,
            "geometry_update_interval": self.config.geometry_update_interval,
            "snapshot_interval": self.config.snapshot_interval,
        }
