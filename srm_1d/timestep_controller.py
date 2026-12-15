"""
timestep_controller.py - Timestep Controller with State Management
====================================================================

Issue: #2 - Adaptive timestep controller and verification suite
Author: Cline Agent (cline-srm-numerics)
"""

from __future__ import annotations
from copy import deepcopy
from dataclasses import dataclass
from typing import Any, Callable, Dict, List, Optional, Tuple

from .timestep_policy import TimestepPolicy, TimestepEvent, TimestepEventType


@dataclass
class ControllerConfig:
    enable_rollback: bool = False
    enable_event_logging: bool = True
    max_checkpoints: int = 10


class TimestepController:
    def __init__(self, policy: TimestepPolicy, config: Optional[ControllerConfig] = None):
        self.policy = policy
        self.config = config or ControllerConfig()
        self._event_handlers = {}
        self._event_log = []
        self._checkpoints = []
        self._current_checkpoint = -1
    
    def unregister_handler(self, event_type: TimestepEventType, handler: Callable[[TimestepEvent], None]) -> None:
        if event_type in self._event_handlers:
            try:
                self._event_handlers[event_type].remove(handler)
            except ValueError:
                pass

    def compute_next_dt(self, state: Dict[str, Any], t: float, step: int) -> Tuple[float, Dict[str, Any]]:
        return self.policy.compute_dt(state, t, step)

    def try_step(
        self,
        state: Dict[str, Any],
        dt: float,
        t: float,
        step: int,
        step_function: Callable[[Dict[str, Any], float], Dict[str, Any]],
    ) -> Tuple[bool, Dict[str, Any], List[TimestepEvent]]:
        checkpoint_id = None
        if self.config.enable_rollback:
            checkpoint_id = self.save_state(state)
        new_state = step_function(state, dt)
        accepted, reason = self.policy.should_accept(new_state, dt, t, step)
        events = self.policy.on_accept(t, step, dt) if accepted else self.policy.on_reject(t, step, dt, reason)
        if not accepted and checkpoint_id is not None:
            new_state = self.restore_state(checkpoint_id)
            self._n_rollbacks += 1
        for event in events:
            self._emit_event(event)
        self._n_steps += 1
        return accepted, new_state, events

    def save_state(self, state: Dict[str, Any]) -> int:
        checkpoint = deepcopy(state)
        self._checkpoints.append(checkpoint)
        self._current_checkpoint = len(self._checkpoints) - 1
        while len(self._checkpoints) > self.config.max_checkpoints:
            self._checkpoints.pop(0)
            self._current_checkpoint -= 1
        return self._current_checkpoint

    def restore_state(self, checkpoint_id: Optional[int] = None) -> Dict[str, Any]:
        if checkpoint_id is None:
            checkpoint_id = self._current_checkpoint
        if checkpoint_id < 0 or checkpoint_id >= len(self._checkpoints):
            raise ValueError(f"Invalid checkpoint_id: {checkpoint_id}")
        return deepcopy(self._checkpoints[checkpoint_id])

    def clear_checkpoints(self) -> None:
        self._checkpoints.clear()
        self._current_checkpoint = -1

    def _emit_event(self, event: TimestepEvent) -> None:
        self._total_event_count += 1
        if self.config.enable_event_logging:
            self._event_log.append(event)
        if event.event_type in self._event_handlers:
            for handler in self._event_handlers[event.event_type]:
                handler(event)

    def emit_custom_event(self, event: TimestepEvent) -> None:
        self._emit_event(event)

    def get_audit_log(self) -> List[Dict[str, Any]]:
        return [e.to_dict() for e in self._event_log]

    def get_diagnostics(self) -> Dict[str, Any]:
        return {
            "n_steps": self._n_steps,
            "n_rollbacks": self._n_rollbacks,
            "total_events": self._total_event_count,
            "checkpoints": len(self._checkpoints),
            "policy_diagnostics": self.policy.get_diagnostics(),
        }

    def reset(self) -> None:
        self._event_log.clear()
        self._checkpoints.clear()
        self._current_checkpoint = -1
        self._n_steps = 0
        self._n_rollbacks = 0
        self._total_event_count = 0
        self.policy.reset()

        self._n_steps = 0
        self._n_rollbacks = 0
        self._total_event_count = 0

    def register_handler(self, event_type: TimestepEventType, handler: Callable[[TimestepEvent], None]) -> None:
        if event_type not in self._event_handlers:
            self._event_handlers[event_type] = []
        self._event_handlers[event_type].append(handler)
