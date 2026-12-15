"""
timestep_policy.py - Timestep Policy Abstraction for Adaptive Stepping
==========================================================================

Core abstraction for timestep policies.

Issue: #2 - Adaptive timestep controller and verification suite
Author: Cline Agent (cline-srm-numerics)
"""

from __future__ import annotations
from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Dict, List, Tuple


class TimestepEventType(Enum):
    """Event types for timestep policy state changes."""
    TIMESTEP_ACCEPTED = "timestep_accepted"
    TIMESTEP_REJECTED = "timestep_rejected"
    DT_ADJUSTED = "dt_adjusted"
    GEOMETRY_UPDATED = "geometry_updated"
    SNAPSHOT_DUE = "snapshot_due"


@dataclass
class TimestepEvent:
    """Immutable record of a timestep-related event."""
    event_type: TimestepEventType
    time: float
    step: int
    dt_proposed: float
    dt_actual: float
    reason: str = ""
    metadata: Dict[str, Any] = field(default_factory=dict)
    
    def to_dict(self) -> Dict[str, Any]:
        return {
            "event_type": self.event_type.value,
            "time": self.time,
            "step": self.step,
            "dt_proposed": self.dt_proposed,
            "dt_actual": self.dt_actual,
            "reason": self.reason,
            "metadata": self.metadata.copy(),
        }
    
    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "TimestepEvent":
        return cls(
            event_type=TimestepEventType(data["event_type"]),
            time=data["time"],
            step=data["step"],
            dt_proposed=data["dt_proposed"],
            dt_actual=data["dt_actual"],
            reason=data.get("reason", ""),
            metadata=data.get("metadata", {}),
        )


class TimestepPolicy(ABC):
    """Abstract base class for timestep policies."""
    POLICY_VERSION: str = "1.0.0"
    
    @abstractmethod
    def __init__(self, **kwargs):
        pass
    
    @abstractmethod
    def compute_dt(self, state: Dict[str, Any], t: float, step: int) -> Tuple[float, Dict[str, Any]]:
        pass
    
    @abstractmethod
    def should_accept(self, state_after_trial: Dict[str, Any], dt_used: float, t: float, step: int) -> Tuple[bool, str]:
        pass
    
    @abstractmethod
    def on_accept(self, t: float, step: int, dt: float) -> List[TimestepEvent]:
        pass
    
    @abstractmethod
    def on_reject(self, t: float, step: int, dt: float, reason: str) -> List[TimestepEvent]:
        pass
    
    @abstractmethod
    def get_diagnostics(self) -> Dict[str, Any]:
        pass
    
    @abstractmethod
    def reset(self) -> None:
        pass
    
    def to_dict(self) -> Dict[str, Any]:
        return {
            "policy_class": self.__class__.__name__,
            "policy_version": self.POLICY_VERSION,
            "config": self._get_config(),
        }
    
    @abstractmethod
    def _get_config(self) -> Dict[str, Any]:
        pass


def create_policy(policy_type: str = "fixed", **kwargs):
    """Factory function to create a timestep policy."""
    from .fixed_policy import FixedPolicy
    from .adaptive_policy import AdaptivePolicy
    policy_classes = {"fixed": FixedPolicy, "adaptive": AdaptivePolicy}
    if policy_type not in policy_classes:
        raise ValueError(f"Unknown policy type: {policy_type}. Available: {list(policy_classes.keys())}")
    return policy_classes[policy_type](**kwargs)


DEFAULT_POLICY = None


def get_default_policy():
    """Return the default FixedPolicy singleton."""
    global DEFAULT_POLICY
    if DEFAULT_POLICY is None:
        from .fixed_policy import FixedPolicy
        DEFAULT_POLICY = FixedPolicy()
    return DEFAULT_POLICY
