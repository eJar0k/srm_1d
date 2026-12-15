"""
Tests for timestep policy module.

Issue: #2 - Adaptive timestep controller and verification suite
Author: Cline Agent (cline-srm-numerics)
"""

import pytest
from srm_1d.timestep_policy import (
    TimestepPolicy,
    TimestepEvent,
    TimestepEventType,
    create_policy,
    get_default_policy,
)


class TestTimestepEventType:
    def test_values(self):
        assert TimestepEventType.TIMESTEP_ACCEPTED.value == "timestep_accepted"
        assert TimestepEventType.TIMESTEP_REJECTED.value == "timestep_rejected"
        assert TimestepEventType.DT_ADJUSTED.value == "dt_adjusted"


class TestTimestepEvent:
    def test_creation(self):
        event = TimestepEvent(
            event_type=TimestepEventType.TIMESTEP_ACCEPTED,
            time=0.0,
            step=0,
            dt_proposed=0.001,
            dt_actual=0.001,
            reason="Test",
        )
        assert event.time == 0.0
        assert event.step == 0
        assert event.dt_proposed == 0.001
        assert event.dt_actual == 0.001
        assert event.reason == "Test"

    def test_to_dict(self):
        event = TimestepEvent(
            event_type=TimestepEventType.TIMESTEP_ACCEPTED,
            time=0.0,
            step=0,
            dt_proposed=0.001,
            dt_actual=0.001,
        )
        d = event.to_dict()
        assert d["event_type"] == "timestep_accepted"
        assert d["time"] == 0.0
        assert d["dt_proposed"] == 0.001

    def test_from_dict(self):
        d = {
            "event_type": "timestep_accepted",
            "time": 1.0,
            "step": 10,
            "dt_proposed": 0.002,
            "dt_actual": 0.002,
            "reason": "Accepted",
        }
        event = TimestepEvent.from_dict(d)
        assert event.event_type == TimestepEventType.TIMESTEP_ACCEPTED
        assert event.time == 1.0
        assert event.step == 10


class TestCreatePolicy:
    def test_fixed_policy(self):
        policy = create_policy("fixed")
        assert policy.__class__.__name__ == "FixedPolicy"
        assert policy.POLICY_VERSION == "1.0.0"

    def test_adaptive_policy(self):
        policy = create_policy("adaptive")
        assert policy.__class__.__name__ == "AdaptivePolicy"

    def test_unknown_policy(self):
        with pytest.raises(ValueError):
            create_policy("unknown")


class TestGetDefaultPolicy:
    def test_singleton(self):
        p1 = get_default_policy()
        p2 = get_default_policy()
        assert p1 is p2

    def test_type(self):
        policy = get_default_policy()
        assert policy.__class__.__name__ == "FixedPolicy"
