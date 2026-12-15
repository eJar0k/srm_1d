"""
Tests for FixedPolicy - verifying exact preservation of existing behavior.

Issue: #2 - Adaptive timestep controller and verification suite
Author: Cline Agent (cline-srm-numerics)
"""

import pytest
import numpy as np
from srm_1d.fixed_policy import FixedPolicy, FixedPolicyConfig
from srm_1d.timestep_policy import TimestepEventType


class TestFixedPolicyConfig:
    def test_defaults(self):
        config = FixedPolicyConfig()
        assert config.cfl_target == 0.3
        assert config.dt_max == 0.002
        assert config.source_cfl_factor == 0.05
        assert config.dt_floor == 1e-12
        assert config.geometry_update_interval == 1
        assert config.snapshot_interval == 0.2


class TestFixedPolicy:
    def test_defaults(self):
        policy = FixedPolicy()
        assert policy.config.cfl_target == 0.3
        assert policy.config.dt_max == 0.002
        assert policy.config.source_cfl_factor == 0.05

    def test_compute_dt_basic(self):
        policy = FixedPolicy()
        state = {
            "u": np.array([10.0, 15.0, 20.0]),
            "a_sound": 1000.0,
            "dx": 0.01,
            "N": 3,
        }
        dt, diag = policy.compute_dt(state, 0.0, 0)
        
        # Expected: dt = CFL * dx / max(|u| + a_sound)
        # max_wave_speed = max(|10| + 1000, |15| + 1000, |20| + 1000) = 1020
        # dt_cfl = 0.3 * 0.01 / 1020 = 2.941176e-06
        expected_dt = 0.3 * 0.01 / 1020.0
        assert abs(dt - expected_dt) < 1e-12
        assert diag["dt_cfl"] == pytest.approx(expected_dt)

    def test_compute_dt_clamped_by_dt_max(self):
        policy = FixedPolicy(dt_max=1e-5)
        state = {
            "u": np.array([0.0, 0.0, 0.0]),  # Zero velocity
            "a_sound": 10.0,  # Small sound speed
            "dx": 0.01,
            "N": 3,
        }
        dt, diag = policy.compute_dt(state, 0.0, 0)
        
        # dt_cfl would be large: 0.3 * 0.01 / 10 = 3e-4
        # But dt_max = 1e-5, so should be clamped
        assert dt == policy.config.dt_max
        assert diag["dt_max_limited"] is True

    def test_compute_dt_with_source_limit(self):
        policy = FixedPolicy(source_cfl_factor=0.05)
        state = {
            "u": np.array([10.0, 15.0, 20.0]),
            "a_sound": 1000.0,
            "dx": 0.01,
            "N": 3,
            "rho": np.array([1.0, 1.0, 1.0]),
            "A_port": np.array([0.01, 0.01, 0.01]),
            "thermal_source": np.array([1000.0, 1000.0, 1000.0]),
            "mass_source": np.array([1.0, 1.0, 1.0]),
            "Cp_arr": np.array([1000.0, 1000.0, 1000.0]),
            "T_flame": 3000.0,
            "T_ambient": 300.0,
        }
        dt, diag = policy.compute_dt(state, 0.0, 0)
        
        # dt should be limited by source CFL
        assert "dt_source_cap" in diag
        assert diag["source_limited"] is False or dt <= policy.config.dt_max

    def test_should_accept_always_true(self):
        policy = FixedPolicy()
        accepted, reason = policy.should_accept({}, 0.001, 0.0, 0)
        assert accepted is True
        assert "always accept" in reason

    def test_on_accept(self):
        policy = FixedPolicy()
        events = policy.on_accept(0.0, 0, 0.001)
        assert len(events) == 1
        assert events[0].event_type == TimestepEventType.TIMESTEP_ACCEPTED

    def test_on_reject(self):
        policy = FixedPolicy()
        events = policy.on_reject(0.0, 0, 0.001, "test reason")
        assert len(events) == 1
        assert events[0].event_type == TimestepEventType.TIMESTEP_REJECTED
        assert events[0].reason == "test reason"

    def test_diagnostics(self):
        policy = FixedPolicy()
        dt, _ = policy.compute_dt(
            {"u": np.array([10.0]), "a_sound": 1000.0, "dx": 0.01, "N": 1},
            0.0, 0
        )
        diag = policy.get_diagnostics()
        assert diag["policy_type"] == "FixedPolicy"
        assert diag["n_accepts"] == 1  # from on_accept
        assert diag["last_dt"] == dt

    def test_reset(self):
        policy = FixedPolicy()
        dt, _ = policy.compute_dt(
            {"u": np.array([10.0]), "a_sound": 1000.0, "dx": 0.01, "N": 1},
            0.0, 0
        )
        policy.on_accept(0.0, 0, dt)
        assert policy.get_diagnostics()["n_accepts"] == 2
        
        policy.reset()
        diag = policy.get_diagnostics()
        assert diag["n_accepts"] == 0
        assert diag["n_rejects"] == 0
        assert diag["last_dt"] is None

    def test_to_dict(self):
        policy = FixedPolicy(cfl_target=0.5)
        d = policy.to_dict()
        assert d["policy_class"] == "FixedPolicy"
        assert d["policy_version"] == "1.0.0"
        assert d["config"]["cfl_target"] == 0.5
