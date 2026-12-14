"""Regression tests for Issue #42: adaptive simulation termination.

Covers:
1. Physics-based initial duration estimation (short vs long motors, safety clamping)
2. Short-duration motor completing without unnecessary computation or warnings
3. Long-duration / multi-extension simulation without silent truncation
4. Bit-for-bit continuity across automatic horizon & buffer extensions
5. Termination classification: normal burnout, pressure tail-off, numerical
   failure, nonconvergent/stalled, manual time-limit, and safety/capacity limits
6. Explicit UserWarning when returned results are incomplete
7. Parameter validation for t_max, t_max_safety, extension_factor, max_extensions
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest

from srm_1d import (
    TERMINATION_CATEGORIES,
    TERMINATION_NAMES,
    estimate_simulation_duration,
    run_simulation,
)
from srm_1d.grain_geometry import build_snapped_geometry
from srm_1d.igniter_plenum import PyrogenChamber
from srm_1d.nozzle import Nozzle
from srm_1d.propellant import Propellant, PropellantTab, Pyrogen
from srm_1d.run_artifacts import verify_run_health
from tests._motor_fixtures import hasegawa_propellant_1


def _make_motor(
    *,
    D_bore=0.030,
    web=0.0018,
    length=0.120,
    D_throat=0.008,
    target_cells=10,
    burn_a=None,
    inhibit_ends=True,
):
    D_outer = D_bore + 2.0 * web
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        geo = build_snapped_geometry(
            [{
                "D_bore_fwd": D_bore,
                "D_bore_aft": D_bore,
                "length": length,
                "inhibit_fwd": inhibit_ends,
                "inhibit_aft": inhibit_ends,
            }],
            D_outer=D_outer,
            target_propellant_cells=target_cells,
        )
    prop = hasegawa_propellant_1()
    prop.radiation_emissivity = 0.0
    if burn_a is not None:
        t0 = prop.tabs[0]
        prop.tabs = [
            PropellantTab(
                t0.min_pressure, t0.max_pressure, burn_a, t0.n,
                t0.gamma, t0.T_flame, t0.molecular_weight,
            )
        ]
    nozzle = Nozzle(D_throat=D_throat, D_exit=2.0 * D_throat, efficiency=0.95)
    pyro = Pyrogen(
        name="adaptive-test-pyro",
        a=3.0e-5,
        n=0.5,
        rho=1700.0,
        T_flame=2800.0,
        M=0.030,
        gamma=1.25,
        impetus_W=5000.0,
        heat_flux_cal_cm2_s=69.4,
        gas_mass_fraction=0.9,
    )
    chamber = PyrogenChamber(
        pyrogen=pyro,
        m_pyrogen_initial=0.001,
        A_burn_initial=3.0e-4,
        A_throat=1.5e-5,
        V_plenum=2.0e-6,
        burn_law="end_burning",
    )
    return geo, prop, nozzle, chamber


def test_estimate_simulation_duration_scales_with_web_and_burn_rate():
    geo_short, prop_short, noz_short, ch_short = _make_motor(web=0.002)
    geo_long, prop_long, noz_long, ch_long = _make_motor(
        D_bore=0.040, web=0.080, length=0.600, D_throat=0.025, burn_a=2.0e-5
    )

    t_short = estimate_simulation_duration(geo_short, prop_short, noz_short, ch_short)
    t_long = estimate_simulation_duration(geo_long, prop_long, noz_long, ch_long)

    assert 0.2 <= t_short < 2.0
    # Large thick-web slow motor exceeds the legacy static 10 s limit
    assert t_long > 15.0
    assert t_long <= 600.0

    # Respects configurable t_max_safety ceiling
    t_clamped = estimate_simulation_duration(
        geo_long, prop_long, noz_long, ch_long, t_max_safety=12.0
    )
    assert t_clamped == pytest.approx(12.0)


def test_short_motor_completes_adaptively_without_extensions_or_warning():
    geo, prop, nozzle, chamber = _make_motor(web=0.0016)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", UserWarning)
        res = run_simulation(
            geo, prop, nozzle, chamber,
            T_ignition=350.0,
            P_cutoff=0.2e6,
            cfl_target=0.3,
            dt_max=1.0e-4,
            burn_update_interval=4,
            geometry_update_interval=4,
            snapshot_interval=0.05,
            verbose=False,
        )

    incomplete_warnings = [w for w in caught if "incomplete" in str(w.message).lower()]
    assert not incomplete_warnings

    s = res["summary"]
    assert s["duration_mode"] == "adaptive"
    assert s["is_complete"] is True
    assert s["incomplete_reason"] is None
    assert s["termination_code"] in (1, 2)
    assert s["termination_category"] in ("normal_burnout", "pressure_tailoff")
    assert s["extension_count"] == 0
    assert s["t_burn"] < s["t_horizon_initial"]
    assert s["t_horizon_initial"] < 2.0
    assert verify_run_health(res, min_t_burn_s=0.05) is True



def test_automatic_extension_is_bit_for_bit_continuous_with_single_shot():
    """Forced multi-extension run must match an uninterrupted single-shot run
    bit-for-bit across time, P_head, massflow, and snapshots (zero discontinuity).
    """
    geo_a, prop_a, noz_a, ch_a = _make_motor(web=0.0016)
    geo_b, prop_b, noz_b, ch_b = _make_motor(web=0.0016)

    common = dict(
        T_ignition=350.0,
        P_cutoff=0.2e6,
        cfl_target=0.3,
        dt_max=1.0e-4,
        burn_update_interval=4,
        geometry_update_interval=4,
        snapshot_interval=0.04,
        verbose=False,
    )

    # Single-shot run with ample manual horizon
    res_single = run_simulation(geo_a, prop_a, noz_a, ch_a, t_max=2.0, **common)

    # Multi-extension run starting from a deliberately small 0.02 s horizon
    res_ext = run_simulation(
        geo_b, prop_b, noz_b, ch_b,
        t_max=0.02, auto_extend=True, extension_factor=2.0, max_extensions=8,
        **common,
    )

    assert res_single["summary"]["is_complete"] is True
    assert res_ext["summary"]["is_complete"] is True
    assert res_ext["summary"]["extension_count"] >= 2
    assert len(res_ext["summary"]["extension_times"]) == res_ext["summary"]["extension_count"]
    assert res_ext["summary"]["t_horizon_final"] > res_ext["summary"]["t_horizon_initial"]

    # Bit-for-bit continuity across every extension boundary
    for key in ("time", "P_head", "P_exit", "massflow", "dt", "P_ig", "mdot_ig"):
        np.testing.assert_array_equal(res_ext[key], res_single[key])
    assert len(res_ext["snapshots"]) == len(res_single["snapshots"])
    for sa, sb in zip(res_ext["snapshots"], res_single["snapshots"]):
        assert sa["t"] == sb["t"]
        for field in ("P", "u", "T", "D_port", "regress", "rho"):
            np.testing.assert_array_equal(sa[field], sb[field])
    for skey in ("steps", "termination_code", "P_peak", "t_peak", "mass_produced", "mass_nozzle"):
        assert res_ext["summary"][skey] == res_single["summary"][skey]


def test_long_burn_extends_past_initial_window_without_silent_truncation():
    """A slower-burning motor whose burn exceeds an underestimated initial
    window extends automatically to physical completion instead of truncating.
    """
    geo, prop, nozzle, chamber = _make_motor(web=0.0020, burn_a=3.5e-5)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", UserWarning)
        res = run_simulation(
            geo, prop, nozzle, chamber,
            T_ignition=350.0,
            P_cutoff=0.25e6,
            cfl_target=0.3,
            dt_max=1.5e-4,
            burn_update_interval=4,
            geometry_update_interval=4,
            snapshot_interval=0.05,
            t_max=0.08,
            auto_extend=True,
            extension_factor=2.0,
            max_extensions=8,
            verbose=False,
        )

    assert not [w for w in caught if "incomplete" in str(w.message).lower()]
    s = res["summary"]
    assert s["is_complete"] is True
    assert s["termination_code"] in (1, 2)
    assert s["extension_count"] >= 1
    assert s["t_burn"] > 0.08


def test_manual_t_max_override_truncates_and_warns_incomplete():
    """Explicit manual t_max disables auto-extension and warns when incomplete."""
    geo, prop, nozzle, chamber = _make_motor(web=0.0020)
    with pytest.warns(UserWarning, match="incomplete"):
        res = run_simulation(
            geo, prop, nozzle, chamber,
            T_ignition=350.0,
            t_max=0.005,
            P_cutoff=0.2e6,
            cfl_target=0.3,
            dt_max=5.0e-5,
            burn_update_interval=2,
            snapshot_interval=0.002,
            verbose=False,
        )

    s = res["summary"]
    assert s["duration_mode"] == "manual"
    assert s["termination_code"] == 0
    assert s["termination"] == "t_max reached"
    assert s["termination_category"] == "time_limit"
    assert s["is_complete"] is False
    assert s["extension_count"] == 0
    assert "manual time limit" in s["incomplete_reason"]


def test_adaptive_safety_limit_caps_extensions_and_warns_incomplete():
    """Configurable t_max_safety stops adaptive extensions and warns clearly."""
    geo, prop, nozzle, chamber = _make_motor(web=0.010)
    with pytest.warns(UserWarning, match="incomplete"):
        res = run_simulation(
            geo, prop, nozzle, chamber,
            T_ignition=350.0,
            t_max=0.003,
            t_max_safety=0.008,
            auto_extend=True,
            extension_factor=2.0,
            max_extensions=5,
            P_cutoff=0.2e6,
            cfl_target=0.3,
            dt_max=5.0e-5,
            burn_update_interval=2,
            snapshot_interval=0.002,
            verbose=False,
        )

    s = res["summary"]
    assert s["duration_mode"] == "adaptive"
    assert s["termination_code"] == 0
    assert s["termination_category"] == "time_limit"
    assert s["is_complete"] is False
    assert s["extension_count"] >= 1
    assert s["t_horizon_final"] == pytest.approx(0.008)
    assert s["t_burn"] <= 0.008 + 1e-4
    assert "safety limit" in s["incomplete_reason"]


def test_history_capacity_truncation_warns_and_classifies_capacity_limit():
    geo, prop, nozzle, chamber = _make_motor(web=0.002)
    with pytest.warns(UserWarning, match="incomplete"):
        res = run_simulation(
            geo, prop, nozzle, chamber,
            T_ignition=350.0,
            t_max=0.5,
            history_capacity=20,
            P_cutoff=0.2e6,
            cfl_target=0.3,
            dt_max=2.0e-5,
            burn_update_interval=1,
            snapshot_interval=0.1,
            verbose=False,
        )

    s = res["summary"]
    assert s["termination_code"] == 3
    assert s["termination_category"] == "capacity_limit"
    assert s["is_complete"] is False
    assert s["steps"] == 20


def test_numerical_collapse_classifies_numerical_failure_and_warns():
    geo, prop, nozzle, chamber = _make_motor(web=0.002)
    with pytest.warns(UserWarning, match="incomplete"):
        res = run_simulation(
            geo, prop, nozzle, chamber,
            T_ignition=850.0,
            t_max=0.001,
            P_cutoff=1.0,
            dt_max=5.0e-10,
            burn_update_interval=1,
            snapshot_interval=0.001,
            cfl_target=0.5,
            verbose=False,
        )

    s = res["summary"]
    assert s["termination_code"] == 4
    assert s["termination_category"] == "numerical_failure"
    assert s["is_complete"] is False
    assert verify_run_health(res) is False


def test_nonconvergent_failed_ignition_terminates_gracefully_in_adaptive_mode():
    """Unignitable motor (very high T_ignition) must terminate gracefully as
    stalled/nonconvergent (code 6) instead of extending to t_max_safety.
    """
    geo, prop, nozzle, chamber = _make_motor(web=0.004)
    with pytest.warns(UserWarning, match="incomplete"):
        res = run_simulation(
            geo, prop, nozzle, chamber,
            T_ignition=9000.0,
            t_max=None,
            t_max_safety=60.0,
            P_cutoff=0.2e6,
            cfl_target=0.3,
            dt_max=1.0e-4,
            burn_update_interval=4,
            snapshot_interval=0.05,
            verbose=False,
        )

    s = res["summary"]
    assert s["termination_code"] == 6
    assert s["termination"] == "stalled / nonconvergent"
    assert s["termination_category"] == "nonconvergent"
    assert s["is_complete"] is False
    assert s["t_burn"] < 1.0  # stopped gracefully long before 60 s safety limit
    assert verify_run_health(res) is False


def test_adaptive_termination_parameter_validation_and_constants():
    assert set(TERMINATION_NAMES.keys()) == set(TERMINATION_CATEGORIES.keys()) == {
        0, 1, 2, 3, 4, 5, 6
    }
    geo, prop, nozzle, chamber = _make_motor(web=0.002)
    with pytest.raises(ValueError, match="t_max_safety"):
        run_simulation(geo, prop, nozzle, chamber, t_max_safety=0.0, verbose=False)
    with pytest.raises(ValueError, match="t_max must not exceed t_max_safety"):
        run_simulation(geo, prop, nozzle, chamber, t_max=5.0, t_max_safety=2.0, verbose=False)
    with pytest.raises(ValueError, match="extension_factor"):
        run_simulation(geo, prop, nozzle, chamber, extension_factor=1.0, verbose=False)
    with pytest.raises(ValueError, match="max_extensions"):
        run_simulation(geo, prop, nozzle, chamber, max_extensions=-1, verbose=False)


def test_distinguishes_normal_burnout_and_pressure_tailoff():
    """Low P_cutoff completes via normal_burnout (code 1); higher P_cutoff
    completes via pressure_tailoff (code 2). Both are complete runs.
    """
    geo1, prop1, noz1, ch1 = _make_motor(web=0.0014)
    res_burnout = run_simulation(
        geo1, prop1, noz1, ch1,
        T_ignition=350.0, P_cutoff=1.0,
        cfl_target=0.3, dt_max=1.0e-4,
        burn_update_interval=4, geometry_update_interval=4,
        snapshot_interval=0.05, verbose=False,
    )
    assert res_burnout["summary"]["termination_code"] == 1
    assert res_burnout["summary"]["termination_category"] == "normal_burnout"
    assert res_burnout["summary"]["is_complete"] is True

    geo2, prop2, noz2, ch2 = _make_motor(web=0.0014)
    res_tailoff = run_simulation(
        geo2, prop2, noz2, ch2,
        T_ignition=350.0, P_cutoff=1.5e6,
        cfl_target=0.3, dt_max=1.0e-4,
        burn_update_interval=4, geometry_update_interval=4,
        snapshot_interval=0.05, verbose=False,
    )
    assert res_tailoff["summary"]["termination_code"] == 2
    assert res_tailoff["summary"]["termination_category"] == "pressure_tailoff"
    assert res_tailoff["summary"]["is_complete"] is True



