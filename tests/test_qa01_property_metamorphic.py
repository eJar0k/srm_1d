"""QA-01 (#17): Fast deterministic property-based, metamorphic, and
conservation test suite for srm_1d.

Covers:
1. Seeded property engine, shrinking, and failure injection
2. Unit conversions (adapter nozzle/propellant, heat flux, Sutton volume, thermo)
3. Nonnegative geometric measures across regression states
4. Axial translation invariance (cell-aligned and sub-cell geometry)
5. Mass conservation (bore burnout, end-face partition of unity, pyrogen ODE,
   N-species mixture, and coupled short-window chamber mass balance)
6. Identical-geometry equivalence (BATES vs uniform Conical, bonded splits,
   multi-tab equivalence)
7. Mesh refinement convergence and bounded short-window solver deltas
8. Deterministic replay across igniter topologies and opt-in modes
9. Consistent error behavior across bounded invalid geometries & solver configs
10. Targeted regression fixtures

Contract documented in ``docs/qa01_property_test_contract.md``.
"""

from __future__ import annotations

import copy
import warnings

import numpy as np
import pytest

from srm_1d import run_simulation
from srm_1d.grain_geometry import (
    GrainSegment,
    MotorGeometry,
    advance_bore_regression,
    build_snapped_geometry,
    update_cell_geometry,
)
from srm_1d.igniter_plenum import (
    PyrogenChamber,
    initial_plenum_state,
    step_plenum,
    sutton_pyrogen_mass,
)
from srm_1d.nozzle import (
    Nozzle,
    compute_thrust_history,
    exit_pressure_from_expansion_ratio,
    ideal_thrust_coefficient,
)
from srm_1d.openmotor_adapter import (
    build_pyrogen_chamber,
    convert_geometry,
    convert_nozzle,
    convert_propellant,
)
from srm_1d.propellant import (
    GasSpecies,
    Propellant,
    PropellantTab,
    Pyrogen,
    R_UNIVERSAL,
    characteristic_velocity,
    create_gas_properties,
    critical_flow_function,
    density_from_ideal_gas,
    species_array,
    speed_of_sound,
)
from srm_1d.simulation import (
    CAL_CM2_S_TO_W_M2,
    _cal_cm2_s_to_w_m2,
    _compute_mixture_cell,
)
from tests._motor_fixtures import hasegawa_propellant_1
from tests._qa01_generators import (
    PropertyFailure,
    build_geo_from_spec,
    build_unsnapped_geo,
    check_property,
    evaluate_geometry_state,
    gen_invalid_axial_geometry_case,
    gen_invalid_pyrogen_chamber_case,
    gen_invalid_solver_config_case,
    gen_valid_axial_geometry_spec,
    gen_valid_propellant,
    gen_valid_pyrogen_chamber,
    gen_valid_ric_nozzle,
    gen_valid_ric_propellant,
    gen_valid_unsnapped_geometry_spec,
    make_fast_valid_sim_case,
    shrink_axial_geometry_spec,
    shrink_flat_dict,
    shrink_unsnapped_geometry_spec,
)



def _suppress_snap_warning():
    """Context manager silencing expected integer-snapping length warnings."""
    return warnings.catch_warnings()


# =====================================================================
# 1. Property engine: seed preservation, shrinking, and failure injection
# =====================================================================

class TestPropertyEngineAndFailureInjection:
    """Verify the property harness preserves seeds, shrinks failing examples,
    and genuinely detects injected defects across every invariant class.
    """

    def test_seed_reproducibility_and_shrinking_on_injected_geometry_fault(self):
        def gen(rng):
            return gen_valid_axial_geometry_spec(
                rng, min_segments=3, max_segments=4, allow_conical=True
            )

        def faulty_predicate(spec):
            with _suppress_snap_warning():
                warnings.simplefilter("ignore", UserWarning)
                geo = build_geo_from_spec(spec)
            assert geo.total_propellant_volume() < 0.0, "injected volume violation"

        with pytest.raises(PropertyFailure) as exc1:
            check_property(
                name="injected_geo_fault",
                generator=gen,
                predicate=faulty_predicate,
                shrinker=shrink_axial_geometry_spec,
                n_examples=5,
                seed=777001,
            )

        err1 = exc1.value
        assert err1.seed == 777001
        assert err1.shrink_steps > 0
        assert len(err1.original_example["segments_spec"]) >= 3
        assert len(err1.shrunk_example["segments_spec"]) == 1
        shrunk_seg = err1.shrunk_example["segments_spec"][0]
        assert shrunk_seg["D_bore_fwd"] == shrunk_seg["D_bore_aft"]
        assert err1.shrunk_example["target_propellant_cells"] == 24

        with pytest.raises(PropertyFailure) as exc2:
            check_property(
                name="injected_geo_fault",
                generator=gen,
                predicate=faulty_predicate,
                shrinker=shrink_axial_geometry_spec,
                n_examples=5,
                seed=err1.seed,
            )
        assert exc2.value.original_example == err1.original_example
        assert exc2.value.shrunk_example == err1.shrunk_example

    def test_failure_injection_catches_broken_unit_conversion(self):
        def faulty_unit_check(ric_noz):
            noz = convert_nozzle(ric_noz)
            wrong_slag = noz.slag_coeff * 10.0
            P_pa = 4.0e6
            if ric_noz["slagCoeff"] > 0.0:
                assert wrong_slag / (P_pa / 1e6) == pytest.approx(
                    ric_noz["slagCoeff"] / P_pa, rel=1e-9
                )

        with pytest.raises(PropertyFailure) as exc:
            check_property(
                name="injected_unit_fault",
                generator=gen_valid_ric_nozzle,
                predicate=faulty_unit_check,
                shrinker=shrink_flat_dict,
                n_examples=10,
                seed=777002,
            )
        assert exc.value.seed == 777002

    def test_failure_injection_catches_broken_endface_conservation(self):
        prop = hasegawa_propellant_1()

        def faulty_endface_check(spec):
            with _suppress_snap_warning():
                warnings.simplefilter("ignore", UserWarning)
                geo = build_geo_from_spec(spec)
            state = evaluate_geometry_state(geo, prop, P_ref=3.0e6)
            sim_rate = 0.85 * float(np.sum(state["endface_msource"]) * state["dx"])
            ga = state["ga"]
            r0 = prop.burn_rate_normal(3.0e6)
            expected = 0.0
            for k in range(ga["N_seg"]):
                if not ga["seg_inhibit_fwd"][k]:
                    d = ga["seg_D_bore_fwd"][k]
                    expected += prop.rho_propellant * r0 * (np.pi / 4.0) * (geo.D_outer**2 - d**2)
                if not ga["seg_inhibit_aft"][k]:
                    d = ga["seg_D_bore_aft"][k]
                    expected += prop.rho_propellant * r0 * (np.pi / 4.0) * (geo.D_outer**2 - d**2)
            if expected > 0.0:
                assert abs(sim_rate - expected) / expected < 0.01

        with pytest.raises(PropertyFailure) as exc:
            check_property(
                name="injected_endface_leak",
                generator=lambda rng: gen_valid_axial_geometry_spec(
                    rng, min_segments=1, max_segments=2, allow_conical=False
                ),
                predicate=faulty_endface_check,
                shrinker=shrink_axial_geometry_spec,
                n_examples=15,
                seed=777003,
            )
        assert exc.value.seed == 777003

    def test_failure_injection_catches_broken_axial_translation(self):
        prop = hasegawa_propellant_1()

        def faulty_translation(spec):
            geo1 = build_unsnapped_geo(spec)
            dx = geo1.dx
            shifted = copy.deepcopy(spec)
            shifted["L_motor"] += dx
            shifted["N_cells"] += 1
            for seg in shifted["segments"]:
                seg["x_start"] += dx
                seg["D_bore_fwd"] *= 1.05
            geo2 = build_unsnapped_geo(shifted)
            s1 = evaluate_geometry_state(geo1, prop)
            s2 = evaluate_geometry_state(geo2, prop)
            np.testing.assert_allclose(s2["A_port"][1:], s1["A_port"], rtol=1e-9)

        with pytest.raises(PropertyFailure) as exc:
            check_property(
                name="injected_translation_fault",
                generator=lambda rng: gen_valid_unsnapped_geometry_spec(
                    rng, min_segments=1, max_segments=2, allow_conical=False
                ),
                predicate=faulty_translation,
                shrinker=shrink_unsnapped_geometry_spec,
                n_examples=5,
                seed=777004,
            )
        assert exc.value.seed == 777004

    def test_failure_injection_catches_broken_determinism(self):
        rng = np.random.default_rng(777005)
        case = make_fast_valid_sim_case(rng, target_cells=12, t_max=0.002)
        res_a = run_simulation(
            case["geo"], case["propellant"], case["nozzle"],
            case["pyrogen_chamber"], **case["kwargs"],
        )
        perturbed_p = res_a["P_head"].copy()
        perturbed_p[-1] *= 1.0001
        with pytest.raises(AssertionError):
            np.testing.assert_array_equal(res_a["P_head"], perturbed_p)


# =====================================================================
# 2. Unit conversions
# =====================================================================

class TestUnitConversions:
    """Property-based verification of unit conversions and thermo identities."""

    def test_nozzle_conversion_preserves_physical_rates_and_geometry(self):
        def predicate(ric_noz):
            noz = convert_nozzle(ric_noz)
            assert noz.D_throat == pytest.approx(ric_noz["throat"], rel=1e-12)
            assert noz.D_exit == pytest.approx(ric_noz["exit"], rel=1e-12)
            assert noz.efficiency == pytest.approx(ric_noz["efficiency"], rel=1e-12)
            assert noz.div_angle == pytest.approx(ric_noz["divAngle"], rel=1e-12)
            assert noz.conv_angle == pytest.approx(ric_noz["convAngle"], rel=1e-12)
            assert noz.throat_length == pytest.approx(ric_noz["throatLength"], rel=1e-12)
            assert noz.expansion_ratio == pytest.approx(
                (ric_noz["exit"] / ric_noz["throat"]) ** 2, rel=1e-12
            )
            for P_pa in (1.0e6, 5.0e6, 12.0e6):
                P_mpa = P_pa / 1.0e6
                assert noz.erosion_coeff * 1.0e-6 * P_mpa == pytest.approx(
                    ric_noz["erosionCoeff"] * P_pa, rel=1e-12, abs=1e-18
                )
                assert noz.slag_coeff / P_mpa == pytest.approx(
                    ric_noz["slagCoeff"] / P_pa, rel=1e-12, abs=1e-18
                )
            if ric_noz["erosionCoeff"] > 0.0:
                P_const, dt = 5.0e6, 0.5
                _, _, _, _, D_t = compute_thrust_history(
                    np.array([0.0, dt]), np.array([P_const, P_const]), 2,
                    1.2, noz.D_throat, noz.D_exit, noz.erosion_coeff, 0.0,
                    noz.divergence_losses(), noz.efficiency, noz.throat_length,
                    noz.skin_losses(), 101325.0, 1500.0, 9.80665,
                )
                expected_Dt = noz.D_throat + 2.0 * (ric_noz["erosionCoeff"] * P_const) * dt
                assert D_t[-1] == pytest.approx(expected_Dt, rel=1e-11)

        check_property(
            name="nozzle_unit_conversions",
            generator=gen_valid_ric_nozzle,
            predicate=predicate,
            shrinker=shrink_flat_dict,
            n_examples=40,
            seed_offset=10,
        )

    def test_propellant_conversion_mw_tabs_and_transport_variant(self):
        def predicate(ric_prop):
            prop = convert_propellant(ric_prop, gas_props=None)
            assert len(prop.tabs) == len(ric_prop["tabs"])
            assert prop.rho_propellant == pytest.approx(ric_prop["density"], rel=1e-12)
            for tab, rtab in zip(prop.tabs, ric_prop["tabs"]):
                assert tab.molecular_weight == pytest.approx(rtab["m"] / 1000.0, rel=1e-12)
                assert tab.a == pytest.approx(rtab["a"], rel=1e-12)
                assert tab.n == pytest.approx(rtab["n"], rel=1e-12)
                assert tab.gamma == pytest.approx(rtab["k"], rel=1e-12)
                assert tab.T_flame == pytest.approx(rtab["t"], rel=1e-12)
                P_mid = 0.5 * (tab.min_pressure + tab.max_pressure)
                assert prop.burn_rate_normal(P_mid) == pytest.approx(
                    rtab["a"] * (P_mid ** rtab["n"]), rel=1e-12
                )
            rep = ric_prop["tabs"][0]
            assert prop.mu_gas == pytest.approx(rep["mu"], rel=1e-12)
            if ric_prop["transportVariant"] == "frozen":
                assert prop.k_gas == pytest.approx(rep["kThermalFrozen"], rel=1e-12)
                assert prop.Cp_gas == pytest.approx(rep["cpFrozen"], rel=1e-12)
            else:
                assert prop.k_gas == pytest.approx(rep["kThermalEffective"], rel=1e-12)
                assert prop.Cp_gas == pytest.approx(rep["cpEffective"], rel=1e-12)

        check_property(
            name="propellant_unit_conversions",
            generator=gen_valid_ric_propellant,
            predicate=predicate,
            n_examples=35,
            seed_offset=11,
        )

    def test_heat_flux_sutton_volume_and_thermo_identities(self):
        def gen(rng):
            return {
                "q_cal": float(rng.uniform(0.1, 500.0)),
                "scale": float(rng.uniform(0.5, 5.0)),
                "v_m3": float(rng.uniform(1.0e-5, 2.0e-2)),
                "gamma": float(rng.uniform(1.12, 1.45)),
                "mw_g_mol": float(rng.uniform(16.0, 38.0)),
                "T_flame": float(rng.uniform(1500.0, 3600.0)),
                "P": float(rng.uniform(1.0e5, 1.5e7)),
                "mu": float(rng.uniform(3.0e-5, 1.2e-4)),
                "k": float(rng.uniform(0.15, 0.85)),
                "Cp": float(rng.uniform(1100.0, 2900.0)),
            }

        def predicate(d):
            q_w = _cal_cm2_s_to_w_m2(d["q_cal"])
            assert q_w == pytest.approx(d["q_cal"] * CAL_CM2_S_TO_W_M2, rel=1e-12)
            assert _cal_cm2_s_to_w_m2(d["scale"] * d["q_cal"]) == pytest.approx(
                d["scale"] * q_w, rel=1e-12
            )
            v_in3 = d["v_m3"] / (0.0254 ** 3)
            m1 = sutton_pyrogen_mass(v_in3)
            m2 = sutton_pyrogen_mass(d["scale"] * v_in3)
            assert m1 > 0.0
            assert m2 == pytest.approx(m1 * (d["scale"] ** 0.7), rel=1e-12)

            mw_kg = d["mw_g_mol"] / 1000.0
            gas = create_gas_properties(
                d["gamma"], mw_kg, d["T_flame"], d["mu"], d["k"], d["Cp"]
            )
            assert gas.R_specific == pytest.approx(1000.0 * R_UNIVERSAL / d["mw_g_mol"], rel=1e-12)
            assert gas.Pr == pytest.approx(d["mu"] * d["Cp"] / d["k"], rel=1e-12)
            a_snd = speed_of_sound(gas.gamma, gas.R_specific, d["T_flame"])
            rho = density_from_ideal_gas(d["P"], gas.R_specific, d["T_flame"])
            Gamma = critical_flow_function(gas.gamma)
            c_star = characteristic_velocity(gas.gamma, gas.R_specific, d["T_flame"])
            assert a_snd > 0.0 and rho > 0.0 and 0.5 < Gamma < 0.85
            assert c_star == pytest.approx(np.sqrt(gas.R_specific * d["T_flame"]) / Gamma, rel=1e-12)
            assert rho * gas.R_specific * d["T_flame"] == pytest.approx(d["P"], rel=1e-12)

        check_property(
            name="heat_flux_sutton_and_thermo_identities",
            generator=gen,
            predicate=predicate,
            shrinker=shrink_flat_dict,
            n_examples=40,
            seed_offset=12,
        )


# =====================================================================
# 3. Nonnegative geometric measures
# =====================================================================

class TestNonnegativeGeometricMeasures:
    """Property-based checks that all geometric and nozzle measures remain
    finite, nonnegative, and physically bounded across regression states.
    """

    def test_snapped_geometries_preserve_nonnegative_measures_through_regression(self):
        prop = hasegawa_propellant_1()

        def predicate(spec):
            with _suppress_snap_warning():
                warnings.simplefilter("ignore", UserWarning)
                geo = build_geo_from_spec(spec)
            assert geo.dx > 0.0
            assert geo.L_motor > 0.0
            assert geo.N_cells >= 1
            vol = geo.total_propellant_volume()
            assert np.isfinite(vol) and vol > 0.0

            prev_A = None
            prev_D = None
            for reg_frac, ef_frac in ((0.0, 0.0), (0.35, 0.15), (0.97, 0.30), (1.0, 0.45)):
                st = evaluate_geometry_state(
                    geo, prop, P_ref=3.0e6,
                    regress_frac=reg_frac, endface_reg_frac=ef_frac,
                )
                ga = st["ga"]
                casting = np.pi / 4.0 * ga["cell_D_outer"] ** 2
                for key in ("D_port", "A_port", "C_burn", "D_hyd", "endface_msource"):
                    assert np.all(np.isfinite(st[key]))
                assert np.all(ga["cell_wall_web"] >= -1e-15)
                assert np.all(st["D_port"] > 0.0)
                assert np.all(st["D_port"] <= ga["cell_D_outer"] + 1e-12)
                assert np.all(st["A_port"] > 0.0)
                assert np.all(st["A_port"] <= casting + 1e-12)
                assert np.all(st["D_hyd"] > 0.0)
                assert np.all(st["C_burn"] >= 0.0)
                assert np.all(st["endface_msource"] >= 0.0)

                gap_mask = ~st["is_grain"]
                assert np.all(st["C_burn"][gap_mask] == 0.0)
                np.testing.assert_allclose(
                    st["A_port"][gap_mask], casting[gap_mask], rtol=1e-12
                )
                if prev_A is not None:
                    assert np.all(st["A_port"] >= prev_A - 1e-12)
                    assert np.all(st["D_port"] >= prev_D - 1e-12)
                prev_A = st["A_port"].copy()
                prev_D = st["D_port"].copy()

        check_property(
            name="nonnegative_geometric_measures",
            generator=gen_valid_axial_geometry_spec,
            predicate=predicate,
            shrinker=shrink_axial_geometry_spec,
            n_examples=30,
            seed_offset=20,
        )

    def test_nozzle_measures_and_isentropic_bounds(self):
        def predicate(ric_noz):
            noz = convert_nozzle(ric_noz)
            assert noz.throat_area() > 0.0
            assert noz.exit_area() >= noz.throat_area()
            assert noz.expansion_ratio >= 1.0
            assert 0.0 < noz.divergence_losses() <= 1.0
            assert 0.95 <= noz.throat_losses() <= 0.99
            assert 0.0 < noz.skin_losses() <= 1.0
            for gamma in (1.15, 1.25, 1.40):
                pe_pc = exit_pressure_from_expansion_ratio(gamma, noz.expansion_ratio)
                assert 0.0 < pe_pc <= 1.0
                cf, pe = ideal_thrust_coefficient(gamma, noz.expansion_ratio, 5.0e6, 101325.0)
                assert np.isfinite(cf) and cf >= 0.0
                assert np.isfinite(pe) and pe > 0.0

        check_property(
            name="nonnegative_nozzle_measures",
            generator=gen_valid_ric_nozzle,
            predicate=predicate,
            shrinker=shrink_flat_dict,
            n_examples=30,
            seed_offset=21,
        )


# =====================================================================
# 4. Axial translation invariance (geometry-level metamorphic relation)
# =====================================================================

class TestAxialTranslationInvariance:
    """Physically justified axial-translation metamorphic checks.

    Full coupled simulations are NOT strictly translation-invariant because
    Gnielinski entrance length uses ``x_from_head`` and the igniter/nozzle sit
    at fixed motor boundaries. Geometry compilation, propellant volume,
    cell-shifted fields, and partition-of-unity end-face sources ARE invariant
    under interior axial translations.
    """

    def test_integer_cell_translation_shifts_compiled_and_updated_fields_exactly(self):
        prop = hasegawa_propellant_1()

        def predicate(spec):
            geo1 = build_unsnapped_geo(spec)
            dx = geo1.dx
            shift_cells = 3
            shifted = copy.deepcopy(spec)
            shifted["L_motor"] = spec["L_motor"] + shift_cells * dx
            shifted["N_cells"] = spec["N_cells"] + shift_cells
            for seg in shifted["segments"]:
                seg["x_start"] += shift_cells * dx
            geo2 = build_unsnapped_geo(shifted)

            assert geo2.dx == pytest.approx(dx, rel=1e-12)
            assert geo2.total_propellant_volume() == pytest.approx(
                geo1.total_propellant_volume(), rel=1e-12
            )

            s1 = evaluate_geometry_state(geo1, prop, P_ref=3.0e6, regress_frac=0.25)
            s2 = evaluate_geometry_state(geo2, prop, P_ref=3.0e6, regress_frac=0.25)

            for key in ("D_port", "A_port", "C_burn", "D_hyd", "endface_msource"):
                np.testing.assert_allclose(
                    s2[key][shift_cells:], s1[key], rtol=1e-11, atol=1e-12
                )
            np.testing.assert_array_equal(s2["is_grain"][shift_cells:], s1["is_grain"])
            assert not np.any(s2["is_grain"][:shift_cells])
            assert np.all(s2["C_burn"][:shift_cells] == 0.0)

        check_property(
            name="axial_integer_cell_translation",
            generator=gen_valid_unsnapped_geometry_spec,
            predicate=predicate,
            shrinker=shrink_unsnapped_geometry_spec,
            n_examples=25,
            seed_offset=30,
        )

    def test_subcell_axial_translation_preserves_volume_bore_area_and_endface_rate(self):
        prop = hasegawa_propellant_1()

        def gen(rng):
            spec = gen_valid_unsnapped_geometry_spec(
                rng, min_segments=1, max_segments=3, allow_conical=False
            )
            spec["subcell_shift_frac"] = float(rng.uniform(-0.45, 0.45))
            return spec

        def predicate(spec):
            geo1 = build_unsnapped_geo(spec)
            delta_x = spec["subcell_shift_frac"] * geo1.dx
            shifted = copy.deepcopy(spec)
            for seg in shifted["segments"]:
                seg["x_start"] += delta_x
            geo2 = build_unsnapped_geo(shifted)

            assert geo2.total_propellant_volume() == pytest.approx(
                geo1.total_propellant_volume(), rel=1e-12
            )
            s1 = evaluate_geometry_state(geo1, prop, P_ref=4.0e6)
            s2 = evaluate_geometry_state(geo2, prop, P_ref=4.0e6)

            area1 = float(np.sum(s1["C_burn"]) * s1["dx"])
            area2 = float(np.sum(s2["C_burn"]) * s2["dx"])
            assert area2 == pytest.approx(area1, rel=1e-10)

            ef1 = float(np.sum(s1["endface_msource"]) * s1["dx"])
            ef2 = float(np.sum(s2["endface_msource"]) * s2["dx"])
            assert ef2 == pytest.approx(ef1, rel=1e-10, abs=1e-12)

        check_property(
            name="axial_subcell_translation",
            generator=gen,
            predicate=predicate,
            shrinker=shrink_unsnapped_geometry_spec,
            n_examples=25,
            seed_offset=31,
        )


# =====================================================================
# 5. Mass conservation
# =====================================================================

class TestMassConservation:
    """Property-based mass conservation across geometry, end-face, pyrogen ODE,
    N-species mixing, and coupled transient chamber inventory.
    """

    @staticmethod
    def _run_bore_burnout(geo: MotorGeometry, prop: Propellant, dt: float = 4.0e-4):
        ga = geo.compile_geometry_arrays()
        N, dx = ga["N"], ga["dx"]
        regress = ga["regress"].copy()
        D_port = ga["D_port"].copy()
        A_port = np.zeros(N)
        C_burn = np.zeros(N)
        D_hyd = np.zeros(N)
        is_grain = np.zeros(N, dtype=np.bool_)
        endface_msource = np.zeros(N)
        cell_seg_id = ga["cell_segment_id"].copy()
        r_total = np.full(N, 0.012)
        P = np.full(N, 3.0e6)
        tab_args = prop.tab_arrays()
        n_tabs = len(prop.tabs)

        # Discrete cell-center initial propellant mass (exact midpoint Riemann sum)
        grain_mask = ga["cell_segment_id"] >= 0
        discrete_vol = float(
            np.sum(
                np.pi / 4.0
                * (ga["cell_D_outer"][grain_mask] ** 2 - ga["cell_D_bore_init"][grain_mask] ** 2)
                * dx
            )
        )
        discrete_mass = discrete_vol * prop.rho_propellant
        analytic_mass = geo.total_propellant_volume() * prop.rho_propellant

        update_cell_geometry(
            regress, D_port, ga["x_centers"], dx, N, ga["N_seg"], ga["cell_D_outer"],
            ga["seg_x_start"], ga["seg_length"],
            ga["seg_fwd_regression"], ga["seg_aft_regression"],
            ga["seg_inhibit_fwd"], ga["seg_inhibit_aft"],
            cell_seg_id, P, prop.rho_propellant,
            *tab_args, n_tabs,
            A_port, C_burn, D_hyd, is_grain, endface_msource,
            ga["cell_D_bore_init"], ga["cell_wall_web"],
            ga["cell_segment_type"], ga["cell_fmm_idx"],
            ga["fmm_offset"], ga["fmm_reg_flat"],
            ga["fmm_perim_flat"], ga["fmm_port_flat"],
        )

        mass_produced = 0.0
        for _ in range(25_000):
            n_active = advance_bore_regression(
                regress, r_total, dt, N,
                ga["cell_wall_web"], cell_seg_id,
            )
            update_cell_geometry(
                regress, D_port, ga["x_centers"], dx, N, ga["N_seg"], ga["cell_D_outer"],
                ga["seg_x_start"], ga["seg_length"],
                ga["seg_fwd_regression"], ga["seg_aft_regression"],
                ga["seg_inhibit_fwd"], ga["seg_inhibit_aft"],
                cell_seg_id, P, prop.rho_propellant,
                *tab_args, n_tabs,
                A_port, C_burn, D_hyd, is_grain, endface_msource,
                ga["cell_D_bore_init"], ga["cell_wall_web"],
                ga["cell_segment_type"], ga["cell_fmm_idx"],
                ga["fmm_offset"], ga["fmm_reg_flat"],
                ga["fmm_perim_flat"], ga["fmm_port_flat"],
            )
            mass_produced += prop.rho_propellant * float(np.sum(r_total * C_burn * is_grain)) * dx * dt
            if n_active == 0:
                break

        return mass_produced, discrete_mass, analytic_mass

    def test_bore_burnout_mass_conservation_across_valid_geometries(self):
        prop = hasegawa_propellant_1()

        def predicate(spec):
            with _suppress_snap_warning():
                warnings.simplefilter("ignore", UserWarning)
                geo = build_geo_from_spec(spec)
            produced, discrete_m, analytic_m = self._run_bore_burnout(geo, prop)
            disc_err = abs(produced - discrete_m) / discrete_m
            ana_err = abs(produced - analytic_m) / analytic_m
            assert disc_err < 1.5e-3, f"discrete mass err={disc_err:.4%}"
            assert ana_err < 5.0e-3, f"analytic mass err={ana_err:.4%}"

        check_property(
            name="bore_burnout_mass_conservation",
            generator=lambda rng: gen_valid_axial_geometry_spec(
                rng, min_segments=1, max_segments=3, allow_conical=True,
                min_cells=28, max_cells=60,
            ),
            predicate=predicate,
            shrinker=shrink_axial_geometry_spec,
            n_examples=12,
            seed_offset=40,
        )

    def test_endface_instantaneous_mass_conservation_snapped_and_unsnapped(self):
        prop = hasegawa_propellant_1()
        P_ref = 3.5e6
        r0 = prop.burn_rate_normal(P_ref)

        def check_geo(geo, ef_frac):
            st = evaluate_geometry_state(geo, prop, P_ref=P_ref, endface_reg_frac=ef_frac)
            sim_rate = float(np.sum(st["endface_msource"]) * st["dx"])
            ga = st["ga"]
            expected = 0.0
            for k in range(ga["N_seg"]):
                x_fwd = ga["seg_x_start"][k] + st["seg_fwd_reg"][k]
                x_aft = ga["seg_x_start"][k] + ga["seg_length"][k] - st["seg_aft_reg"][k]
                if x_fwd >= x_aft:
                    continue
                if not ga["seg_inhibit_fwd"][k]:
                    d = ga["seg_D_bore_fwd"][k]
                    expected += prop.rho_propellant * r0 * (np.pi / 4.0) * (geo.D_outer**2 - d**2)
                if not ga["seg_inhibit_aft"][k]:
                    d = ga["seg_D_bore_aft"][k]
                    expected += prop.rho_propellant * r0 * (np.pi / 4.0) * (geo.D_outer**2 - d**2)
            if expected == 0.0:
                assert sim_rate == pytest.approx(0.0, abs=1e-12)
            else:
                assert abs(sim_rate - expected) / expected < 1.0e-3

        def pred_snapped(spec):
            with _suppress_snap_warning():
                warnings.simplefilter("ignore", UserWarning)
                geo = build_geo_from_spec(spec)
            check_geo(geo, spec["ef_frac"])

        check_property(
            name="endface_conservation_snapped",
            generator=lambda rng: {
                **gen_valid_axial_geometry_spec(
                    rng, min_segments=1, max_segments=3, allow_conical=False
                ),
                "ef_frac": float(rng.uniform(0.0, 0.25)),
            },
            predicate=pred_snapped,
            shrinker=shrink_axial_geometry_spec,
            n_examples=20,
            seed_offset=41,
        )

        check_property(
            name="endface_conservation_unsnapped",
            generator=lambda rng: {
                **gen_valid_unsnapped_geometry_spec(
                    rng, min_segments=1, max_segments=3, allow_conical=False
                ),
                "ef_frac": float(rng.uniform(0.0, 0.25)),
            },
            predicate=lambda spec: check_geo(build_unsnapped_geo(spec), spec["ef_frac"]),
            shrinker=shrink_unsnapped_geometry_spec,
            n_examples=20,
            seed_offset=42,
        )

    def test_pyrogen_plenum_ode_mass_conservation(self):
        def predicate(chamber):
            state = initial_plenum_state(chamber, P_initial=101325.0, T_initial=300.0)
            gmf = chamber.pyrogen.gas_mass_fraction
            m_gas_equiv_init = state[0] * gmf + state[1]
            dt = 5.0e-5
            vented = 0.0
            for _ in range(4000):
                new_state, mdot_out, _mdot_gen, _P_ig = step_plenum(
                    chamber, state, dt, 101325.0
                )
                vented += mdot_out * dt
                state = new_state
                if state[0] <= 1e-12 and mdot_out <= 1e-9:
                    break
            m_gas_equiv_final = state[0] * gmf + state[1] + vented
            rel_err = abs(m_gas_equiv_final - m_gas_equiv_init) / m_gas_equiv_init
            assert rel_err < 1.5e-2, f"plenum ODE mass rel_err={rel_err:.4%}"

        check_property(
            name="pyrogen_plenum_mass_conservation",
            generator=lambda rng: gen_valid_pyrogen_chamber(
                rng, topologies=("forward_plenum",)
            ),
            predicate=predicate,
            n_examples=15,
            seed_offset=43,
        )

    def test_species_mixture_conservation_and_bounds(self):
        def gen(rng):
            raw = rng.uniform(0.01, 1.0, size=3)
            Y = raw / np.sum(raw)
            return {
                "Y": Y.tolist(),
                "gammas": rng.uniform(1.15, 1.40, size=3).tolist(),
                "Cps": rng.uniform(1000.0, 2600.0, size=3).tolist(),
                "Ms": rng.uniform(0.020, 0.036, size=3).tolist(),
            }

        def predicate(d):
            Y = np.array(d["Y"], dtype=np.float64)
            assert float(np.sum(Y)) == pytest.approx(1.0, abs=1e-12)
            sp_list = [
                GasSpecies(
                    name=f"sp{i}",
                    gamma=d["gammas"][i],
                    Cp=d["Cps"][i],
                    molecular_weight=d["Ms"][i],
                    T_flame=2500.0,
                )
                for i in range(3)
            ]
            sp_arr = species_array(sp_list)
            gamma_m, Cp_m, R_m, M_m = _compute_mixture_cell(Y, sp_arr)
            assert gamma_m > 1.0
            assert min(d["Cps"]) - 1e-9 <= Cp_m <= max(d["Cps"]) + 1e-9
            assert min(d["Ms"]) - 1e-9 <= M_m <= max(d["Ms"]) + 1e-9
            assert R_m == pytest.approx(R_UNIVERSAL / M_m, rel=1e-12)
            assert gamma_m == pytest.approx(Cp_m / (Cp_m - R_m), rel=1e-12)

        check_property(
            name="species_mixture_bounds",
            generator=gen,
            predicate=predicate,
            n_examples=30,
            seed_offset=44,
        )

    def test_coupled_simulation_chamber_mass_inventory(self):
        """Full-burn coupled mass conservation on compact thin-web motors."""
        rng = np.random.default_rng(20261245)
        for _ in range(2):
            D_bore = float(rng.uniform(0.028, 0.034))
            web = float(rng.uniform(0.0015, 0.0022))
            D_outer = D_bore + 2.0 * web
            length = float(rng.uniform(0.11, 0.14))
            with _suppress_snap_warning():
                warnings.simplefilter("ignore", UserWarning)
                geo = build_snapped_geometry(
                    [{
                        "D_bore_fwd": D_bore, "D_bore_aft": D_bore,
                        "length": length, "inhibit_fwd": True, "inhibit_aft": True,
                    }],
                    D_outer=D_outer,
                    target_propellant_cells=10,
                )
            prop = hasegawa_propellant_1()
            prop.radiation_emissivity = 0.0
            nozzle = Nozzle(D_throat=0.008, D_exit=0.016, efficiency=0.95)
            gmf = float(rng.uniform(0.75, 1.0))
            pyro = Pyrogen(
                name="qa01-mass-pyro", a=3.0e-5, n=0.5, rho=1700.0,
                T_flame=2800.0, M=0.030, gamma=1.25, impetus_W=5000.0,
                heat_flux_cal_cm2_s=69.4, gas_mass_fraction=gmf,
            )
            chamber = PyrogenChamber(
                pyrogen=pyro, m_pyrogen_initial=0.001,
                A_burn_initial=3.0e-4, A_throat=1.5e-5, V_plenum=2.0e-6,
                burn_law="end_burning",
            )
            res = run_simulation(
                geo, prop, nozzle, chamber,
                T_ignition=350.0, t_max=1.5, P_cutoff=0.2e6,
                cfl_target=0.3, dt_max=1.0e-4,
                burn_update_interval=4, geometry_update_interval=4,
                snapshot_interval=0.1, history_capacity=250_000, verbose=False,
            )
            s = res["summary"]
            assert s["termination_code"] in (1, 2), f"unexpected termination: {s['termination']}"
            assert s["pyrogen_mass_burned"] + s["pyrogen_mass_remaining"] == pytest.approx(
                s["pyrogen_mass_initial"], rel=1e-11, abs=1e-12
            )
            assert float(np.sum(res["massflow"] * res["dt"])) == pytest.approx(
                s["mass_nozzle"], rel=1e-11, abs=1e-12
            )
            expected_produced = s["propellant_mass"] + s["pyrogen_mass_burned"] * gmf
            assert abs(s["mass_produced"] - expected_produced) / expected_produced < 0.03
            assert s["mass_balance_error"] < 0.06


# =====================================================================
# 6. Identical-geometry and propellant equivalence
# =====================================================================

class TestIdenticalGeometryEquivalence:
    """Metamorphic equivalence checks for distinct representations of the same
    physical motor geometry or propellant curve.
    """

    def test_bates_equals_uniform_conical_in_adapter_and_solver(self):
        prop = hasegawa_propellant_1()

        def gen(rng):
            D_outer = float(rng.uniform(0.050, 0.120))
            D_bore = float(rng.uniform(0.30 * D_outer, 0.65 * D_outer))
            return {
                "D_outer": D_outer,
                "D_bore": D_bore,
                "length": float(rng.uniform(0.10, 0.30)),
                "inhibit": str(rng.choice(["Neither", "Top", "Bottom", "Both"])),
                "target_cells": int(rng.integers(24, 64)),
            }

        def predicate(d):
            bates = [{
                "type": "BATES",
                "properties": {
                    "diameter": d["D_outer"],
                    "coreDiameter": d["D_bore"],
                    "length": d["length"],
                    "inhibitedEnds": d["inhibit"],
                },
            }]
            conical = [{
                "type": "Conical",
                "properties": {
                    "diameter": d["D_outer"],
                    "forwardCoreDiameter": d["D_bore"],
                    "aftCoreDiameter": d["D_bore"],
                    "length": d["length"],
                    "inhibitedEnds": d["inhibit"],
                },
            }]
            with _suppress_snap_warning():
                warnings.simplefilter("ignore", UserWarning)
                g_b = convert_geometry(bates, target_propellant_cells=d["target_cells"])
                g_c = convert_geometry(conical, target_propellant_cells=d["target_cells"])
            assert g_b.N_cells == g_c.N_cells
            assert g_b.L_motor == pytest.approx(g_c.L_motor, rel=1e-12)
            assert g_b.total_propellant_volume() == pytest.approx(
                g_c.total_propellant_volume(), rel=1e-12
            )
            sb = evaluate_geometry_state(g_b, prop, regress_frac=0.3)
            sc = evaluate_geometry_state(g_c, prop, regress_frac=0.3)
            for key in ("D_port", "A_port", "C_burn", "D_hyd", "endface_msource"):
                np.testing.assert_allclose(sb[key], sc[key], rtol=1e-12, atol=1e-12)

        check_property(
            name="bates_vs_uniform_conical_geometry",
            generator=gen,
            predicate=predicate,
            shrinker=shrink_flat_dict,
            n_examples=20,
            seed_offset=50,
        )

    def test_single_inhibited_grain_equals_bonded_split_segments_geometry(self):
        prop = hasegawa_propellant_1()

        def gen(rng):
            D_outer = float(rng.uniform(0.055, 0.110))
            D_fwd = float(rng.uniform(0.30 * D_outer, 0.60 * D_outer))
            D_aft = float(rng.uniform(0.30 * D_outer, 0.60 * D_outer))
            return {
                "D_outer": D_outer,
                "D_fwd": D_fwd,
                "D_aft": D_aft,
                "n_left": int(rng.integers(8, 22)),
                "n_right": int(rng.integers(8, 22)),
                "dx": float(rng.uniform(0.004, 0.008)),
            }

        def predicate(d):
            n_buf = 3
            n_tot = 2 * n_buf + d["n_left"] + d["n_right"]
            dx = d["dx"]
            L_motor = n_tot * dx
            x0 = n_buf * dx
            L1 = d["n_left"] * dx
            L2 = d["n_right"] * dx
            L = L1 + L2
            D_mid = d["D_fwd"] + (d["D_aft"] - d["D_fwd"]) * (L1 / L)

            geo_single = MotorGeometry(
                L_motor=L_motor, D_outer=d["D_outer"], N_cells=n_tot,
                segments=[GrainSegment(
                    x_start=x0, length=L,
                    D_bore_fwd=d["D_fwd"], D_bore_aft=d["D_aft"],
                    D_outer=d["D_outer"], inhibit_fwd=True, inhibit_aft=True,
                )],
            )
            geo_split = MotorGeometry(
                L_motor=L_motor, D_outer=d["D_outer"], N_cells=n_tot,
                segments=[
                    GrainSegment(
                        x_start=x0, length=L1,
                        D_bore_fwd=d["D_fwd"], D_bore_aft=D_mid,
                        D_outer=d["D_outer"], inhibit_fwd=True, inhibit_aft=True,
                    ),
                    GrainSegment(
                        x_start=x0 + L1, length=L2,
                        D_bore_fwd=D_mid, D_bore_aft=d["D_aft"],
                        D_outer=d["D_outer"], inhibit_fwd=True, inhibit_aft=True,
                    ),
                ],
            )
            assert geo_split.total_propellant_volume() == pytest.approx(
                geo_single.total_propellant_volume(), rel=1e-12
            )
            s1 = evaluate_geometry_state(geo_single, prop, regress_frac=0.35)
            s2 = evaluate_geometry_state(geo_split, prop, regress_frac=0.35)
            for key in ("D_port", "A_port", "C_burn", "D_hyd", "endface_msource"):
                np.testing.assert_allclose(s2[key], s1[key], rtol=1e-11, atol=1e-12)
            np.testing.assert_array_equal(s2["is_grain"], s1["is_grain"])

        check_property(
            name="bonded_split_segment_equivalence",
            generator=gen,
            predicate=predicate,
            shrinker=shrink_flat_dict,
            n_examples=20,
            seed_offset=51,
        )

    def test_bonded_split_and_multi_tab_equivalence_in_coupled_simulation(self):
        rng = np.random.default_rng(20261252)
        case = make_fast_valid_sim_case(rng, target_cells=16, t_max=0.004)
        geo_one = case["geo"]
        seg0 = geo_one.segments[0]
        half_cells = int(round(seg0.length / geo_one.dx)) // 2
        L1 = half_cells * geo_one.dx
        L2 = seg0.length - L1
        geo_two = MotorGeometry(
            L_motor=geo_one.L_motor, D_outer=geo_one.D_outer, N_cells=geo_one.N_cells,
            segments=[
                GrainSegment(
                    x_start=seg0.x_start, length=L1,
                    D_bore_fwd=seg0.D_bore_fwd, D_bore_aft=seg0.D_bore_aft,
                    D_outer=geo_one.D_outer, inhibit_fwd=True, inhibit_aft=True,
                ),
                GrainSegment(
                    x_start=seg0.x_start + L1, length=L2,
                    D_bore_fwd=seg0.D_bore_fwd, D_bore_aft=seg0.D_bore_aft,
                    D_outer=geo_one.D_outer, inhibit_fwd=True, inhibit_aft=True,
                ),
            ],
        )
        r_one = run_simulation(
            geo_one, case["propellant"], case["nozzle"],
            case["pyrogen_chamber"], **case["kwargs"],
        )
        r_two = run_simulation(
            geo_two, case["propellant"], case["nozzle"],
            case["pyrogen_chamber"], **case["kwargs"],
        )
        np.testing.assert_allclose(r_two["time"], r_one["time"], rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(r_two["P_head"], r_one["P_head"], rtol=1e-11, atol=1e-6)
        np.testing.assert_allclose(r_two["massflow"], r_one["massflow"], rtol=1e-11, atol=1e-9)

        prop1 = case["propellant"]
        t0 = prop1.tabs[0]
        prop2 = copy.deepcopy(prop1)
        prop2.tabs = [
            PropellantTab(0.0, 4.0e6, t0.a, t0.n, t0.gamma, t0.T_flame, t0.molecular_weight),
            PropellantTab(4.0e6, 20.0e6, t0.a, t0.n, t0.gamma, t0.T_flame, t0.molecular_weight),
        ]
        for P in (1.0e5, 2.5e6, 4.0e6, 8.0e6, 15.0e6):
            assert prop2.burn_rate_normal(P) == pytest.approx(prop1.burn_rate_normal(P), rel=1e-12)
        r_tab = run_simulation(
            geo_one, prop2, case["nozzle"], case["pyrogen_chamber"], **case["kwargs"]
        )
        np.testing.assert_array_equal(r_tab["time"], r_one["time"])
        np.testing.assert_array_equal(r_tab["P_head"], r_one["P_head"])
        np.testing.assert_array_equal(r_tab["massflow"], r_one["massflow"])




# =====================================================================
# 7. Mesh refinement (physically justified convergence & boundedness)
# =====================================================================

class TestMeshRefinement:
    """Verify geometry refinement convergence and bounded short-window solver
    mesh sensitivity without asserting exact mesh-independent equality.
    """

    def test_conical_geometry_refinement_converges_monotonically(self):
        prop = hasegawa_propellant_1()

        def gen(rng):
            D_outer = float(rng.uniform(0.060, 0.120))
            D_fwd = float(rng.uniform(0.28 * D_outer, 0.45 * D_outer))
            D_aft = float(rng.uniform(0.55 * D_outer, 0.72 * D_outer))
            return {
                "D_outer": D_outer,
                "D_fwd": D_fwd,
                "D_aft": D_aft,
                "length": float(rng.uniform(0.15, 0.40)),
            }

        def predicate(d):
            errs_vol = []
            for n_seg in (10, 20, 40):
                dx = d["length"] / n_seg
                n_buf = 3
                geo = MotorGeometry(
                    L_motor=(n_seg + 2 * n_buf) * dx,
                    D_outer=d["D_outer"],
                    N_cells=n_seg + 2 * n_buf,
                    segments=[GrainSegment(
                        x_start=n_buf * dx, length=d["length"],
                        D_bore_fwd=d["D_fwd"], D_bore_aft=d["D_aft"],
                        D_outer=d["D_outer"], inhibit_fwd=False, inhibit_aft=False,
                    )],
                )
                st = evaluate_geometry_state(geo, prop, P_ref=3.0e6)
                ga = st["ga"]
                mask = ga["cell_segment_id"] >= 0
                disc_vol = float(np.sum(
                    np.pi / 4.0 * (ga["cell_D_outer"][mask] ** 2 - ga["cell_D_bore_init"][mask] ** 2) * dx
                ))
                exact_vol = geo.total_propellant_volume()
                errs_vol.append(abs(disc_vol - exact_vol) / exact_vol)

                analytic_area = np.pi * 0.5 * (d["D_fwd"] + d["D_aft"]) * d["length"]
                disc_area = float(np.sum(st["C_burn"]) * dx)
                assert disc_area == pytest.approx(analytic_area, rel=1e-10)

            assert errs_vol[1] < errs_vol[0] * 0.30
            assert errs_vol[2] < errs_vol[1] * 0.30

        check_property(
            name="conical_mesh_refinement_convergence",
            generator=gen,
            predicate=predicate,
            shrinker=shrink_flat_dict,
            n_examples=20,
            seed_offset=60,
        )

    def test_coupled_short_window_mesh_refinement_is_stable_and_bounded(self):
        rng = np.random.default_rng(20261261)
        base_prop = gen_valid_propellant(rng)
        nozzle = Nozzle(D_throat=0.011, D_exit=0.022, efficiency=0.95)
        pyro = Pyrogen(
            name="qa01-refine-pyro", a=3.0e-5, n=0.5, rho=1700.0,
            T_flame=2800.0, M=0.030, gamma=1.25, impetus_W=5000.0,
            heat_flux_cal_cm2_s=69.4, gas_mass_fraction=0.85,
        )
        peaks = []
        masses = []
        for n_cells in (16, 32, 64):
            geo = build_snapped_geometry(
                [{"D_bore_fwd": 0.030, "length": 0.160, "inhibit_fwd": True, "inhibit_aft": True}],
                D_outer=0.064,
                target_propellant_cells=n_cells,
            )
            chamber = PyrogenChamber(
                pyrogen=pyro, m_pyrogen_initial=0.0025,
                A_burn_initial=5.0e-4, A_throat=2.0e-5, V_plenum=3.0e-6,
                burn_law="end_burning",
            )
            res = run_simulation(
                geo, base_prop, nozzle, chamber,
                T_ignition=360.0, t_max=0.005, P_cutoff=1.0,
                cfl_target=0.3, dt_max=2.0e-5,
                burn_update_interval=2, geometry_update_interval=2,
                snapshot_interval=0.0025, history_capacity=15_000, verbose=False,
            )
            s = res["summary"]
            assert s["termination_code"] != 4
            assert np.all(np.isfinite(res["P_head"]))
            assert np.all(res["P_head"] > 0.0)
            assert s["P_peak"] > 101325.0
            peaks.append(s["P_peak"])
            masses.append(s["mass_produced"])

        rel_p_coarse = abs(peaks[1] - peaks[0]) / peaks[1]
        rel_p_fine = abs(peaks[2] - peaks[1]) / peaks[2]
        rel_m_fine = abs(masses[2] - masses[1]) / masses[2]
        assert rel_p_coarse < 0.35
        assert rel_p_fine < 0.25
        assert rel_m_fine < 0.25



# =====================================================================
# 8. Deterministic replay
# =====================================================================

class TestDeterministicReplay:
    """Identical configurations must replay bit-for-bit identically across
    all igniter topologies, opt-in physics modes, and fresh object instances.
    """

    @staticmethod
    def _assert_bit_identical(res_a: dict, res_b: dict) -> None:
        for key in (
            "time", "P_head", "P_exit", "D_throat", "Kn", "massflow",
            "P_ig", "T_ig", "mdot_ig", "m_pyrogen", "dt",
            "energy_residual", "max_mach", "min_pressure", "max_pressure",
        ):
            np.testing.assert_array_equal(res_a[key], res_b[key])

        assert len(res_a["snapshots"]) == len(res_b["snapshots"])
        for sa, sb in zip(res_a["snapshots"], res_b["snapshots"]):
            assert sa["t"] == sb["t"]
            for f in ("P", "u", "T", "D_port", "C_burn", "regress", "rho", "T_surf"):
                np.testing.assert_array_equal(sa[f], sb[f])

        for skey in (
            "steps", "cells", "termination_code", "P_peak", "t_peak",
            "mass_produced", "mass_nozzle", "pyrogen_mass_burned",
        ):
            assert res_a["summary"][skey] == res_b["summary"][skey]

    @pytest.mark.parametrize("topology", ["forward_plenum", "head_basket", "aft_basket"])
    def test_deterministic_replay_across_topologies(self, topology):
        rng_a = np.random.default_rng(20261270)
        rng_b = np.random.default_rng(20261270)
        case_a = make_fast_valid_sim_case(rng_a, target_cells=14, t_max=0.004, topology=topology)
        case_b = make_fast_valid_sim_case(rng_b, target_cells=14, t_max=0.004, topology=topology)

        res_a = run_simulation(
            case_a["geo"], case_a["propellant"], case_a["nozzle"],
            case_a["pyrogen_chamber"], **case_a["kwargs"],
        )
        res_b = run_simulation(
            case_b["geo"], case_b["propellant"], case_b["nozzle"],
            case_b["pyrogen_chamber"], **case_b["kwargs"],
        )
        self._assert_bit_identical(res_a, res_b)

    def test_deterministic_replay_with_opt_in_physics_and_reused_objects(self):
        rng = np.random.default_rng(20261271)
        case = make_fast_valid_sim_case(rng, target_cells=14, t_max=0.004)
        case["propellant"].zn_enabled = True
        case["propellant"].flame_front_enabled = True
        case["kwargs"]["port_mach_cap"] = 1.0

        res_1 = run_simulation(
            case["geo"], case["propellant"], case["nozzle"],
            case["pyrogen_chamber"], **case["kwargs"],
        )
        res_2 = run_simulation(
            case["geo"], case["propellant"], case["nozzle"],
            case["pyrogen_chamber"], **case["kwargs"],
        )
        self._assert_bit_identical(res_1, res_2)


# =====================================================================
# 9. Consistent error behavior on bounded invalid inputs
# =====================================================================

class TestConsistentErrorBehavior:
    """Property-based verification that physically invalid geometries,
    solver configs, pyrogen chambers, species, and adapter inputs fail
    deterministically with clear exceptions rather than silent NaNs.
    """

    def test_invalid_axial_geometries_raise_expected_exceptions(self):
        def predicate(case):
            with pytest.raises(case["expected"]):
                build_snapped_geometry(
                    case["segments_spec"],
                    D_outer=case["D_outer"],
                    target_propellant_cells=case["target_propellant_cells"],
                )

        check_property(
            name="invalid_axial_geometries",
            generator=gen_invalid_axial_geometry_case,
            predicate=predicate,
            n_examples=50,
            seed_offset=80,
        )

    @pytest.mark.parametrize(
        "L_motor,D_outer,N_cells",
        [
            (0.0, 0.08, 10),
            (-0.5, 0.08, 10),
            (np.nan, 0.08, 10),
            (0.5, 0.0, 10),
            (0.5, -0.08, 10),
            (0.5, np.inf, 10),
            (0.5, 0.08, 0),
            (0.5, 0.08, -4),
            (0.5, 0.08, True),
        ],
    )
    def test_invalid_direct_motor_geometry_compile_raises_value_error(
        self, L_motor, D_outer, N_cells
    ):
        geo = MotorGeometry(
            L_motor=L_motor,
            D_outer=D_outer,
            segments=[GrainSegment(0.05, 0.2, 0.03, 0.08)],
            N_cells=N_cells,
        )
        with pytest.raises(ValueError):
            geo.compile_geometry_arrays()

    def test_invalid_solver_configs_raise_value_error(self):
        base_rng = np.random.default_rng(20261281)
        base_case = make_fast_valid_sim_case(base_rng, target_cells=10, t_max=0.001)

        def predicate(inv):
            chamber = None if inv["drop_chamber"] else copy.deepcopy(base_case["pyrogen_chamber"])
            if chamber is not None and inv["clear_pyrogen_flux"]:
                chamber.pyrogen.heat_flux_cal_cm2_s = None
            kwargs = dict(base_case["kwargs"])
            kwargs.update(inv["overrides"])
            with pytest.raises(inv["expected"]):
                run_simulation(
                    base_case["geo"],
                    base_case["propellant"],
                    base_case["nozzle"],
                    chamber,
                    **kwargs,
                )

        check_property(
            name="invalid_solver_configs",
            generator=gen_invalid_solver_config_case,
            predicate=predicate,
            n_examples=60,
            seed_offset=81,
        )

    def test_invalid_pyrogen_chambers_raise_value_error(self):
        pyro = Pyrogen(
            name="qa01-err-pyro", a=3e-5, n=0.5, rho=1700.0,
            T_flame=2800.0, M=0.030, gamma=1.25, heat_flux_cal_cm2_s=69.4,
        )

        def predicate(inv):
            with pytest.raises(inv["expected"]):
                PyrogenChamber(pyrogen=pyro, **inv["kwargs"])

        check_property(
            name="invalid_pyrogen_chambers",
            generator=gen_invalid_pyrogen_chamber_case,
            predicate=predicate,
            n_examples=35,
            seed_offset=82,
        )

    def test_invalid_species_sutton_plenum_and_adapter_inputs(self):
        with pytest.raises(ValueError):
            species_array([])
        for bad_sp in (
            GasSpecies("g", gamma=1.0, Cp=2000.0, molecular_weight=0.025, T_flame=2500.0),
            GasSpecies("g", gamma=1.2, Cp=0.0, molecular_weight=0.025, T_flame=2500.0),
            GasSpecies("g", gamma=1.2, Cp=2000.0, molecular_weight=-0.01, T_flame=2500.0),
        ):
            with pytest.raises(ValueError):
                species_array([bad_sp])

        with pytest.raises(ValueError):
            sutton_pyrogen_mass(-1.0)

        pyro = Pyrogen(
            name="p", a=3e-5, n=0.5, rho=1700.0, T_flame=2800.0,
            M=0.030, gamma=1.25, heat_flux_cal_cm2_s=69.4,
            particle_diameter_m=0.0,
        )
        geo = build_snapped_geometry(
            [{"D_bore_fwd": 0.03, "length": 0.12}], D_outer=0.06, target_propellant_cells=20
        )
        noz = Nozzle(D_throat=0.01, D_exit=0.02)
        with pytest.raises(ValueError, match="particle_diameter_m"):
            build_pyrogen_chamber(pyro, geo, noz)

        chamber = PyrogenChamber(
            pyrogen=Pyrogen("p2", 3e-5, 0.5, 1700.0, 2800.0, 0.030, 1.25),
            m_pyrogen_initial=0.002, A_burn_initial=5e-4, A_throat=2e-5, V_plenum=3e-6,
        )
        with pytest.raises(ValueError):
            initial_plenum_state(chamber, P_initial=-1.0, T_initial=300.0)
        with pytest.raises(ValueError):
            initial_plenum_state(chamber, P_initial=101325.0, T_initial=0.0)

        # Adapter error contracts
        with pytest.raises(ValueError):
            convert_geometry([])
        with pytest.raises(ValueError, match="inhibitedEnds"):
            convert_geometry([{"type": "BATES", "properties": {
                "coreDiameter": 0.03, "diameter": 0.06, "length": 0.1,
                "inhibitedEnds": "Sideways",
            }}])
        with pytest.raises(NotImplementedError):
            convert_geometry([{"type": "BATES", "properties": {
                "coreDiameter": 0.03, "diameter": 0.06, "length": 0.1,
                "inhibitedEnds": "Both", "taper": {"enabled": True},
            }}])
        with pytest.raises(ValueError, match="transport"):
            convert_propellant({
                "name": "no-transport", "density": 1700.0,
                "tabs": [{"a": 3e-5, "n": 0.3, "k": 1.2, "m": 25.0, "t": 2800.0}],
            }, gas_props=None)


# =====================================================================
# 10. Targeted regression fixtures
# =====================================================================

class TestTargetedRegressionFixtures:
    """Pinned regression fixtures capturing subtle boundary and historical
    edge cases across geometry, end-face kernels, tabs, and nozzle units.
    """

    def test_regression_l3035_bonded_bates_to_conical_roundoff_interface(self):
        """Pinned imperial-converted touching BATES->Conical interface where
        naive first-positive-overlap misclassified the first downstream cell.
        """
        grains = [
            {
                "type": "BATES",
                "properties": {
                    "coreDiameter": 0.0190500381,
                    "diameter": 0.04762509525,
                    "inhibitedEnds": "Both",
                    "length": 0.381000762,
                },
            },
            {
                "type": "Conical",
                "properties": {
                    "forwardCoreDiameter": 0.0190500381,
                    "aftCoreDiameter": 0.02857505715,
                    "diameter": 0.04762509525,
                    "inhibitedEnds": "Both",
                    "length": 0.381000762,
                },
            },
        ]
        with _suppress_snap_warning():
            warnings.simplefilter("ignore", UserWarning)
            geo = convert_geometry(grains, target_propellant_cells=80)
        ga = geo.compile_geometry_arrays()
        interface = geo.segments[0].x_start + geo.segments[0].length
        right_idx = int(np.flatnonzero(ga["x_centers"] > interface)[0])
        assert ga["cell_segment_id"][right_idx - 1] == 0
        assert ga["cell_segment_id"][right_idx] == 1
        # No phantom gap or uninhibited endface at the bonded interface
        prop = hasegawa_propellant_1()
        st = evaluate_geometry_state(geo, prop)
        assert float(np.sum(st["endface_msource"])) == 0.0

    def test_regression_unsnapped_prime_grid_endface_partition_of_unity(self):
        """Prime cell counts with irrational-like face offsets must still
        conserve instantaneous endface mass rate to < 0.05%.
        """
        prop = hasegawa_propellant_1()
        D_outer, D_bore, L_seg = 0.082, 0.037, 0.413
        geo = MotorGeometry(
            L_motor=0.0273 + L_seg + 0.0317,
            D_outer=D_outer,
            N_cells=73,
            segments=[GrainSegment(0.0273, L_seg, D_bore, D_outer)],
        )
        st = evaluate_geometry_state(geo, prop, P_ref=5.0e6, endface_reg_frac=0.17)
        sim_rate = float(np.sum(st["endface_msource"]) * st["dx"])
        expected = (
            2.0 * prop.rho_propellant * prop.burn_rate_normal(5.0e6)
            * (np.pi / 4.0) * (D_outer**2 - D_bore**2)
        )
        assert abs(sim_rate - expected) / expected < 5.0e-4

    def test_regression_zero_pressure_and_out_of_range_tab_fallback(self):
        """Zero/negative pressures yield zero normal burn rate; out-of-range
        pressures fall back deterministically to the closest tab boundary.
        """
        prop = Propellant(
            name="two-tab-regression",
            tabs=[
                PropellantTab(1.0e6, 4.0e6, 2.0e-5, 0.30, 1.20, 2800.0, 0.025),
                PropellantTab(6.0e6, 12.0e6, 5.0e-5, 0.42, 1.18, 3000.0, 0.026),
            ],
            rho_propellant=1700.0, Cps=1500.0, T_surface=1000.0, T_initial=293.0,
            mu_gas=8.0e-5, k_gas=0.35, Cp_gas=2000.0,
        )
        assert prop.burn_rate_normal(0.0) == 0.0
        assert prop.burn_rate_normal(-5.0e5) == 0.0
        assert prop.select_tab(4.4e6).a == pytest.approx(2.0e-5)
        assert prop.select_tab(5.6e6).a == pytest.approx(5.0e-5)
        assert prop.select_tab(25.0e6).a == pytest.approx(5.0e-5)

    def test_regression_nozzle_slag_and_erosion_balanced_rate(self):
        """When erosion_rate == slag_rate at constant pressure, throat diameter
        remains invariant under compute_thrust_history.
        """
        P_const = 5.0e6
        erosion_om = 2.0e-10  # m/(s·Pa) -> rate = 1.0e-3 m/s at 5 MPa
        slag_om = erosion_om * (P_const ** 2)  # (m·Pa)/s -> rate = 1.0e-3 m/s at 5 MPa
        noz = convert_nozzle({
            "throat": 0.020, "exit": 0.040,
            "erosionCoeff": erosion_om, "slagCoeff": slag_om,
        })
        t_arr = np.linspace(0.0, 1.0, 50)
        P_arr = np.full(50, P_const)
        _, _, _, _, D_t = compute_thrust_history(
            t_arr, P_arr, 50, 1.2, noz.D_throat, noz.D_exit,
            noz.erosion_coeff, noz.slag_coeff,
            noz.divergence_losses(), noz.efficiency, noz.throat_length,
            noz.skin_losses(), 101325.0, 1500.0, 9.80665,
        )
        np.testing.assert_allclose(D_t, 0.020, rtol=1e-12, atol=1e-12)

