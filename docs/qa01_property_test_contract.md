# QA-01: Property-Based, Metamorphic, and Conservation Test Contract

This document defines the verification contract for issue `#17` (`QA-01`),
implemented in:

- `tests/_qa01_generators.py` — deterministic seeded property-testing harness,
  delta-debugging shrinkers, and bounded valid/invalid generators.
- `tests/test_qa01_property_metamorphic.py` — fast deterministic pytest suite.
- CI integration snippet below (to be added under `.github/workflows/` by a
  maintainer with `workflows` permission; non-admin agent tokens intentionally
  cannot modify workflow files).

This suite checks software, geometric, thermodynamic, and discrete numerical
invariants. It is **software and numerical verification**, not empirical
physical validation against static-fire data.

## Reproducibility, seeds, and shrinking

- Default runs use pinned seeds derived from `DEFAULT_BASE_SEED = 20261214`
  plus per-property integer offsets so every CI run is bit-for-bit reproducible.
- Set `SRM1D_QA01_SEED=<int>` to explore fresh random draws while preserving
  exact replay when a failure occurs.
- On any property failure, `check_property` deterministically shrinks the
  failing input (fewer segments, smaller target cell count, conical →
  cylindrical, zero gaps, rounded dimensions) and raises `PropertyFailure`
  containing the exact `seed`, `example_index`, `original_example`,
  `shrunk_example`, `shrink_steps`, and root cause.
- Zero new third-party dependencies are required; the harness uses NumPy and
  the Python standard library and does **not** require a companion `openMotor`
  checkout.

## Bounded generator domains

### Physically valid domains
- **Snapped axial geometries (`gen_valid_axial_geometry_spec`)**:
  - 1–4 segments (cylindrical or linear conical), `D_outer ∈ [0.045, 0.140]` m,
    `D_bore_fwd, D_bore_aft ∈ [0.28, 0.65] · D_outer` (strictly positive web),
    `length ∈ [0.08, 0.28]` m, `gap_after ∈ {0} ∪ [0.005, 0.020]` m,
    `target_propellant_cells ∈ [24, 80]`.
- **Unsnapped axial geometries (`gen_valid_unsnapped_geometry_spec`)**:
  - 1–3 segments with explicit head/aft gas margins (`≥ 35` mm), Nyquist-resolved
    inter-segment gaps (`gap ≥ 1.6 · dx` so no single cell straddles two distinct
    segments), and odd/prime `N_cells ≥ 53` to exercise sub-cell face splitting.
- **Nozzle & propellant adapter dicts**:
  - `throat ∈ [0.008, 0.050]` m, `exit / throat ∈ [1.2, 3.5]`,
    `efficiency ∈ [0.85, 1.0]`, `divAngle ∈ [0, 25]` deg,
    `erosionCoeff ∈ [0, 5e-10]` m/(s·Pa), `slagCoeff ∈ [0, 5e-3]` (m·Pa)/s.
  - 1–3 pressure tabs spanning `[0, 20]` MPa, `m ∈ [19, 34]` g/mol,
    `gamma ∈ [1.14, 1.35]`, `T_flame ∈ [2000, 3400]` K, valid positive
    `frozen` and `effective` transport sets.
- **Pyrogen chambers & fast coupled solver cases**:
  - Valid `PyrogenChamber` across `('0d', 'end_burning')` burn laws and
    `('forward_plenum', 'head_basket', 'aft_basket')` topologies, with
    `gas_mass_fraction ∈ [0.65, 1.0]`.
  - Compact subsonic single-segment motors (`D_throat / D_bore ∈ [0.32, 0.45]`,
    `t_max = 0.002–0.010` s) for fast deterministic coupled PISO checks.

### Physically invalid domains (error-behavior contract)
- **Invalid axial geometries (`gen_invalid_axial_geometry_case`)**:
  - Empty `segments_spec`, non-positive or non-finite `D_outer`, non-positive
    or boolean `target_propellant_cells`, non-positive or non-finite segment
    `length`, negative `gap_after`, `D_bore_fwd` or `D_bore_aft` outside
    `(0, D_outer]` or non-finite → must raise `ValueError`.
  - Analytic segment missing `'D_bore_fwd'` → raises `KeyError`.
- **Invalid solver configurations (`gen_invalid_solver_config_case`)**:
  - `pyrogen_chamber=None`, non-positive/non-finite `P_ambient`, `cfl_target`,
    `dt_max`, `t_max`, `T_ignition`, `snapshot_interval`, `pressure_floor_pa`,
    `ambient_temperature`, `initial_gas_temperature`; negative/non-finite
    `P_cutoff`, `roughness`, `port_mach_cap`, `source_cfl_factor`;
    `igniter_axial_momentum_fraction ∉ [0, 1]`; non-positive
    `burn_update_interval`, `geometry_update_interval`, `history_capacity`,
    `diagnostic_history_capacity`; missing `heat_flux_cal_cm2_s` when pyrogen
    surface heating is active → must raise `ValueError`.
- **Invalid pyrogen / species / adapter inputs**:
  - Invalid `PyrogenChamber`, `GasSpecies` (`species_array`),
    `sutton_pyrogen_mass`, `initial_plenum_state`, unknown `inhibitedEnds`,
    empty `ric_grains`, unset `.ric` transport sentinel (`0.0`), and bore-taper
    on BATES/Conical (`NotImplementedError`).


## Metamorphic and conservation invariants (physical justification & tolerances)

| Property family | Relation / Invariant | Tolerance / Justification |
| --- | --- | --- |
| Unit conversions | `convert_nozzle` (`erosionCoeff` ×1e12, `slagCoeff` ÷1e6), `convert_propellant` (`m` g/mol → kg/mol, multi-tab lookup, `frozen`/`effective` transport), `cal/(cm²·s)` → `W/m²`, Sutton `m(kV) = k^0.7 m(V)`, ideal-gas/CEA identities | Exact algebraic identities (`rel=1e-11` to `1e-12`). |
| Nonnegative geometric measures | `dx, L_motor, total_propellant_volume > 0`, `0 < D_port <= cell_D_outer`, `0 < A_port <= casting_area`, `D_hyd > 0`, `C_burn >= 0`, `endface_msource >= 0`, monotone port growth under regression, nozzle area/loss/Mach bounds | Exact geometric positivity and monotonicity (`1e-12` FP guard). |
| Axial translation invariance | Integer-cell shift (`+m·dx`, `L_motor + m·dx`, `N + m`) shifts all geometry arrays by `+m` cells; interior sub-cell shift preserves `total_propellant_volume`, `Σ C_burn·dx` (cylindrical), and `Σ endface_msource·dx` (hat-function partition of unity) | `rel=1e-10` to `1e-12`. **Explicit non-invariant:** full coupled `run_simulation` is *not* asserted translation-invariant because Gnielinski entrance length uses `x_from_head` and the igniter/nozzle sit at fixed motor ends. |
| Mass conservation | (1) Bore burnout conservation vs discrete cell mass (`< 0.15%`) and analytical frustum volume (`< 0.5%`, converging `O(1/N²)` for conical); (2) end-face instantaneous conservation across snapped/unsnapped/regressed faces (`< 0.1%`); (3) pyrogen plenum ODE mass conservation with `gas_mass_fraction` split (`< 1.5%`); (4) N-species mass-fraction mixing positivity (`gamma > 1`, `Cp, R, M > 0`); (5) coupled full-burn thin-web `run_simulation` mass balance (`mass_produced` vs `propellant_mass + pyrogen_gas` `< 3%`, `mass_balance_error < 6%`, exact `sum(massflow·dt) == mass_nozzle` and exact pyrogen solid conservation) | Discrete conservation tolerances reflect Euler regression ramp clamp (`F_ACTIVE_MIN = 0.001`), RK4 quadrature, and PISO discrete storage update. |
| Identical-geometry equivalence | (1) BATES `D` ≡ Conical `(D, D)` (arrays & coupled sim bit-for-bit); (2) single inhibited segment ≡ two touching/bonded inhibited sub-segments aligned on a cell edge (cylindrical & conical arrays, and coupled sim); (3) single-tab propellant ≡ split identical multi-tab propellant (burn rate & coupled sim) | Bit-for-bit or `1e-11` FP equivalence when cell layouts and thermo match. |
| Mesh refinement | Geometry refinement `N → 2N → 4N` converges conical frustum discrete mass error monotonically (`O(1/N²)`) and preserves end-face rate `< 0.1%`. Coupled short-window `run_simulation` (`16 → 32 → 64` cells) completes stably without collapse and stays within bounded refinement deltas | Never asserts mesh-independent exact equality across grids; checks physical convergence and bounded differences. |
| Deterministic replay | Repeating `run_simulation` with identical inputs (including fresh object instances) yields bit-for-bit identical trajectories across `forward_plenum`, `head_basket`, `aft_basket`, and opt-in modes (`zn_enabled`, `flame_front_enabled`, `port_mach_cap`) | Exact array equality (`np.testing.assert_array_equal`); `wall_time` excluded. |
| Failure injection | Deliberately injected faults (geometry volume, 10× slag factor, 15% end-face leak, distorted axial shift, 0.01% replay perturbation) must fail with `PropertyFailure` / `AssertionError` and shrink multi-segment examples to 1 cylindrical segment | Proves properties are non-vacuous and shrinking + seed replay work. |

## Running the suite

```bash
# Default deterministic run (pinned seeds)
python -m pytest tests/test_qa01_property_metamorphic.py -q

# Exploratory run with a custom seed
SRM1D_QA01_SEED=123456 python -m pytest tests/test_qa01_property_metamorphic.py -q
```


## Measured local baseline (2026-12-14)

Verified on branch `work/QA-01/cline-qa01` (branched from `ivan/dev` at
`52bb9fe`) with Python 3.10.10, NumPy 1.24.3, Numba 0.57.1, pytest 9.1.1
(macOS x86_64, warm Numba cache):

- `python -m pytest tests/test_qa01_property_metamorphic.py -v`: **43 passed, 0 failed** in 26.17 s (pinned default seeds).
- `SRM1D_QA01_SEED=123456 python -m pytest tests/test_qa01_property_metamorphic.py -q`: **43 passed, 0 failed** in 16.64 s (alternate exploratory seed).
- `SRM1D_OPENMOTOR_PATH=../openMotor-compatible python -m pytest tests/test_geometry.py tests/test_endface_conservation.py tests/test_adapter.py tests/test_propellant_nozzle.py tests/test_solver.py tests/test_simulation_phase3.py tests/test_baseline_runner.py tests/test_igniter_plenum.py tests/test_burn_rate.py tests/test_solid_thermal.py -q`: **172 passed, 0 failed** in 20.70 s (no regressions).


## CI integration (maintainer-added workflow)

Because non-admin agent GitHub App tokens intentionally lack the `workflows`
permission, add the following standalone workflow at
`.github/workflows/qa-property-tests.yml` with maintainer credentials (it runs
without requiring an `openMotor` checkout):

```yaml
name: QA-01 property and metamorphic tests

on: [push, pull_request]

jobs:
  qa01-property-suite:
    runs-on: ubuntu-24.04
    steps:
      - uses: actions/checkout@v7.0.1
      - uses: actions/setup-python@v7.1.0
        with:
          python-version: '3.10'
          cache: pip
          cache-dependency-path: pyproject.toml
      - name: Install test environment
        run: python -m pip install '.[dev]'
      - name: Run QA-01 property, metamorphic, and conservation suite
        run: python -m pytest tests/test_qa01_property_metamorphic.py -q
```


