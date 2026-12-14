# Changelog

All notable user-visible and verification-contract changes to `srm_1d` are
documented in this file.

## [Unreleased]

### Added
- **QA-01 (#17) property-based, metamorphic, and conservation test suite**:
  - Added deterministic seeded property-testing harness, shrinking engine, and
    bounded valid/invalid axial geometry and solver configuration generators in
    `tests/_qa01_generators.py` (`SRM1D_QA01_SEED` override supported).
  - Added fast deterministic pytest suite in
    `tests/test_qa01_property_metamorphic.py` covering unit conversions,
    nonnegative geometric measures, axial translation invariance, mass
    conservation (bore burnout, end-face partition-of-unity, pyrogen plenum
    ODE, N-species mixture, and coupled chamber inventory), identical-geometry
    equivalence, mesh refinement convergence/boundedness, deterministic replay
    across igniter topologies, consistent error behavior on invalid inputs,
    targeted regression fixtures, and failure-injection self-tests.
  - Added documented test contract and ready-to-add standalone CI workflow
    snippet in `docs/qa01_property_test_contract.md` (not committed under
    `.github/workflows/` because non-admin agent credentials intentionally
    lack `workflows` permission).
- Added setup-boundary input validation guards in `build_snapped_geometry`,
  `MotorGeometry.compile_geometry_arrays`, and `run_simulation` so physically
  invalid axial geometries and solver configurations fail deterministically
  with `ValueError` instead of dividing by zero or producing negative/NaN
  measures.
