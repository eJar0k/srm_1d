"""Deterministic tests for PERF-03 kernel fallback & precision equivalence."""

from __future__ import annotations

import numpy as np
import pytest

from srm_1d import solver


def _make_sample_piso_args(N: int = 32):
    rho = np.full(N, 5.0, dtype=np.float64)
    u = np.linspace(0.0, 180.0, N + 1, dtype=np.float64)
    P = np.linspace(4.0e6, 3.6e6, N, dtype=np.float64)
    T = np.full(N, 2750.0, dtype=np.float64)
    A_port = np.full(N, 0.0025, dtype=np.float64)
    D_hyd = np.full(N, 0.056, dtype=np.float64)
    mass_source = np.full(N, 10.0, dtype=np.float64)
    thermal_source = np.full(N, 2.5e7, dtype=np.float64)
    momentum_source = np.zeros(N, dtype=np.float64)
    f_darcy = np.full(N, 0.02, dtype=np.float64)
    gamma_arr = np.full(N, 1.22, dtype=np.float64)
    R_arr = np.full(N, 320.0, dtype=np.float64)
    Cp_arr = np.full(N, 1774.0, dtype=np.float64)
    T_ceiling_arr = np.full(N, 3200.0, dtype=np.float64)
    return (
        rho, u, P, T, A_port, D_hyd,
        mass_source, thermal_source, momentum_source, f_darcy,
        0.005, 2.0e-6, gamma_arr, R_arr, Cp_arr, T_ceiling_arr,
        0.0008, 101325.0, 300.0, N, 0.0,
    )


def test_compute_dt_cfl_numba_matches_python_and_numpy():
    N = 64
    u = np.linspace(-10.0, 210.0, N + 1, dtype=np.float64)
    a_sound = 950.0
    dx = 0.005
    cfl_target = 0.3
    dt_max = 1e-4

    dt_numba = solver.compute_dt_cfl(u, a_sound, dx, N, cfl_target, dt_max)
    max_speed = float(np.max(np.abs(u[:N])) + a_sound)
    dt_numpy = min(cfl_target * dx / max_speed, dt_max)
    assert dt_numba == pytest.approx(dt_numpy, rel=1e-12, abs=1e-15)

    if hasattr(solver.compute_dt_cfl, "py_func"):
        dt_py = solver.compute_dt_cfl.py_func(u, a_sound, dx, N, cfl_target, dt_max)
        assert dt_numba == pytest.approx(dt_py, rel=1e-12, abs=1e-15)


def test_piso_step_numba_matches_python_fallback():
    args_a = _make_sample_piso_args(N=32)
    args_b = tuple(a.copy() if isinstance(a, np.ndarray) else a for a in args_a)

    out_numba = solver.piso_step(*args_a)
    assert len(out_numba) == 4
    for arr in out_numba:
        assert np.all(np.isfinite(arr))

    if hasattr(solver.piso_step, "py_func"):
        out_py = solver.piso_step.py_func(*args_b)
        for arr_n, arr_p in zip(out_numba, out_py):
            np.testing.assert_allclose(arr_n, arr_p, rtol=1e-10, atol=1e-12)
