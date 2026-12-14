"""Deterministic property-based testing harness, shrinkers, and bounded
generators for QA-01 (#17).

Zero external dependencies beyond NumPy + standard library so the suite runs
deterministically offline and in CI with ``pip install '.[dev]'``.

Override the base seed for exploratory runs with ``SRM1D_QA01_SEED=<int>``;
CI and default pytest runs use pinned deterministic seeds.
"""

from __future__ import annotations

import copy
import math
import os
from typing import Any, Callable, Iterable, List, Optional, Sequence

import numpy as np

from srm_1d.grain_geometry import (
    GrainSegment,
    MotorGeometry,
    build_snapped_geometry,
    update_cell_geometry,
)
from srm_1d.igniter_plenum import PyrogenChamber
from srm_1d.nozzle import Nozzle
from srm_1d.propellant import Propellant, PropellantTab, Pyrogen


DEFAULT_BASE_SEED = 20261214


def resolve_seed(seed_offset: int = 0) -> int:
    """Return a deterministic seed, honoring ``SRM1D_QA01_SEED`` if set."""
    env_seed = os.environ.get("SRM1D_QA01_SEED")
    base = int(env_seed) if env_seed is not None else DEFAULT_BASE_SEED
    return base + int(seed_offset)


class PropertyFailure(AssertionError):
    """Structured failure reporting preserved seed and shrunk counterexample."""

    def __init__(
        self,
        *,
        property_name: str,
        seed: int,
        example_index: int,
        original_example: Any,
        shrunk_example: Any,
        shrink_steps: int,
        cause: BaseException,
    ) -> None:
        self.property_name = property_name
        self.seed = seed
        self.example_index = example_index
        self.original_example = original_example
        self.shrunk_example = shrunk_example
        self.shrink_steps = shrink_steps
        self.cause = cause
        msg = (
            f"Property '{property_name}' failed on example #{example_index} "
            f"(seed={seed}, shrink_steps={shrink_steps}).\n"
            f"  Minimal counterexample: {shrunk_example!r}\n"
            f"  Original counterexample: {original_example!r}\n"
            f"  Cause ({type(cause).__name__}): {cause}"
        )
        super().__init__(msg)


def check_property(
    *,
    name: str,
    generator: Callable[[np.random.Generator], Any],
    predicate: Callable[[Any], None],
    shrinker: Optional[Callable[[Any], Iterable[Any]]] = None,
    n_examples: int = 25,
    seed: Optional[int] = None,
    seed_offset: int = 0,
    max_shrink_steps: int = 64,
) -> int:
    """Run ``n_examples`` seeded cases and shrink any counterexample.

    ``predicate(example)`` raises ``AssertionError`` (or any exception) when
    violated. Returns the resolved seed for provenance tracking.
    """
    resolved_seed = resolve_seed(seed_offset) if seed is None else int(seed)
    rng = np.random.default_rng(resolved_seed)

    for idx in range(n_examples):
        example = generator(rng)
        try:
            predicate(copy.deepcopy(example))
        except Exception as exc:
            best = example
            best_exc: BaseException = exc
            shrink_steps = 0

            if shrinker is not None:
                while shrink_steps < max_shrink_steps:
                    improved = False
                    for candidate in shrinker(copy.deepcopy(best)):
                        if candidate == best:
                            continue
                        try:
                            predicate(copy.deepcopy(candidate))
                        except Exception as cand_exc:
                            best = candidate
                            best_exc = cand_exc
                            shrink_steps += 1
                            improved = True
                            break
                    if not improved:
                        break

            raise PropertyFailure(
                property_name=name,
                seed=resolved_seed,
                example_index=idx,
                original_example=example,
                shrunk_example=best,
                shrink_steps=shrink_steps,
                cause=best_exc,
            ) from best_exc


# =====================================================================
# Shrinkers for structured specs
# =====================================================================

def _round_sig(value: float, digits: int = 3) -> float:
    if value == 0.0 or not math.isfinite(value):
        return value
    return float(round(value, digits))


def shrink_axial_geometry_spec(spec: dict) -> List[dict]:
    """Deterministic shrink candidates for a valid snapped geometry spec."""
    candidates: List[dict] = []
    segs = spec["segments_spec"]

    if len(segs) > 1:
        candidates.append({**spec, "segments_spec": [copy.deepcopy(segs[0])]})
        candidates.append({**spec, "segments_spec": [copy.deepcopy(segs[-1])]})
        candidates.append({**spec, "segments_spec": copy.deepcopy(segs[:-1])})
        candidates.append({**spec, "segments_spec": copy.deepcopy(segs[1:])})

    tc = int(spec["target_propellant_cells"])
    if tc > 24:
        candidates.append({**spec, "target_propellant_cells": max(24, tc // 2)})

    for i, s in enumerate(segs):
        if abs(s["D_bore_aft"] - s["D_bore_fwd"]) > 1e-12:
            new_segs = copy.deepcopy(segs)
            new_segs[i]["D_bore_aft"] = new_segs[i]["D_bore_fwd"]
            candidates.append({**spec, "segments_spec": new_segs})

    for i, s in enumerate(segs):
        if s.get("gap_after", 0.0) > 0.0:
            new_segs = copy.deepcopy(segs)
            new_segs[i]["gap_after"] = 0.0
            candidates.append({**spec, "segments_spec": new_segs})

    for i, s in enumerate(segs):
        if s.get("inhibit_fwd", False) or s.get("inhibit_aft", False):
            new_segs = copy.deepcopy(segs)
            new_segs[i]["inhibit_fwd"] = False
            new_segs[i]["inhibit_aft"] = False
            candidates.append({**spec, "segments_spec": new_segs})

    rounded_outer = _round_sig(spec["D_outer"], 3)
    rounded_segs = copy.deepcopy(segs)
    changed = abs(rounded_outer - spec["D_outer"]) > 1e-12
    for s in rounded_segs:
        for key in ("length", "D_bore_fwd", "D_bore_aft", "gap_after"):
            if key in s:
                rv = _round_sig(s[key], 3)
                if key in ("D_bore_fwd", "D_bore_aft"):
                    rv = min(max(rv, 0.25 * rounded_outer), 0.70 * rounded_outer)
                elif key == "length":
                    rv = max(rv, 0.06)
                elif key == "gap_after":
                    rv = max(rv, 0.0)
                if abs(rv - s[key]) > 1e-12:
                    s[key] = rv
                    changed = True
    if changed:
        candidates.append({
            **spec,
            "D_outer": rounded_outer,
            "segments_spec": rounded_segs,
        })

    return candidates


def shrink_unsnapped_geometry_spec(spec: dict) -> List[dict]:
    """Shrink candidates for an unsnapped ``MotorGeometry`` layout spec."""
    candidates: List[dict] = []
    segs = spec["segments"]
    if len(segs) > 1:
        for keep in ([segs[0]], [segs[-1]], segs[:-1], segs[1:]):
            candidates.append({**spec, "segments": copy.deepcopy(keep)})
    # Keep N_cells high enough that inter-segment gaps remain resolved (> 1.5*dx)
    min_gap = None
    for k in range(len(segs) - 1):
        g = segs[k + 1]["x_start"] - (segs[k]["x_start"] + segs[k]["length"])
        min_gap = g if min_gap is None else min(min_gap, g)
    min_n = 23
    if min_gap is not None and min_gap > 0.0:
        min_n = max(min_n, int(math.ceil(1.6 * spec["L_motor"] / min_gap)))
    if spec["N_cells"] > min_n:
        candidates.append({**spec, "N_cells": max(min_n, spec["N_cells"] // 2)})
    for i, s in enumerate(segs):
        if abs(s["D_bore_aft"] - s["D_bore_fwd"]) > 1e-12:
            new_segs = copy.deepcopy(segs)
            new_segs[i]["D_bore_aft"] = new_segs[i]["D_bore_fwd"]
            candidates.append({**spec, "segments": new_segs})
    return candidates


def shrink_flat_dict(spec: dict) -> List[dict]:
    """Generic numeric shrinker for flat parameter dictionaries."""
    candidates: List[dict] = []
    for key, val in spec.items():
        if isinstance(val, bool):
            continue
        if isinstance(val, int) and val > 1:
            candidates.append({**spec, key: max(1, val // 2)})
        elif isinstance(val, float) and math.isfinite(val):
            rv = _round_sig(val, 3)
            if abs(rv - val) > 1e-15 and (val == 0.0 or rv != 0.0):
                candidates.append({**spec, key: rv})
    return candidates


    return resolved_seed



# =====================================================================
# Bounded VALID generators
# =====================================================================

def gen_valid_axial_geometry_spec(
    rng: np.random.Generator,
    *,
    min_segments: int = 1,
    max_segments: int = 4,
    allow_conical: bool = True,
    allow_gaps: bool = True,
    min_cells: int = 24,
    max_cells: int = 80,
) -> dict:
    """Generate a physically valid snapped axial geometry specification."""
    n_seg = int(rng.integers(min_segments, max_segments + 1))
    D_outer = float(rng.uniform(0.045, 0.140))
    segments_spec = []
    for k in range(n_seg):
        D_fwd = float(rng.uniform(0.28 * D_outer, 0.65 * D_outer))
        if allow_conical and bool(rng.integers(0, 2)):
            D_aft = float(rng.uniform(0.28 * D_outer, 0.65 * D_outer))
        else:
            D_aft = D_fwd
        length = float(rng.uniform(0.08, 0.28))
        inhibit_fwd = bool(rng.integers(0, 2))
        inhibit_aft = bool(rng.integers(0, 2))
        if allow_gaps and k < n_seg - 1 and bool(rng.integers(0, 2)):
            gap_after = float(rng.uniform(0.005, 0.020))
        else:
            gap_after = 0.0
        segments_spec.append({
            "D_bore_fwd": D_fwd,
            "D_bore_aft": D_aft,
            "length": length,
            "gap_after": gap_after,
            "inhibit_fwd": inhibit_fwd,
            "inhibit_aft": inhibit_aft,
        })
    target_cells = int(rng.integers(min_cells, max_cells + 1))
    return {
        "D_outer": D_outer,
        "segments_spec": segments_spec,
        "target_propellant_cells": target_cells,
    }


def build_geo_from_spec(spec: dict) -> MotorGeometry:
    """Build a ``MotorGeometry`` from a snapped geometry spec dict."""
    return build_snapped_geometry(
        copy.deepcopy(spec["segments_spec"]),
        D_outer=spec["D_outer"],
        target_propellant_cells=spec["target_propellant_cells"],
    )


def gen_valid_unsnapped_geometry_spec(
    rng: np.random.Generator,
    *,
    min_segments: int = 1,
    max_segments: int = 3,
    allow_conical: bool = True,
) -> dict:
    """Generate a valid unsnapped ``MotorGeometry`` with explicit buffer margins
    and Nyquist-resolved inter-segment gaps (``gap >= 1.6 * dx`` so no single
    cell straddles two distinct segments).
    """
    n_seg = int(rng.integers(min_segments, max_segments + 1))
    D_outer = float(rng.uniform(0.050, 0.130))
    n_cells = int(rng.choice([53, 67, 79, 97, 113]))
    lead = float(rng.uniform(0.035, 0.070))
    cursor = lead
    segments = []
    gaps = []
    for k in range(n_seg):
        D_fwd = float(rng.uniform(0.30 * D_outer, 0.65 * D_outer))
        D_aft = (
            float(rng.uniform(0.30 * D_outer, 0.65 * D_outer))
            if (allow_conical and bool(rng.integers(0, 2)))
            else D_fwd
        )
        length = float(rng.uniform(0.08, 0.20))
        segments.append({
            "x_start": cursor,
            "length": length,
            "D_bore_fwd": D_fwd,
            "D_bore_aft": D_aft,
            "inhibit_fwd": bool(rng.integers(0, 2)),
            "inhibit_aft": bool(rng.integers(0, 2)),
        })
        cursor += length
        if k < n_seg - 1:
            g = float(rng.uniform(0.022, 0.036))
            gaps.append(g)
            cursor += g
    trail = float(rng.uniform(0.035, 0.070))
    L_motor = cursor + trail
    if gaps:
        min_gap = min(gaps)
        min_required = int(math.ceil(1.6 * L_motor / min_gap))
        if n_cells < min_required:
            n_cells = min_required | 1  # keep odd so faces stay unsnapped
    return {
        "L_motor": L_motor,
        "D_outer": D_outer,
        "N_cells": n_cells,
        "segments": segments,
    }


def build_unsnapped_geo(spec: dict) -> MotorGeometry:
    """Build an unsnapped ``MotorGeometry`` from a layout spec dict."""
    D_outer = spec["D_outer"]
    segs = [
        GrainSegment(
            x_start=s["x_start"],
            length=s["length"],
            D_bore_fwd=s["D_bore_fwd"],
            D_bore_aft=s["D_bore_aft"],
            D_outer=D_outer,
            inhibit_fwd=s["inhibit_fwd"],
            inhibit_aft=s["inhibit_aft"],
        )
        for s in spec["segments"]
    ]
    return MotorGeometry(
        L_motor=spec["L_motor"],
        D_outer=D_outer,
        segments=segs,
        N_cells=spec["N_cells"],
    )


def gen_valid_ric_nozzle(rng: np.random.Generator) -> dict:
    """Generate a physically valid openMotor ``nozzle`` dict."""
    throat = float(rng.uniform(0.008, 0.050))
    expansion_diam_ratio = float(rng.uniform(1.2, 3.5))
    return {
        "throat": throat,
        "exit": throat * expansion_diam_ratio,
        "efficiency": float(rng.uniform(0.85, 1.0)),
        "divAngle": float(rng.uniform(0.0, 25.0)),
        "convAngle": float(rng.uniform(20.0, 60.0)),
        "throatLength": float(rng.uniform(0.0, 0.6 * throat)),
        "erosionCoeff": float(rng.uniform(0.0, 5.0e-10)),
        "slagCoeff": float(rng.uniform(0.0, 5.0e-3)),
    }


def gen_valid_ric_propellant(
    rng: np.random.Generator, *, max_tabs: int = 3
) -> dict:
    """Generate a physically valid openMotor v0.7.0 ``propellant`` dict."""
    n_tabs = int(rng.integers(1, max_tabs + 1))
    edges = np.linspace(0.0, 2.0e7, n_tabs + 1)
    mu = float(rng.uniform(4.0e-5, 1.2e-4))
    k_frozen = float(rng.uniform(0.20, 0.50))
    cp_frozen = float(rng.uniform(1500.0, 2400.0))
    k_eff = k_frozen * float(rng.uniform(1.1, 1.9))
    cp_eff = cp_frozen * float(rng.uniform(1.05, 1.45))

    tabs = []
    for t_idx in range(n_tabs):
        tabs.append({
            "minPressure": float(edges[t_idx]),
            "maxPressure": float(edges[t_idx + 1]),
            "a": float(rng.uniform(1.0e-5, 8.0e-5)),
            "n": float(rng.uniform(0.20, 0.65)),
            "k": float(rng.uniform(1.14, 1.35)),
            "t": float(rng.uniform(2000.0, 3400.0)),
            "m": float(rng.uniform(19.0, 34.0)),
            "mu": mu,
            "kThermalFrozen": k_frozen,
            "cpFrozen": cp_frozen,
            "kThermalEffective": k_eff,
            "cpEffective": cp_eff,
        })
    return {
        "name": f"qa01_prop_{n_tabs}tab",
        "density": float(rng.uniform(1400.0, 1900.0)),
        "transportVariant": str(rng.choice(["frozen", "effective"])),
        "tabs": tabs,
    }


def gen_valid_propellant(rng: np.random.Generator) -> Propellant:
    """Generate a valid ``Propellant`` object directly."""
    gamma = float(rng.uniform(1.15, 1.32))
    mw = float(rng.uniform(0.020, 0.032))
    T_flame = float(rng.uniform(2200.0, 3300.0))
    a = float(rng.uniform(2.0e-5, 7.0e-5))
    n = float(rng.uniform(0.25, 0.55))
    return Propellant(
        name="qa01-valid-prop",
        tabs=[
            PropellantTab(
                min_pressure=0.0,
                max_pressure=20.0e6,
                a=a,
                n=n,
                gamma=gamma,
                T_flame=T_flame,
                molecular_weight=mw,
            )
        ],
        rho_propellant=float(rng.uniform(1450.0, 1850.0)),
        Cps=float(rng.uniform(1200.0, 1800.0)),
        T_surface=float(rng.uniform(750.0, 1100.0)),
        T_initial=float(rng.uniform(280.0, 310.0)),
        mu_gas=float(rng.uniform(5.0e-5, 1.0e-4)),
        k_gas=float(rng.uniform(0.25, 0.55)),
        Cp_gas=float(rng.uniform(1700.0, 2500.0)),
        k_solid=float(rng.uniform(0.20, 0.45)),
        radiation_emissivity=0.0,
    )


def gen_valid_pyrogen_chamber(
    rng: np.random.Generator,
    *,
    topologies: Sequence[str] = ("forward_plenum", "head_basket", "aft_basket"),
) -> PyrogenChamber:
    """Generate a physically valid ``PyrogenChamber``."""
    pyro = Pyrogen(
        name="qa01-pyro",
        a=float(rng.uniform(2.0e-5, 5.0e-5)),
        n=float(rng.uniform(0.35, 0.60)),
        rho=float(rng.uniform(1500.0, 1900.0)),
        T_flame=float(rng.uniform(2400.0, 3200.0)),
        M=float(rng.uniform(0.024, 0.036)),
        gamma=float(rng.uniform(1.18, 1.32)),
        impetus_W=5000.0,
        heat_flux_cal_cm2_s=float(rng.uniform(40.0, 120.0)),
        gas_mass_fraction=float(rng.uniform(0.65, 1.0)),
        kappa_jet=float(rng.choice([0.0, 4.0, 8.0])),
    )
    mass = float(rng.uniform(0.0015, 0.006))
    return PyrogenChamber(
        pyrogen=pyro,
        m_pyrogen_initial=mass,
        A_burn_initial=float(rng.uniform(3.0e-4, 1.2e-3)),
        A_throat=float(rng.uniform(1.0e-5, 4.0e-5)),
        V_plenum=float(rng.uniform(2.0e-6, 8.0e-6)),
        burn_law=str(rng.choice(["0d", "end_burning"])),
        injection_topology=str(rng.choice(list(topologies))),
        basket_fill_fraction=float(rng.uniform(0.3, 0.8)),
        pellet_packing_fraction=float(rng.uniform(0.45, 0.75)),
    )


def make_fast_valid_sim_case(
    rng: np.random.Generator,
    *,
    target_cells: int = 16,
    t_max: float = 0.006,
    topology: str = "forward_plenum",
) -> dict:
    """Build a compact, fast, numerically well-conditioned simulation case."""
    D_outer = float(rng.uniform(0.055, 0.080))
    D_bore = float(rng.uniform(0.42 * D_outer, 0.56 * D_outer))
    length = float(rng.uniform(0.11, 0.18))
    geo = build_snapped_geometry(
        [{
            "D_bore_fwd": D_bore,
            "D_bore_aft": D_bore,
            "length": length,
            "inhibit_fwd": True,
            "inhibit_aft": True,
        }],
        D_outer=D_outer,
        target_propellant_cells=target_cells,
    )
    D_throat = float(rng.uniform(0.32 * D_bore, 0.45 * D_bore))
    nozzle = Nozzle(D_throat=D_throat, D_exit=2.0 * D_throat, efficiency=0.95)
    prop = gen_valid_propellant(rng)
    pyro = Pyrogen(
        name="qa01-fast-pyro",
        a=3.0e-5,
        n=0.5,
        rho=1700.0,
        T_flame=2800.0,
        M=0.030,
        gamma=1.25,
        impetus_W=5000.0,
        heat_flux_cal_cm2_s=69.4,
        gas_mass_fraction=0.85,
    )
    chamber = PyrogenChamber(
        pyrogen=pyro,
        m_pyrogen_initial=0.0025,
        A_burn_initial=5.0e-4,
        A_throat=2.0e-5,
        V_plenum=3.0e-6,
        burn_law="end_burning",
        injection_topology=topology,
    )
    kwargs = {
        "T_ignition": float(rng.uniform(320.0, 500.0)),
        "t_max": t_max,
        "P_cutoff": 1.0,
        "cfl_target": 0.3,
        "dt_max": 2.5e-5,
        "burn_update_interval": 2,
        "geometry_update_interval": 2,
        "snapshot_interval": t_max / 3.0,
        "history_capacity": 10_000,
        "verbose": False,
    }
    return {
        "geo": geo,
        "propellant": prop,
        "nozzle": nozzle,
        "pyrogen_chamber": chamber,
        "kwargs": kwargs,
    }


# =====================================================================
# Bounded INVALID generators (for consistent error-behavior testing)
# =====================================================================

def gen_invalid_axial_geometry_case(rng: np.random.Generator) -> dict:
    """Generate a physically invalid snapped geometry call and expected error."""
    base = gen_valid_axial_geometry_spec(rng, min_segments=1, max_segments=2)
    mode = str(rng.choice([
        "empty_segments",
        "nonpositive_D_outer",
        "nan_D_outer",
        "nonpositive_target_cells",
        "bool_target_cells",
        "nonpositive_length",
        "nan_length",
        "negative_gap",
        "bore_exceeds_outer_fwd",
        "bore_exceeds_outer_aft",
        "nonpositive_bore_fwd",
        "nan_bore_aft",
        "missing_bore_fwd",
    ]))

    if mode == "empty_segments":
        return {**base, "segments_spec": [], "mode": mode, "expected": ValueError}
    if mode == "nonpositive_D_outer":
        return {**base, "D_outer": float(rng.choice([0.0, -0.05])), "mode": mode, "expected": ValueError}
    if mode == "nan_D_outer":
        return {**base, "D_outer": float(rng.choice([np.nan, np.inf, -np.inf])), "mode": mode, "expected": ValueError}
    if mode == "nonpositive_target_cells":
        return {**base, "target_propellant_cells": int(rng.choice([0, -5])), "mode": mode, "expected": ValueError}
    if mode == "bool_target_cells":
        return {**base, "target_propellant_cells": True, "mode": mode, "expected": ValueError}
    if mode == "nonpositive_length":
        base["segments_spec"][0]["length"] = float(rng.choice([0.0, -0.1]))
        return {**base, "mode": mode, "expected": ValueError}
    if mode == "nan_length":
        base["segments_spec"][0]["length"] = float(rng.choice([np.nan, np.inf]))
        return {**base, "mode": mode, "expected": ValueError}
    if mode == "negative_gap":
        base["segments_spec"][0]["gap_after"] = -float(rng.uniform(1e-4, 0.02))
        return {**base, "mode": mode, "expected": ValueError}
    if mode == "bore_exceeds_outer_fwd":
        base["segments_spec"][0]["D_bore_fwd"] = base["D_outer"] * float(rng.uniform(1.05, 1.5))
        return {**base, "mode": mode, "expected": ValueError}
    if mode == "bore_exceeds_outer_aft":
        base["segments_spec"][0]["D_bore_aft"] = base["D_outer"] * float(rng.uniform(1.05, 1.5))
        return {**base, "mode": mode, "expected": ValueError}
    if mode == "nonpositive_bore_fwd":
        base["segments_spec"][0]["D_bore_fwd"] = float(rng.choice([0.0, -0.01]))
        return {**base, "mode": mode, "expected": ValueError}
    if mode == "nan_bore_aft":
        base["segments_spec"][0]["D_bore_aft"] = float(rng.choice([np.nan, np.inf]))
        return {**base, "mode": mode, "expected": ValueError}
    del base["segments_spec"][0]["D_bore_fwd"]
    return {**base, "mode": mode, "expected": KeyError}


def gen_invalid_pyrogen_chamber_case(rng: np.random.Generator) -> dict:
    """Generate an invalid ``PyrogenChamber`` constructor kwarg dict."""
    base = {
        "m_pyrogen_initial": 0.003,
        "A_burn_initial": 5.0e-4,
        "A_throat": 2.0e-5,
        "V_plenum": 3.0e-6,
        "burn_law": "0d",
        "injection_topology": "forward_plenum",
        "basket_fill_fraction": 0.5,
        "pellet_packing_fraction": 0.6,
    }
    mode = str(rng.choice([
        "nonpositive_mass",
        "negative_burn_area",
        "negative_throat",
        "nonpositive_volume",
        "bad_burn_law",
        "bad_topology",
        "bad_basket_fill",
        "bad_pellet_packing",
    ]))
    if mode == "nonpositive_mass":
        base["m_pyrogen_initial"] = float(rng.choice([0.0, -0.002]))
    elif mode == "negative_burn_area":
        base["A_burn_initial"] = -float(rng.uniform(1e-5, 1e-3))
    elif mode == "negative_throat":
        base["A_throat"] = -float(rng.uniform(1e-6, 1e-4))
    elif mode == "nonpositive_volume":
        base["V_plenum"] = float(rng.choice([0.0, -1e-6]))
    elif mode == "bad_burn_law":
        base["burn_law"] = "invalid_law"
    elif mode == "bad_topology":
        base["injection_topology"] = "side_vent"
    elif mode == "bad_basket_fill":
        base["basket_fill_fraction"] = float(rng.choice([0.0, -0.1, 1.2]))
    elif mode == "bad_pellet_packing":
        base["pellet_packing_fraction"] = float(rng.choice([0.0, -0.2, 1.05]))
    return {"mode": mode, "kwargs": base, "expected": ValueError}


def gen_invalid_solver_config_case(rng: np.random.Generator) -> dict:
    """Generate a physically invalid ``run_simulation`` configuration override."""
    mode = str(rng.choice([
        "none_pyrogen_chamber",
        "nonpositive_P_ambient",
        "nan_P_ambient",
        "negative_P_cutoff",
        "nonpositive_cfl_target",
        "nonpositive_dt_max",
        "nonpositive_t_max",
        "negative_roughness",
        "negative_port_mach_cap",
        "negative_source_cfl_factor",
        "nonpositive_T_ignition",
        "nonpositive_snapshot_interval",
        "nonpositive_ambient_temperature",
        "nonpositive_initial_gas_temperature",
        "invalid_pressure_floor",
        "invalid_momentum_fraction",
        "nonpositive_burn_update_interval",
        "nonpositive_geometry_update_interval",
        "nonpositive_history_capacity",
        "nonpositive_diagnostic_history_capacity",
        "missing_pyrogen_heat_flux",
    ]))
    overrides: dict = {}
    clear_pyrogen_flux = False
    drop_chamber = False

    if mode == "none_pyrogen_chamber":
        drop_chamber = True
    elif mode == "nonpositive_P_ambient":
        overrides["P_ambient"] = float(rng.choice([0.0, -101325.0]))
    elif mode == "nan_P_ambient":
        overrides["P_ambient"] = float(rng.choice([np.nan, np.inf]))
    elif mode == "negative_P_cutoff":
        overrides["P_cutoff"] = -float(rng.uniform(1.0, 1e5))
    elif mode == "nonpositive_cfl_target":
        overrides["cfl_target"] = float(rng.choice([0.0, -0.2, np.nan]))
    elif mode == "nonpositive_dt_max":
        overrides["dt_max"] = float(rng.choice([0.0, -1e-4, np.inf]))
    elif mode == "nonpositive_t_max":
        overrides["t_max"] = float(rng.choice([0.0, -0.01, np.nan]))
    elif mode == "negative_roughness":
        overrides["roughness"] = float(rng.choice([-1e-5, np.nan]))
    elif mode == "negative_port_mach_cap":
        overrides["port_mach_cap"] = float(rng.choice([-0.5, np.nan]))
    elif mode == "negative_source_cfl_factor":
        overrides["source_cfl_factor"] = float(rng.choice([-0.05, np.nan]))
    elif mode == "nonpositive_T_ignition":
        overrides["T_ignition"] = float(rng.choice([0.0, -300.0, np.nan]))
    elif mode == "nonpositive_snapshot_interval":
        overrides["snapshot_interval"] = float(rng.choice([0.0, -0.1, np.nan]))
    elif mode == "nonpositive_ambient_temperature":
        overrides["ambient_temperature"] = float(rng.choice([0.0, -10.0, np.nan]))
    elif mode == "nonpositive_initial_gas_temperature":
        overrides["initial_gas_temperature"] = float(rng.choice([0.0, -250.0, np.inf]))
    elif mode == "invalid_pressure_floor":
        overrides["pressure_floor_pa"] = float(rng.choice([0.0, -50.0, np.nan, np.inf]))
    elif mode == "invalid_momentum_fraction":
        overrides["igniter_axial_momentum_fraction"] = float(rng.choice([-0.1, 1.1, np.nan]))
    elif mode == "nonpositive_burn_update_interval":
        overrides["burn_update_interval"] = int(rng.choice([0, -2]))
    elif mode == "nonpositive_geometry_update_interval":
        overrides["geometry_update_interval"] = int(rng.choice([0, -3]))
    elif mode == "nonpositive_history_capacity":
        overrides["history_capacity"] = int(rng.choice([0, -10]))
    elif mode == "nonpositive_diagnostic_history_capacity":
        overrides["diagnostic_history_capacity"] = int(rng.choice([0, -5]))
    elif mode == "missing_pyrogen_heat_flux":
        clear_pyrogen_flux = True

    return {
        "mode": mode,
        "overrides": overrides,
        "drop_chamber": drop_chamber,
        "clear_pyrogen_flux": clear_pyrogen_flux,
        "expected": ValueError,
    }


def evaluate_geometry_state(
    geo: MotorGeometry,
    prop: Propellant,
    *,
    P_ref: float = 3.0e6,
    regress_frac: float = 0.0,
    endface_reg_frac: float = 0.0,
) -> dict:
    """Compile ``geo``, apply optional regression fractions, and run
    ``update_cell_geometry`` once.
    """
    ga = geo.compile_geometry_arrays()
    N = ga["N"]
    dx = ga["dx"]
    regress = ga["regress"].copy()
    if regress_frac > 0.0:
        grain_mask = ga["cell_segment_id"] >= 0
        regress[grain_mask] = regress_frac * ga["cell_wall_web"][grain_mask]

    seg_fwd_reg = ga["seg_fwd_regression"].copy()
    seg_aft_reg = ga["seg_aft_regression"].copy()
    if endface_reg_frac > 0.0:
        for k in range(ga["N_seg"]):
            if not ga["seg_inhibit_fwd"][k]:
                seg_fwd_reg[k] = endface_reg_frac * ga["seg_length"][k]
            if not ga["seg_inhibit_aft"][k]:
                seg_aft_reg[k] = endface_reg_frac * ga["seg_length"][k]

    D_port = ga["D_port"].copy()
    A_port = np.zeros(N)
    C_burn = np.zeros(N)
    D_hyd = np.zeros(N)
    is_grain = np.zeros(N, dtype=np.bool_)
    endface_msource = np.zeros(N)
    cell_seg_id = ga["cell_segment_id"].copy()
    P = np.full(N, P_ref)

    update_cell_geometry(
        regress, D_port, ga["x_centers"], dx, N, ga["N_seg"], ga["cell_D_outer"],
        ga["seg_x_start"], ga["seg_length"],
        seg_fwd_reg, seg_aft_reg,
        ga["seg_inhibit_fwd"], ga["seg_inhibit_aft"],
        cell_seg_id, P, prop.rho_propellant,
        *prop.tab_arrays(), len(prop.tabs),
        A_port, C_burn, D_hyd, is_grain, endface_msource,
        ga["cell_D_bore_init"], ga["cell_wall_web"],
        ga["cell_segment_type"], ga["cell_fmm_idx"],
        ga["fmm_offset"], ga["fmm_reg_flat"],
        ga["fmm_perim_flat"], ga["fmm_port_flat"],
    )

    return {
        "ga": ga,
        "dx": dx,
        "N": N,
        "regress": regress,
        "seg_fwd_reg": seg_fwd_reg,
        "seg_aft_reg": seg_aft_reg,
        "D_port": D_port,
        "A_port": A_port,
        "C_burn": C_burn,
        "D_hyd": D_hyd,
        "is_grain": is_grain,
        "endface_msource": endface_msource,
        "cell_segment_id": cell_seg_id,
    }


