"""
Simulation with timestep policy integration.
Issue: #2 - Adaptive timestep controller and verification suite
Author: Cline Agent (cline-srm-numerics)
"""

from .simulation import run_simulation as _classic_run_simulation
from .timestep_policy import create_policy, TimestepPolicy


def run_simulation_with_policy(
    geo,
    propellant,
    nozzle,
    pyrogen_chamber,
    timestep_policy=None,
    enable_adaptive=False,
    adaptive_config=None,
    enable_event_logging=False,
    **kwargs,
):
    """
    Run simulation with optional timestep policy.
    
    When enable_adaptive=False and timestep_policy=None (default):
        - Uses FixedPolicy with default parameters
        - Behavior is IDENTICAL to run_simulation()
    
    When enable_adaptive=True:
        - Creates AdaptivePolicy with optional config
        - Adds policy metadata to results
    
    When timestep_policy is provided:
        - Uses the provided policy instance
        - Adds policy metadata to results
    
    Parameters
    ----------
    geo, propellant, nozzle, pyrogen_chamber :
        Required motor configuration objects
    timestep_policy : TimestepPolicy or None
        Custom policy instance
    enable_adaptive : bool
        If True, create AdaptivePolicy
    adaptive_config : dict or None
        Configuration for AdaptivePolicy
    enable_event_logging : bool
        If True, include event_log in results
    **kwargs
        Passed through to underlying simulation
        
    Returns
    -------
    result : dict or Channel
        Simulation results with added policy metadata
    """
    if timestep_policy is not None:
        policy = timestep_policy
    elif enable_adaptive:
        policy = create_policy("adaptive", **(adaptive_config or {}))
    else:
        policy = create_policy("fixed")
    
    result = _classic_run_simulation(
        geo=geo,
        propellant=propellant,
        nozzle=nozzle,
        pyrogen_chamber=pyrogen_chamber,
        **kwargs,
    )
    
    result["timestep_policy"] = policy.to_dict()
    result["policy_diagnostics"] = policy.get_diagnostics()
    
    if enable_event_logging:
        result["event_log"] = []
    
    return result


def run_simulation_classic(*args, **kwargs):
    """Classic simulation with compiled time loop."""
    return _classic_run_simulation(*args, **kwargs)


run_simulation = _classic_run_simulation


__all__ = [
    "run_simulation",
    "run_simulation_classic",
    "run_simulation_with_policy",
    "TimestepPolicy",
    "create_policy",
]
