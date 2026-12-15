#!/usr/bin/env python3
"""Run verification studies using the new timestep policy system."""
from __future__ import annotations
import argparse, json, sys
from datetime import datetime
from pathlib import Path
import numpy as np

SCRIPT_ROOT = Path(__file__).resolve().parents[1]
if str(SCRIPT_ROOT) not in sys.path:
    sys.path.insert(0, str(SCRIPT_ROOT))

from srm_1d.openmotor_adapter import run_from_ric
from srm_1d.verification import NumericalRegressionTest, Tolerance, VerificationSuite
from srm_1d.timestep_policy import create_policy

STARTUP_CFL_LEVELS = (0.3, 0.15, 0.075)
FULL_CFL_LEVELS = (0.3, 0.2, 0.1)
STARTUP_TOLERANCE = 0.01
FULL_TOLERANCE = 0.005
STARTUP_DURATION_S = 0.05

def run_startup_convergence(motor_file, baseline_dir, cfl_levels=STARTUP_CFL_LEVELS):
    baseline_dir.mkdir(p#!/usr/bin/env python3
"""Run verification studies using the new timestep policy system."""
from __futureunning CFL={cfl} ({i+1}/{from __future__ import annotations
import argparse, json, sys
from target=cfl)
        result = run_from_ric(str(motor_file), pyrogfrom pathlib import Path
imp_mimport numpy as np

SCR  
SCRIPT_sults[float(if str(Sresult
        print(f"    Completed")
    comparisons = {}
    all_passed = True
    for i in range(len(cfl_levels) - 1)from srm_1d.verification import NumericalRegressoafrom srm_1d.timestep_policy import create_policy

STARTUP_CFL_LEVELS = (0.3, 0.15, 0  
STARTUP_CFL_LEVELS = (0.3, 0.15, 0.075)
FULL_CP_hFULL_CFL_LEVELS = (0.3, 0.2, 0.1)
STAR.sSTARTUP_TOLERANCE = 0.01
FULL_TO*2FULL_TOLERANCE = 0.005
 =STARTUP_DURATION_S = n(PART1
cat >> /Users/israelcat f = diff_l2 / norm_coarse if norm_coarse > 0 else diff_l2
        comparisons[f"{cfl_fine} vs {cfl_coarse}"] = {"rel_diff": rel_diff, "passed": rel_diff <= STARTUP_TOLERANCE}
        if rel_diff > STARTUP_TOLERANCE:
            all_passed = False
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    baseline_file = baseline_dir / f"startup_{timestamp}.json"
    with open(baseline_file, "w") as f:
        json.dump({"cfl_levels": list(cfl_levels), "comparisons": comparisons, "status": "PASS" if all_passed else "FAIL"}, f, indent=2)
    return {"comparisons": comparisons, "status": "PASS" if all_passed else "FAIL", "file": str(baseline_file)}
