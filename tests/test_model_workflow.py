"""Exercise the public scientific workflow across the model object boundaries."""

import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest


def test_public_workflow_retains_counts_and_reuses_a_checked_response(tmp_path):
    """Check a complete calculation through the installed public object API.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Isolated execution directory outside the checkout, supplied by pytest.

    Notes
    -----
    The executable example uses a finite-band scale-free spectrum, an
    explicitly uniform source per dln M dz, and user-chosen stripping with
    homologous profile evolution. Its exact incoming expected count is
    0.5*ln(1e10/1e6)*4. Population integration, the mass function, and the joint
    histogram must retain that count; doubling source weights must double it.
    Compiled masses must agree with direct ODE values within the requested
    relative tolerance at the example nodes. This verifies public imports,
    cosmology identities and the composed numerical contracts. It is neither
    a calibration of the example prescriptions nor a global accuracy proof.
    """
    example = Path(__file__).resolve().parents[1] / "scripts" / "model_workflow.py"
    completed = subprocess.run(
        [sys.executable, str(example)],
        cwd=tmp_path,
        check=True,
        capture_output=True,
        text=True,
    )
    result = json.loads(completed.stdout)
    expected = 0.5 * np.log(1e4) * 4.0
    for name in (
        "source_count",
        "population_count",
        "mass_function_integral",
        "joint_histogram_count",
    ):
        assert result[name] == pytest.approx(expected, rel=2e-13)
    assert result["reweighted_count_ratio"] == pytest.approx(2.0, rel=2e-14)
    assert result["max_relative_mass_disagreement"] < 1e-3
    assert result["progenitors_per_ln_mass_at_1e8"] > 0
    for name in ("variance_report", "evolution_report"):
        assert result[name]["passed"]
        assert result[name]["kind"] == "empirical"
