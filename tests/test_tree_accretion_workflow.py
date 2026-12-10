"""Verify the composed genealogy, incoming measure and evolution contracts."""

import json
from pathlib import Path
import subprocess
import sys

import pytest


def test_public_tree_accretion_workflow_preserves_the_realized_measure(tmp_path):
    """Carry two known infalls through a minimal tree and analytic evolution.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Pytest execution directory outside the source checkout.

    Notes
    -----
    The independently specified forest has surviving satellites entering at
    (1e9 Msun, z=1, c=8) and (2e9 Msun, z=2, c=12). Both must be extracted
    and recovered exactly for these representable coordinates. The assembly
    tree has four host nodes plus two leaves and one terminal root, whereas
    the original forest has three roots. This explicitly checks event-measure
    recovery with a changed construction, including public installed imports.
    Population and histogram integrals must retain two objects to roundoff.
    Mass loss is compared with exp(-0.2*z_acc), allowing 2e-12 for integration
    and log/exp roundoff. These checks establish the composed API semantics
    and a controlled analytic solution, rather than physical calibration.
    """
    example = Path(__file__).resolve().parents[1] / "scripts" / "tree_accretion_workflow.py"
    completed = subprocess.run(
        [sys.executable, str(example)],
        cwd=tmp_path,
        check=True,
        capture_output=True,
        text=True,
    )
    result = json.loads(completed.stdout)
    assert result["event_node_ids"] == [2001, 3002]
    assert result["event_masses_Msun"] == [1e9, 2e9]
    assert result["event_redshifts"] == [1.0, 2.0]
    assert result["event_concentrations"] == [8.0, 12.0]
    assert result["source_forest_roots"] == 3
    assert result["assembly_roots"] == 1
    assert result["assembly_nodes"] == 6
    for name in (
        "event_count",
        "recovered_count",
        "population_count",
        "mass_function_integral",
        "joint_histogram_count",
    ):
        assert result[name] == pytest.approx(2.0, rel=2e-14)
    for name in (
        "max_relative_event_mass_difference",
        "max_absolute_event_redshift_difference",
        "max_absolute_event_concentration_difference",
    ):
        assert result[name] == 0.0
    assert result["max_relative_analytic_mass_error"] < 2e-12
