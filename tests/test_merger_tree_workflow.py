"""Check the installed public genealogy workflow and its physical mass budget."""

import json
from pathlib import Path
import subprocess
import sys

import pytest


def test_public_merger_tree_workflow_preserves_mass_and_native_identity(tmp_path):
    """Connect cosmology, variance, EPS, realized trees, host growth and storage.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Isolated working directory supplied by pytest.

    Notes
    -----
    The executable example uses an analytic white-noise variance, an EdS
    barrier and a seeded 1e8 Msun root. It must produce a resolved branching
    tree, preserve its native identity, and close each requested parent mass
    budget to 2e-13 relative rounding tolerance. The host's root mass must
    equal the selected descendant mass. These are end-to-end numerical and
    packaging contracts; the test provides no N-body calibration or prompt-cusp
    formation accuracy claim.
    """
    example = Path(__file__).resolve().parents[1] / "scripts" / "merger_tree_workflow.py"
    completed = subprocess.run(
        [sys.executable, str(example)],
        cwd=tmp_path,
        check=True,
        capture_output=True,
        text=True,
    )
    result = json.loads(completed.stdout)
    assert result["node_count"] > 4
    assert result["internal_split_events"] > 0
    assert result["main_branch_nodes"] >= 2
    assert result["root_mass_msun"] == pytest.approx(1e8, rel=2e-14)
    assert result["host_root_mass_msun"] == result["root_mass_msun"]
    assert result["root_unresolved_mass_msun"] >= 0
    assert result["max_relative_mass_budget_error"] < 2e-13
    assert result["native_roundtrip_identity"] is True
