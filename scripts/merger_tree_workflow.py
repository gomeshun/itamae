"""Generate, navigate and persist a controlled EPS merger-tree realization.

Run with ``python scripts/merger_tree_workflow.py``. The example uses the
analytic white-noise variance S(M,z)=(1e8 Msun/M)/(1+z)^2 and an Einstein-de
Sitter background. Its arbitrary mass scale and Hubble parameter define a
reproducible numerical example; they are separate from any Uchuu calibration.
"""

from __future__ import annotations

import json
from pathlib import Path
import tempfile
from typing import Any

import numpy as np

from itamae import (
    CallableVarianceEvaluator,
    Cosmology,
    CosmologyParameters,
    EPSMergerTreeGenerator,
    ExtendedPressSchechter,
    MassVariance,
    MergerTree,
)


def variance_value(mass: Any, redshift: Any) -> np.ndarray:
    """Evaluate a controlled white-noise variance with EdS linear growth.

    Parameters
    ----------
    mass, redshift : array_like
        Positive mass in Msun and dimensionless redshift, broadcast together.

    Returns
    -------
    numpy.ndarray
        Dimensionless S=(1e8 Msun/M)/(1+z)^2. The normalization mass is an
        example choice, rather than a measured cosmological parameter.
    """
    return 1e8 / np.asarray(mass) / (1 + np.asarray(redshift)) ** 2


def variance_mass_derivative(mass: Any, redshift: Any) -> np.ndarray:
    """Evaluate the exact logarithmic-mass slope for the example EPS rate.

    Parameters
    ----------
    mass, redshift : array_like
        Positive mass in Msun and dimensionless redshift.

    Returns
    -------
    numpy.ndarray
        dS/dln(M)=-S for the controlled white-noise model.
    """
    return -variance_value(mass, redshift)


def variance_redshift_derivative(mass: Any, redshift: Any) -> np.ndarray:
    """Keep the example variance and its growth derivative consistent.

    Parameters
    ----------
    mass, redshift : array_like
        Positive mass in Msun and dimensionless redshift.

    Returns
    -------
    numpy.ndarray
        dS/dz=-2S/(1+z), the derivative of the same analytic variance.
    """
    return -2 * variance_value(mass, redshift) / (1 + np.asarray(redshift))


def run_workflow() -> dict[str, Any]:
    """Exercise the public API from variance through a reproducible tree archive.

    Returns
    -------
    dict
        JSON-compatible node/split counts, relative mass-budget residual,
        main-branch length and exact native-archive identity check.

    Notes
    -----
    A chosen 1e8 Msun root is resolved down to 1e6 Msun, with the unresolved
    integral extending to 1e3 Msun. The explicit seed is 15. Every output
    parent obeys M=sum(M_progenitors)+M_unresolved to rounding precision.
    Nodes on the earliest requested snapshot have boundary=True and their
    earlier budget remains unassigned. The example checks numerical contracts
    and complete API integration, rather than accuracy against an N-body run.
    """
    cosmology = Cosmology(CosmologyParameters(omega_m0=1.0, h=0.7, name="controlled-EdS"))
    variance = MassVariance(
        evaluator=CallableVarianceEvaluator(
            variance_value,
            variance_mass_derivative,
            variance_redshift_derivative,
            identifier="controlled-white-noise-1e8-msun:v1",
        ),
        cosmology_identifier=cosmology.identifier,
    )
    eps = ExtendedPressSchechter(variance, cosmology.collapse_threshold)
    generator = EPSMergerTreeGenerator(eps, mass_resolution=1e6, minimum_mass=1e3)
    tree = generator.generate(1e8, [0.0, 0.2, 0.5, 1.0], rng=15)
    residuals = []
    for halo_id in tree.halo_ids:
        row = tree.row(halo_id)
        if row["boundary"]:
            continue
        resolved = sum(float(tree.row(parent)["mass"]) for parent in tree.progenitors(halo_id))
        residuals.append(
            abs(resolved + row["unresolved_accretion_mass"] - row["mass"]) / row["mass"]
        )
    host = tree.host_mass_history(selection="main_progenitor")
    with tempfile.TemporaryDirectory(prefix="itamae-tree-example-") as temporary:
        path = Path(temporary) / "tree.npz"
        tree.to_npz(path)
        restored = MergerTree.from_npz(path)
    return {
        "model": "controlled white-noise EdS binary EPS",
        "node_count": len(tree),
        "internal_split_events": tree.metadata["numerical_diagnostics"]["split_events"],
        "main_branch_nodes": len(tree.main_branch(selection="main_progenitor")),
        "root_mass_msun": float(tree.row(tree.root_id)["mass"]),
        "host_root_mass_msun": float(host.mass[0]),
        "root_unresolved_mass_msun": float(tree.row(tree.root_id)["unresolved_accretion_mass"]),
        "max_relative_mass_budget_error": max(residuals, default=0.0),
        "native_roundtrip_identity": restored.identifier == tree.identifier,
    }


if __name__ == "__main__":
    print(json.dumps(run_workflow(), indent=2, sort_keys=True))
