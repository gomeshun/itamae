"""Connect a controlled membership forest, accretion events and subhalo evolution.

The hand-built forest contains two satellites still present at z=0, each with
an observed first entry into the host. All input masses use M200c in Msun.
The reverse construction supplies a minimal mass-assembly tree. Its event
measure agrees with the source while its topology encodes that new model.
Run after installing the checkout: ``python scripts/tree_accretion_workflow.py``.
"""

import json

import numpy as np

from itamae import (
    AccretionTreeGenerator,
    Cosmology,
    CosmologyParameters,
    HomologousProfileEvolution,
    MergerForest,
    NFWInitialStructure,
    PowerLawMassLoss,
    SubhaloEvolutionModel,
)


def membership_forest(cosmology_identifier):
    """Construct two independently tracked infalls with known membership epochs.

    Parameters
    ----------
    cosmology_identifier : str
        Identity assigned consistently to this example and its evolution model.

    Returns
    -------
    MergerForest
        A four-epoch host and two surviving satellite branches. Their first
        direct memberships occur at (M200c, z, c) = (1e9 Msun, 1, 8) and
        (2e9 Msun, 2, 12). Each has an observed earlier distinct-halo record.

    Notes
    -----
    All masses and concentrations are chosen for bookkeeping checks. Satellite
    tracks after infall specify membership only; their supplied masses are
    separate from the later analytic stripping demonstration. Each terminal
    satellite is its own temporal tree, so extraction uses the full forest.
    """
    redshift = np.asarray([0, 1, 2, 3, 0, 1, 2, 0, 1, 2, 3], dtype=float)
    return MergerForest(
        {
            "halo_id": [1000, 1001, 1002, 1003, 2000, 2001, 2002, 3000, 3001, 3002, 3003],
            "descendant_id": [-1, 1000, 1001, 1002, -1, 2000, 2001, -1, 3000, 3001, 3002],
            "host_id": [-1, -1, -1, -1, 1000, 1001, -1, 1000, 1001, 1002, -1],
            "scale_factor": 1 / (1 + redshift),
            "mass": [1e12, 7e11, 4e11, 2e11, 8e8, 1e9, 1.2e9, 1e9, 1.5e9, 2e9, 2.2e9],
            "main_progenitor": [
                False,
                True,
                True,
                True,
                False,
                True,
                True,
                False,
                True,
                True,
                True,
            ],
            "source_concentration": [np.nan] * 4 + [8.0] * 3 + [12.0] * 4,
        },
        mass_definition="200c",
        cosmology_identifier=cosmology_identifier,
        metadata={"source": "controlled two-survivor membership example"},
    )


def run_workflow():
    """Preserve event counts through conversion and an analytic stripping model.

    Returns
    -------
    dict
        Observed event coordinates, source and reconstructed graph sizes,
        event-measure differences, analytic mass-loss disagreement, and
        integrated population and histogram counts.

    Notes
    -----
    The selected matter-only cosmology and all coefficients are chosen example
    values. With dln(m)/dz=0.2, integration from z_acc to zero gives exactly
    m=m_acc*exp(-0.2*z_acc). NFW structure at infall and homologous profile
    evolution supply the corresponding observable coordinates. The imposed
    host growth can accommodate both event masses with positive residuals.
    Conversions preserve the incoming measure; original satellite survival
    tracks are additional information retained by the original forest.
    """
    cosmology = Cosmology(CosmologyParameters(omega_m0=1.0, h=0.7, name="bridge-example-EdS"))
    forest = membership_forest(cosmology.identifier)
    history = forest.subhalo_accretion_history(
        1000,
        definition="first_infall",
        selection="main_progenitor",
        concentration_column="source_concentration",
    )
    assembly = AccretionTreeGenerator(sampling="counts").generate(history)
    recovered = assembly.subhalo_accretion_history(
        definition="branch_merger",
        selection="main_progenitor",
        concentration_column="source_concentration",
    )
    evolution = SubhaloEvolutionModel(
        cosmology=cosmology,
        initial_structure=NFWInitialStructure(),
        mass_loss=PowerLawMassLoss(rate=0.2),
        profile_evolution=HomologousProfileEvolution(),
    )
    population = evolution.evolve(history, z=0.0)
    expected_mass = history.mass * np.exp(-0.2 * history.redshift)
    mass_function, mass_edges = population.mass_function(np.geomspace(1e7, 1e11, 21))
    histogram, _, _ = population.vmax_rmax_distribution(
        np.geomspace(0.01, 1000, 31), np.geomspace(1e-8, 10, 31)
    )
    return {
        "example_kind": "controlled observed infalls and minimal assembly construction",
        "source_forest_roots": len(forest.root_ids),
        "assembly_roots": len(assembly.root_ids),
        "assembly_nodes": len(assembly),
        "event_node_ids": history.metadata["event_node_ids"],
        "event_masses_Msun": history.mass.tolist(),
        "event_redshifts": history.redshift.tolist(),
        "event_concentrations": history.concentration.tolist(),
        "event_count": history.total_number,
        "recovered_count": recovered.total_number,
        "max_relative_event_mass_difference": float(
            np.max(np.abs(recovered.mass / history.mass - 1))
        ),
        "max_absolute_event_redshift_difference": float(
            np.max(np.abs(recovered.redshift - history.redshift))
        ),
        "max_absolute_event_concentration_difference": float(
            np.max(np.abs(recovered.concentration - history.concentration))
        ),
        "population_count": population.total_number,
        "mass_function_integral": float(np.sum(mass_function * np.diff(np.log(mass_edges)))),
        "joint_histogram_count": float(histogram.sum()),
        "max_relative_analytic_mass_error": float(
            np.max(np.abs(population.columns["m_bound"] / expected_mass - 1))
        ),
    }


def main():
    """Print JSON diagnostics of the example's public conversion workflow.

    Notes
    -----
    The workflow creates no external files and uses a controlled source,
    allowing execution in an installed core-only package environment.
    """
    print(json.dumps(run_workflow(), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
