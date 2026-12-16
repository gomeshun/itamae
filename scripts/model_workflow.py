"""Run a controlled cosmology-to-population example of the object API.

The spectrum, incoming source, and stripping coefficients are explicitly
chosen mathematical models. They support exact normalization checks and show
precomputation reuse; the example is not a calibrated SASHIMI prediction.
Run after installing the checkout: ``python scripts/model_workflow.py``.
"""

from dataclasses import dataclass
import json

import numpy as np

from itamae import (
    AccuracyTarget,
    CharacteristicSolver,
    ConstantConcentration,
    Cosmology,
    CosmologyParameters,
    EvolutionDomain,
    ExtendedPressSchechter,
    HomologousProfileEvolution,
    HostMassHistory,
    MassRedshiftDomain,
    NFWInitialStructure,
    PowerLawMassLoss,
    PowerSpectrum,
    QuadratureVarianceEvaluator,
    SharpKWindow,
    SubhaloEvolutionModel,
)


def scale_free_power(wavenumber, redshift):
    """Supply a controlled scale-free spectrum with Einstein-de Sitter growth.

    Parameters
    ----------
    wavenumber : numpy.ndarray
        Positive comoving Fourier coordinate in Mpc^-1.
    redshift : numpy.ndarray
        Broadcast nonnegative redshift.

    Returns
    -------
    numpy.ndarray
        ``100 / k**2 / (1+z)**2`` in Mpc^3. The amplitude of 100 Mpc
        is a chosen example coefficient rather than an observational fit.

    Notes
    -----
    With the sharp-k window the finite-band variance has a simple exact
    integral. The chosen matter-only cosmology has growth D(z)=1/(1+z).
    """
    return 100.0 / wavenumber**2 / (1.0 + redshift) ** 2


@dataclass(frozen=True)
class UniformInfall:
    """Select a prescribed number source with an exact finite-domain integral.

    Parameters
    ----------
    rate : float
        Expected incoming count per unit natural log mass and unit redshift.

    Notes
    -----
    The source is deliberately chosen independently of EPS statistics so
    that its count normalization has an analytic reference. Passing it to
    ExtendedPressSchechter exercises the explicit infall-prescription
    boundary. A calibrated physical model implements that same callable
    contract using its chosen EPS-to-infall mapping.
    """

    rate: float

    @property
    def identifier(self):
        """Identify the example's explicitly chosen incoming source.

        Returns
        -------
        str
            Source normalization, including its coordinate measure.
        """
        return f"example-uniform-infall:dN/dlnM/dz={self.rate}"

    def __call__(self, eps, mass, redshift, host_history):
        """Evaluate the chosen rate on source integration nodes.

        Parameters
        ----------
        eps : ExtendedPressSchechter
            Available conditional progenitor statistics. This controlled
            source does not use those statistics to choose its normalization.
        mass, redshift : numpy.ndarray
            Aligned incoming masses in Msun and nonnegative redshifts.
        host_history : HostMassHistory
            Fixed host trajectory associated with the source.

        Returns
        -------
        numpy.ndarray
            Expected count per dln M dz, with the incoming-node shape.
        """
        return np.full(mass.shape, self.rate)


def run_workflow():
    """Compute a reusable variance and two reweighted subhalo populations.

    Returns
    -------
    dict
        Empirical accuracy reports, count-conservation diagnostics, EPS
        abundance at one epoch, and direct/compiled mass disagreement.

    Notes
    -----
    The variance uses direct finite-band sharp-k quadrature before explicit
    compilation. The population retains independent incoming weights while
    reusing a host-conditioned mass response. Histogram normalization and
    doubled source weights have exact algebraic references. Structural
    homology and redshift-coordinate mass loss remain explicit assumptions.
    """
    cosmology = Cosmology(CosmologyParameters(omega_m0=1.0, h=0.7, name="example-EdS"))
    spectrum = PowerSpectrum(
        scale_free_power,
        identifier="example:k^-2;amplitude=100Mpc;EdS-growth",
        cosmology_identifier=cosmology.parameters.identifier,
    )
    variance = cosmology.mass_variance(
        power=spectrum,
        window=SharpKWindow(),
        evaluator=QuadratureVarianceEvaluator(k_min=1e-5, k_max=1e3, n_k=129),
    )
    accuracy = AccuracyTarget(rtol=1e-3, derivative_rtol=1e-2)
    prepared_variance = variance.compile(
        domain=MassRedshiftDomain(1e6, 1e12, 0.0, 4.0, n_mass=17, n_redshift=17),
        accuracy=accuracy,
    )
    host = HostMassHistory(
        redshift=[0.0, 1.0, 2.0, 4.0],
        mass=[1e12, 8e11, 5e11, 2e11],
        cosmology_identifier=cosmology.identifier,
    )
    eps = ExtendedPressSchechter(
        variance=prepared_variance,
        barrier=cosmology.collapse_threshold,
        accretion_model=UniformInfall(0.5),
    )
    progenitors = eps.progenitor_mass_function(1e8, 1.0, descendant_mass=1e12)
    source = eps.subhalo_accretion_history(
        host,
        mass_edges=np.geomspace(1e6, 1e10, 9),
        redshift_edges=np.linspace(0.0, 4.0, 9),
    )
    evolution = SubhaloEvolutionModel(
        cosmology=cosmology,
        initial_structure=NFWInitialStructure(),
        concentration=ConstantConcentration(10.0),
        mass_loss=PowerLawMassLoss(rate=0.25, exponent=0.1),
        profile_evolution=HomologousProfileEvolution(),
        solver=CharacteristicSolver(),
    )
    prepared_evolution = evolution.compile(
        host_history=host,
        domain=EvolutionDomain((1e6, 1e10), (0.0, 4.0), target_redshifts=(0.0, 1.0)),
        accuracy=accuracy,
    )
    direct = evolution.evolve(source, z=0.0)
    population = prepared_evolution.evolve(source, z=0.0)
    second = prepared_evolution.evolve(source.with_weights(2.0 * source.weights), z=0.0)
    dndlnm, edges = population.mass_function(np.geomspace(1e4, 1e11, 41))
    histogram, _, _ = population.vmax_rmax_distribution(
        np.geomspace(0.01, 1000.0, 41), np.geomspace(1e-8, 10.0, 41)
    )
    mass_disagreement = np.max(
        np.abs(population.columns["m_bound"] / direct.columns["m_bound"] - 1.0)
    )
    return {
        "example_kind": "controlled uncalibrated prescriptions",
        "source_nodes": len(source.mass),
        "expected_source_count": 0.5 * np.log(1e10 / 1e6) * 4.0,
        "source_count": source.total_number,
        "population_count": population.total_number,
        "reweighted_count_ratio": second.total_number / population.total_number,
        "mass_function_integral": float(np.sum(dndlnm * np.diff(np.log(edges)))),
        "joint_histogram_count": float(histogram.sum()),
        "progenitors_per_ln_mass_at_1e8": float(progenitors),
        "max_relative_mass_disagreement": float(mass_disagreement),
        "variance_report": prepared_variance.accuracy_report.as_dict(),
        "evolution_report": prepared_evolution.accuracy_report.as_dict(),
    }


def main():
    """Print the reproducible numerical diagnostics of the example workflow.

    Notes
    -----
    JSON output is suitable for automated smoke checks. The example creates
    no external files and its physical choices are stated in this module.
    """
    print(json.dumps(run_workflow(), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
