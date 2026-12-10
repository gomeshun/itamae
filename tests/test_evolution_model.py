"""Scientific contracts for source-independent subhalo response compilation."""

from dataclasses import replace

import numpy as np
import pytest

from itamae.accretion import HostMassHistory, SubhaloAccretionHistory
from itamae.compilation import AccuracyTarget, dependency_key
from itamae.cosmology import NativeFlatLCDM
from itamae.evolution import (
    BoundMassThreshold,
    CharacteristicSolver,
    ConstantConcentration,
    EvolutionDomain,
    HomologousProfileEvolution,
    NFWInitialStructure,
    PowerLawMassLoss,
    SubhaloEvolutionModel,
)
from itamae.halo.nfw import nfw_mass_function


def _host(cosmology, mass=1e12):
    """Construct a controlled constant host for analytic mass-loss comparisons.

    Parameters
    ----------
    cosmology : object
        Cosmology identity associated with the input masses.
    mass : float, optional
        Constant ``M200c`` host mass in Msun.

    Returns
    -------
    HostMassHistory
        Immutable host covering redshifts zero through four.

    Notes
    -----
    The fixed host isolates mass-law integration from host-growth interpolation;
    it is a controlled test setup rather than an empirical halo history.
    """
    return HostMassHistory([0.0, 4.0], [mass, mass], cosmology_identifier=cosmology.identifier)


def _model(cosmology, *, law=None, **kwargs):
    """Compose explicit NFW and homologous prescriptions for solver comparisons.

    Parameters
    ----------
    cosmology : object
        Cosmology supplying critical density in canonical units.
    law : object, optional
        Explicit log-mass law. The default coefficient 0.25 is a controlled
        analytic test value with no literature calibration.
    **kwargs : dict
        Additional or replacement named evolution-model settings.

    Returns
    -------
    SubhaloEvolutionModel
        Reusable model with explicit physical assumptions.

    Notes
    -----
    Its predictions are used to test composition and mass/number identities;
    they cannot establish that homologous stripping describes simulated halos.
    """
    settings = dict(
        cosmology=cosmology,
        mass_loss=PowerLawMassLoss(0.25) if law is None else law,
        initial_structure=NFWInitialStructure(),
        profile_evolution=HomologousProfileEvolution(),
        concentration=ConstantConcentration(8.0),
    )
    settings.update(kwargs)
    return SubhaloEvolutionModel(**settings)


class _CountingLaw:
    """Observe whether reusable response evaluation invokes physical integration.

    Parameters
    ----------
    rate : float
        Constant ``d ln(m)/dz`` used for an independent exponential solution.

    Notes
    -----
    The counter records work but does not change the equation. ``state_key``
    therefore includes the rate and deliberately excludes the call count.
    """

    def __init__(self, rate):
        """Set a controlled equation and start its evaluation counter.

        Parameters
        ----------
        rate : float
            Nonnegative logarithmic mass derivative per redshift.
        """
        self.rate = rate
        self.calls = 0

    def state_key(self):
        """Expose physical state for detecting stale precomputed responses.

        Returns
        -------
        tuple
            The rate, whose mutation changes the physical equation.
        """
        return (self.rate,)

    def __call__(self, mass, redshift, host_mass, cosmology):
        """Count and evaluate an abundance-independent mass-loss derivative.

        Parameters
        ----------
        mass : array_like
            Bound mass in Msun; sets the response shape.
        redshift : float
            Integration epoch.
        host_mass : float
            Host mass in Msun, irrelevant to this controlled law.
        cosmology : object
            Fixed model cosmology, irrelevant to this controlled law.

        Returns
        -------
        numpy.ndarray
            Constant derivative with the bound-mass shape.
        """
        self.calls += 1
        return np.full(np.shape(mass), self.rate)


class _StateKeySolver:
    """Supply numerical mass transport with a dependency key as its sole identity.

    Notes
    -----
    The characteristic algorithm and its state declaration are shared with the
    built-in solver, while this independent provider exposes no ``identifier``.
    Three-by-three tables limit work for the constant-rate analytic comparison;
    local ODE tolerances control integration rather than physical calibration.
    Both direct transport and compilation must preserve this provider's
    declared numerical identity in the resulting population provenance.
    """

    method = "DOP853"
    rtol = 1e-9
    atol = 1e-11
    n_mass = 3
    n_redshift = 3
    max_refinements = 0
    state_key = CharacteristicSolver.state_key
    log_retention = CharacteristicSolver.log_retention
    compile = CharacteristicSolver.compile


def test_direct_evolution_conserves_count_and_matches_analytic_mass():
    """Compare direct transport with an exact exponential mass characteristic.

    Notes
    -----
    Constant ``dln(m)/dz=0.25`` gives ``m=ma*exp[-0.25*(za-z)]`` independently
    of the host. Eligible node weights must be preserved exactly, future
    accretion excluded, and identity evolution at ``za=z`` exact. Reconstructing
    truncated NFW mass checks structural normalization to floating-point
    accuracy. ODE comparisons use relative tolerance 2e-9; this tests numerical
    integration and composition, not a calibrated stripping prescription.
    """
    cosmology = NativeFlatLCDM()
    model = _model(cosmology)
    source = SubhaloAccretionHistory(
        [1e6, 2e6, 3e6, 4e6],
        [3.0, 1.0, 0.5, 0.2],
        [2.0, 3.0, 4.0, 5.0],
        host_history=_host(cosmology),
    )
    result = model.evolve(source, z=0.5)
    expected = source.mass[:3] * np.exp(-0.25 * (source.redshift[:3] - 0.5))
    np.testing.assert_allclose(result.columns["m_bound"], expected, rtol=2e-9)
    np.testing.assert_array_equal(result.weights, source.weights[:3])
    assert result.total_number == 9.0
    assert result.columns["m_bound"][-1] == source.mass[2]
    columns = result.columns
    recovered = (
        4
        * np.pi
        * columns["rho_s"]
        * columns["r_s"] ** 3
        * nfw_mass_function(columns["r_trunc"] / columns["r_s"])
    )
    np.testing.assert_allclose(recovered, columns["m_bound"], rtol=2e-14)
    assert np.all(columns["rmax"] <= columns["r_trunc"])
    assert np.all(columns["vmax"] > 0)
    assert result.metadata["model_identifier"] == model.identifier
    assert result.metadata["solver_identifier"] == model.solver.identifier


@pytest.mark.parametrize("compiled", [False, True])
def test_state_key_only_solver_evolves_with_provenance(compiled):
    """Retain reproducible populations from solvers declaring only their state.

    Parameters
    ----------
    compiled : bool
        Exercise either direct integration or a source-independent response
        compiled for the fixed host and target redshift.

    Notes
    -----
    A solver with ``state_key()`` supplies the same characteristic equation as
    the built-in provider but has no separate identifier. Two incoming nodes
    must evolve to the independent exponential solution at relative tolerance
    2e-9, retain their exact counts, and record the solver's dependency key.
    An exception or a missing/different identity would prevent reproducible
    use of an otherwise supported provider. This checks the solver contract
    for a controlled constant-rate law, not every third-party implementation.
    """
    cosmology = NativeFlatLCDM()
    host = _host(cosmology)
    solver = _StateKeySolver()
    model = _model(cosmology, solver=solver)
    source = SubhaloAccretionHistory([1e6, 2e7], [1.0, 2.3], [2.0, 3.0], host_history=host)
    if compiled:
        model = model.compile(
            domain=EvolutionDomain((1e5, 1e9), (0, 4), (0.5,)),
            host_history=host,
            accuracy=AccuracyTarget(rtol=1e-6),
        )
    result = model.evolve(source, z=0.5)
    expected = source.mass * np.exp(-0.25 * (source.redshift - 0.5))
    np.testing.assert_allclose(result.columns["m_bound"], expected, rtol=2e-9)
    np.testing.assert_array_equal(result.weights, source.weights)
    assert result.metadata["solver_identifier"] == dependency_key(solver)
    assert result.metadata["compiled"] is compiled


def test_compile_reuses_response_for_new_sources_without_law_calls():
    """Verify that precomputation depends on physics while abundance stays dynamic.

    Notes
    -----
    Compile a constant-rate response without any source. Two subsequent sources
    have different masses, epochs and count weights inside its domain. Neither
    may call the mass law again, and both must recover the independent analytic
    mass solution. The original direct model remains usable. These assertions
    establish actual work reuse and weight semantics, not a universal speedup
    benchmark or a guarantee for unsampled nonlinear responses.
    """
    cosmology = NativeFlatLCDM()
    host = _host(cosmology)
    law = _CountingLaw(0.3)
    model = _model(cosmology, law=law, solver=CharacteristicSolver(n_mass=5, n_redshift=5))
    domain = EvolutionDomain((1e5, 1e9), (0, 4), (0.0, 1.0))
    compiled = model.compile(domain=domain, host_history=host, accuracy=AccuracyTarget(rtol=1e-6))
    assert compiled is not model and compiled.compiled and not model.compiled
    assert compiled.identifier == model.identifier
    assert compiled.accuracy_report.passed
    assert compiled.domain == domain
    compile_calls = law.calls
    assert compile_calls > 0
    first = SubhaloAccretionHistory([1e5, 1.7e7, 1e9], [0, 1.43, 4], [2, 3, 5], host_history=host)
    second = SubhaloAccretionHistory([2e6, 4e8], [1.0, 2.37], [13, 17], host_history=host)
    first_result = compiled.evolve(first, z=0.0)
    second_result = compiled.evolve(second, z=1.0)
    assert law.calls == compile_calls
    for source, output, target in ((first, first_result, 0), (second, second_result, 1)):
        expected = source.mass * np.exp(-law.rate * (source.redshift - target))
        np.testing.assert_allclose(output.columns["m_bound"], expected, rtol=2e-10)
        np.testing.assert_array_equal(output.weights, source.weights)
    model.evolve(first, z=0.0)
    assert law.calls > compile_calls
    assert second_result.columns["m_bound"][0] == second.mass[0]
    assert first_result.metadata["source_identifier"] != second_result.metadata["source_identifier"]
    assert first_result.metadata["solver_identifier"] == model.solver.identifier


def test_power_law_response_matches_independent_nonlinear_solution():
    """Check an actual nonlinear response away from its table and validation nodes.

    Notes
    -----
    A constant host and positive exponent have the independent solution
    ``m/ma=[1+exponent*rate*(ma/Mhost)**exponent*(za-z)]**(-1/exponent)``.
    A deterministic irregular set of 31 masses/epochs tests direct accuracy
    (2e-8 relative) and compiled retention error (3e-4 relative). These finite
    comparisons assess this smooth controlled problem, not every possible law.
    """
    cosmology = NativeFlatLCDM()
    host_mass, rate, exponent = 1e10, 1.2, 0.2
    host = _host(cosmology, host_mass)
    model = _model(
        cosmology,
        law=PowerLawMassLoss(rate, exponent),
        solver=CharacteristicSolver(n_mass=9, n_redshift=9),
    )
    compiled = model.compile(
        domain=EvolutionDomain((1e5, 1e9), (0, 4)),
        host_history=host,
        accuracy=AccuracyTarget(rtol=2e-4, atol=1e-10),
    )
    phase = np.arange(31) + 0.37
    masses = np.exp(np.log(1e5) + (phase / 32) ** 1.13 * np.log(1e4))
    redshifts = 4 * ((phase * 0.61803398875) % 1)
    source = SubhaloAccretionHistory(masses, redshifts, np.ones(31), host_history=host)
    expected = masses * (1 + exponent * rate * (masses / host_mass) ** exponent * redshifts) ** (
        -1 / exponent
    )
    direct = model.evolve(source, z=0)
    result = compiled.evolve(source, z=0)
    np.testing.assert_allclose(direct.columns["m_bound"], expected, rtol=2e-8)
    np.testing.assert_allclose(result.columns["m_bound"], expected, rtol=3e-4)
    assert compiled.accuracy_report.passed


def test_compiled_conditions_reject_wrong_hosts_stale_laws_and_extrapolation():
    """Protect fixed-host responses against scientifically incompatible reuse.

    Notes
    -----
    A compiled constant-rate model is challenged with a different host mass,
    an unsupported output epoch, an outside mass, and a changed mutable rate.
    Each must raise before returning an apparently valid population. Source
    arrays are independent immutable snapshots, so changing caller arrays must
    preserve the source and its identity. These guards validate declared
    dependency keys; a custom law remains responsible for declaring all state.
    """
    cosmology = NativeFlatLCDM()
    host = _host(cosmology)
    law = _CountingLaw(0.2)
    compiled = _model(
        cosmology, law=law, solver=CharacteristicSolver(n_mass=3, n_redshift=3)
    ).compile(domain=EvolutionDomain((1e5, 1e8), (0, 4)), host_history=host)
    source = SubhaloAccretionHistory([1e6], [1.0], [2], host_history=host)
    with pytest.raises(ValueError, match="conditions changed"):
        compiled.evolve(replace(source, host_history=_host(cosmology, 2e12)), z=0)
    with pytest.raises(ValueError, match="output epochs"):
        compiled.evolve(source, z=0.5)
    with pytest.raises(ValueError, match="outside"):
        compiled.evolve(replace(source, mass=[1e9]), z=0)
    mutable_mass = np.array([1e6])
    frozen = SubhaloAccretionHistory(mutable_mass, [1.0], [2.0], host_history=host)
    identity = frozen.identifier
    mutable_mass[0] = 2e6
    assert frozen.identifier == identity and frozen.mass[0] == 1e6
    law.rate = 0.4
    with pytest.raises(ValueError, match="conditions changed"):
        compiled.evolve(source, z=0)


def test_explicit_disruption_and_concentration_quadrature_count_once():
    """Keep physical rows while applying one source measure and one survival mask.

    Notes
    -----
    Repeated incoming mass/epoch nodes represent concentration quadrature with
    counts already integrated. A retained-fraction threshold disrupts only the
    early node, leaving all rows and physical masses present. Counts must be
    multiplied once, source/model concentration ownership must be unambiguous,
    and unsupported host mass conventions must fail. The Boolean physical
    survival column and floating-point survival weight must be immutable, so
    later access preserves the expected counts. These assertions protect
    measure semantics, not a physical disruption calibration.
    """
    cosmology = NativeFlatLCDM()
    host = _host(cosmology)
    source = SubhaloAccretionHistory(
        [1e6, 1e6, 1e6], [0.5, 0.5, 3.0], [2, 3, 4], concentration=[5, 10, 8], host_history=host
    )
    model = _model(
        cosmology, concentration=None, disruption=BoundMassThreshold(minimum_fraction=0.6)
    )
    result = model.evolve(source, z=0)
    np.testing.assert_array_equal(result.columns["alive"], [True, True, False])
    np.testing.assert_array_equal(result.weights, [2, 3, 0])
    np.testing.assert_array_equal(result.catalog.weights["weight_base"], [2, 3, 4])
    assert len(result.columns["m_bound"]) == 3 and np.all(result.columns["m_bound"] > 0)
    assert result.columns["alive"].dtype == np.dtype(bool)
    for values in (result.columns["alive"], result.catalog.weights["weight_survival"]):
        with pytest.raises(ValueError):
            values[0] = 0
        with pytest.raises(ValueError):
            values.flags.writeable = True
    assert result.total_number == 5.0
    with pytest.raises(ValueError, match="once"):
        _model(cosmology).evolve(source, z=0)
    with pytest.raises(ValueError, match="concentration"):
        model.evolve(replace(source, concentration=None), z=0)
    with pytest.raises(ValueError, match="200c"):
        model.evolve(replace(source, host_history=replace(host, mass_definition="vir")), z=0)


def test_failed_accuracy_target_does_not_create_a_compiled_model():
    """Surface insufficient table resolution as a failed requested calculation.

    Notes
    -----
    A two-by-two response table for a nonlinear mass law has finite interpolation
    error. With zero refinement budget and a 1e-10 target it must raise, leaving
    the original model direct and usable. This establishes fail-closed numerical
    target handling; it does not quantify the global maximum interpolation error.
    """
    cosmology = NativeFlatLCDM()
    model = _model(
        cosmology,
        law=PowerLawMassLoss(2.0, 0.3),
        solver=CharacteristicSolver(n_mass=2, n_redshift=2, max_refinements=0),
    )
    host = _host(cosmology, 1e9)
    with pytest.raises(RuntimeError, match="refinement budget"):
        model.compile(
            domain=EvolutionDomain((1e5, 1e8), (0, 4)),
            host_history=host,
            accuracy=AccuracyTarget(rtol=1e-10, atol=1e-12),
        )
    assert not model.compiled


def test_empty_snapshot_and_equal_epoch_compilation_preserve_identity():
    """Handle empty accumulated sources and zero-duration evolution explicitly.

    Notes
    -----
    All incoming nodes occur after a requested earlier snapshot, producing an
    empty expected population. A separate response compiled only at the latest
    incoming epoch has exactly unit retained fraction. These boundary cases test
    population support and epoch order, not a model's redshift calibration.
    """
    cosmology = NativeFlatLCDM()
    host = _host(cosmology)
    model = _model(cosmology)
    source = SubhaloAccretionHistory([1e6], [0.5], [3], host_history=host)
    empty = model.evolve(source, z=1.0)
    assert empty.total_number == 0 and len(empty.columns["m_bound"]) == 0
    compiled = model.compile(domain=EvolutionDomain((1e5, 1e8), (0, 4), (4.0,)), host_history=host)
    at_start = replace(source, redshift=[4.0])
    result = compiled.evolve(at_start, z=4.0)
    np.testing.assert_array_equal(result.columns["m_bound"], at_start.mass)
    np.testing.assert_array_equal(result.weights, at_start.weights)
