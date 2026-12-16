"""Scientific and numerical contracts for finite-resolution binary EPS trees."""

from dataclasses import dataclass
import json

import numpy as np
import pytest
from scipy.integrate import quad

from itamae.eps import ExtendedPressSchechter
from itamae.trees.generation import BinarySplitSolver, EPSMergerTreeGenerator, _SplitRates


@dataclass(frozen=True)
class _PowerLawVariance:
    """Supply a controlled white-noise variance with an analytic mass derivative.

    Parameters
    ----------
    cosmology_identifier : str, optional
        Synthetic context attached to the test variance.

    Notes
    -----
    S=(1e8 Msun/M)/(1+z)**2 is an analytic test model. Its arbitrary mass scale
    fixes convenient rates, while explicit growth detects evaluation at an
    inappropriate redshift. It is not an adopted measured cosmology.
    """

    cosmology_identifier: str = "test-cosmology"
    identifier = "test-white-noise-variance"

    def __call__(self, mass, redshift=0):
        """Evaluate the controlled mass variance with an explicit reference epoch.

        Parameters
        ----------
        mass, redshift : array_like
            Positive Msun mass and nonnegative redshift.

        Returns
        -------
        numpy.ndarray
            Dimensionless S proportional to inverse mass and growth squared.
        """
        return 1e8 / np.asarray(mass) / (1 + np.asarray(redshift)) ** 2

    def derivative(self, mass, redshift=0, *, wrt):
        """Evaluate the analytic logarithmic-mass slope used in EPS rates.

        Parameters
        ----------
        mass, redshift : array_like
            Coordinates in Msun and dimensionless redshift.
        wrt : str
            Required ln_mass derivative convention.

        Returns
        -------
        numpy.ndarray
            dS/dln(M)=-S, an exact identity for the controlled power law.
        """
        assert wrt == "ln_mass"
        return -self(mass, redshift)


@dataclass(frozen=True)
class _LinearBarrier:
    """Set a synthetic barrier for which redshift and barrier increments coincide.

    Parameters
    ----------
    cosmology_identifier : str, optional
        Context matching the controlled variance.

    Notes
    -----
    omega=1+z uses a synthetic normalization, rather than a fitted collapse
    threshold. It makes an independent single-step event probability explicit.
    """

    cosmology_identifier: str = "test-cosmology"
    identifier = "test-linear-barrier"

    def __call__(self, redshift):
        """Return the increasing synthetic collapse barrier.

        Parameters
        ----------
        redshift : array_like
            Nonnegative dimensionless epochs.

        Returns
        -------
        numpy.ndarray
            omega=1+redshift, with the same query shape.
        """
        return 1 + np.asarray(redshift)


@pytest.fixture
def generator():
    """Build a reproducible controlled binary tree generator for scientific tests.

    Returns
    -------
    EPSMergerTreeGenerator
        Analytic S=1e8/M, omega=1+z, resolved floor 1e6 Msun, and unresolved
        integration cutoff 1e3 Msun.

    Notes
    -----
    These scales are test choices. They allow inexpensive resolved mergers and
    smooth accretion with known formulae, rather than calibrating a cosmology.
    """
    return EPSMergerTreeGenerator(
        ExtendedPressSchechter(_PowerLawVariance(), _LinearBarrier()),
        mass_resolution=1e6,
        minimum_mass=1e3,
    )


def _white_noise_number_rate(mass):
    """Evaluate an independent scalar EPS event density for a 1e8 Msun parent.

    Parameters
    ----------
    mass : float
        Progenitor mass in Msun, less than the parent mass.

    Returns
    -------
    float
        dN/(dm domega) for the explicit S=1e8/M reference model.

    Notes
    -----
    This scalar expression is integrated by adaptive quadrature independently
    of the generator's logarithmic trapezoid table. Agreement establishes the
    implemented local formula and quadrature accuracy, not an ensemble N-body
    calibration or exactness of the binary approximation.

    References
    ----------
    Parkinson, Cole & Helly (2008), Eqs. (2)--(5),
    doi:10.1111/j.1365-2966.2007.12517.x.
    """
    return (1e8 / mass) * (1e8 / mass**2) / (np.sqrt(2 * np.pi) * (1e8 / mass - 1) ** 1.5)


def _white_noise_mass_fraction_rate(mass):
    """Convert the independent event density into its unresolved mass fraction.

    Parameters
    ----------
    mass : float
        Progenitor mass in Msun for the fixed 1e8 Msun parent.

    Returns
    -------
    float
        Fractional mass density per dm domega.

    Notes
    -----
    Multiplication by m/M converts number to mass before integration. This
    independent reference catches confusing expected number with mass fraction.
    """
    return mass / 1e8 * _white_noise_number_rate(mass)


def test_split_and_smooth_rates_match_independent_integrals(generator):
    """Check number and mass-weighted rates against independent scalar quadrature.

    Parameters
    ----------
    generator : EPSMergerTreeGenerator
        Controlled analytic reference model.

    Notes
    -----
    Resolved rates integrate from 1e6 to M/2; unresolved mass integrates from
    the explicitly finite 1e3 cutoff to 1e6 Msun. The 3e-5 tolerance bounds the
    logarithmic-table quadrature error in this smooth example, while 2e-12 tests
    the analytic S-variable antiderivative. This establishes local rates, not
    exact conditional mass functions after repeated binary steps.
    """
    rates = generator._rates(1e8)
    resolved, _ = quad(_white_noise_number_rate, 1e6, 5e7, epsabs=1e-10, epsrel=1e-11)
    unresolved, _ = quad(_white_noise_mass_fraction_rate, 1e3, 1e6, epsabs=1e-12, epsrel=1e-11)
    assert rates.split_rate == pytest.approx(resolved, rel=3e-5)
    assert rates.smooth_fraction_rate == pytest.approx(unresolved, rel=2e-12)
    assert rates.variance_step == pytest.approx(1.0, rel=1e-14)
    # The growth in the toy S(M,z) must enter only through the supplied barrier.
    finite_rate = generator.eps.progenitor_mass_function(
        np.exp(rates.log_mass), 2.0000001, descendant_mass=1e8, descendant_redshift=2.0
    ) / (2.0000001 - 2.0)
    np.testing.assert_allclose(rates.density, finite_rate, rtol=1e-13)


def test_cutoff_omits_only_the_declared_unresolved_tail(generator):
    """Distinguish the finite unresolved cutoff from an assumed zero-mass limit.

    Parameters
    ----------
    generator : EPSMergerTreeGenerator
        Controlled analytic model with minimum mass 1e3 Msun.

    Notes
    -----
    Raising the cutoff to 1e5 Msun reduces smooth accretion by the independent
    integral over the removed mass interval, while resolved splitting remains
    identical. The 2e-12 numerical tolerance detects an accidental hidden
    extrapolation below the model domain; it does not certify cutoff convergence.
    """
    raised = EPSMergerTreeGenerator(generator.eps, mass_resolution=1e6, minimum_mass=1e5)
    original = generator._rates(1e8)
    truncated = raised._rates(1e8)
    omitted, _ = quad(_white_noise_mass_fraction_rate, 1e3, 1e5, epsabs=1e-12)
    assert original.smooth_fraction_rate - truncated.smooth_fraction_rate == pytest.approx(
        omitted, rel=2e-12
    )
    np.testing.assert_array_equal(original.cumulative, truncated.cumulative)


def test_split_sampler_inverts_an_independent_analytic_distribution():
    """Verify that mass sampling uses the same continuous density as normalization.

    Notes
    -----
    For x=ln(m/Msun) in [0,1], a normalized density p(x)=2x has CDF x**2.
    Uniform variates therefore give m=exp(sqrt(u)) Msun exactly. Sampling a
    two-node representation of this analytic density must match that inverse
    within 3e-15 relative floating-point precision. This checks the nonlinear
    within-cell sampler independently of EPS physics or grid convergence.
    """
    rates = _SplitRates(np.array([0.0, 1.0]), np.array([0.0, 2.0]), np.array([0.0, 1.0]), 0.0, 1.0)
    rng = np.random.default_rng(791)
    uniform = np.random.default_rng(791).random(100)
    samples = [rates.draw(rng) for _ in range(100)]
    np.testing.assert_allclose(samples, np.exp(np.sqrt(uniform)), rtol=3e-15)


def test_generated_tree_conserves_every_parent_mass_and_tracks_boundaries(generator):
    """Verify correlated branching and explicit unresolved mass at each snapshot.

    Parameters
    ----------
    generator : EPSMergerTreeGenerator
        Controlled analytic model generating several resolved merger events.

    Notes
    -----
    A fixed seed produces a realization through four requested epochs. Each
    evolved parent must equal the sum of immediate resolved progenitor masses
    and its recorded unresolved reservoir, within 3e-15 relative summation
    precision. Final-epoch leaves have unassigned earlier budgets and boundary
    flags. This conservation check does not calibrate progenitor statistics.
    """
    tree = generator.generate(1e8, [0, 0.2, 0.5, 1], rng=15)
    assert len(tree.root_ids) == 1
    assert len(tree) > 4
    assert np.all(tree.columns["mass"] >= generator.mass_resolution)
    assert np.all(tree.columns["unresolved_accretion_mass"] >= 0)
    assert tree.cosmology_identifier == "test-cosmology"
    assert tree.mass_definition == "vir"
    for halo in tree.halo_ids:
        row = tree.row(halo)
        progenitors = tree.progenitors(halo)
        if row["boundary"]:
            assert len(progenitors) == 0
            assert row["snapshot_index"] == 3
            assert row["unresolved_accretion_mass"] == 0
        else:
            total = sum(tree.row(progenitor)["mass"] for progenitor in progenitors)
            assert total + row["unresolved_accretion_mass"] == pytest.approx(row["mass"], rel=3e-15)
        if len(progenitors):
            flags = [tree.row(progenitor)["main_progenitor"] for progenitor in progenitors]
            assert sum(flags) == 1
    np.testing.assert_array_equal(tree.main_branch(), tree.main_branch(selection="main_progenitor"))
    host = tree.host_mass_history()
    np.testing.assert_allclose(host.redshift, [0, 0.2, 0.5, 1], atol=2e-16)
    assert tree.metadata["calibration"] == "uncalibrated binary EPS"
    assert tree.metadata["unresolved_below_minimum"] == "omitted"
    diagnostics = tree.metadata["numerical_diagnostics"]
    assert diagnostics["split_events"] > 0
    assert (
        diagnostics["max_split_probability"]
        <= 1.000000000000001 * generator.solver.max_split_probability
    )
    assert (
        diagnostics["max_accretion_fraction"]
        <= 1.000000000000001 * generator.solver.max_accretion_fraction
    )


def test_random_state_reproduces_trees_and_caller_generator_advances(generator):
    """Retain enough RNG provenance to reproduce a finite realization exactly.

    Parameters
    ----------
    generator : EPSMergerTreeGenerator
        Controlled analytic model with fixed numerical settings.

    Notes
    -----
    Two identical integer seeds must yield bitwise-equal columns. Restoring a
    PCG64 instance from serialized initial state must give the same columns;
    passing a generator consumes its state. These are reproducibility checks,
    while agreement across changed NumPy versions is outside the guarantee.
    """
    first = generator.generate(1e8, [0, 0.2, 0.5], rng=311)
    second = generator.generate(1e8, [0, 0.2, 0.5], rng=311)
    for name in first.columns:
        np.testing.assert_array_equal(first.columns[name], second.columns[name])
    rng = np.random.default_rng()
    # All PCG64 state entries are integer/scalar dictionaries; JSON preserves
    # their exact values while thawing the graph's immutable metadata mappings.
    state = first.metadata["rng_initial_state"]
    rng.bit_generator.state = {
        "bit_generator": state["bit_generator"],
        "state": dict(state["state"]),
        "has_uint32": state["has_uint32"],
        "uinteger": state["uinteger"],
    }
    before = json.dumps(rng.bit_generator.state, sort_keys=True)
    restored = generator.generate(1e8, [0, 0.2, 0.5], rng=rng)
    after = json.dumps(rng.bit_generator.state, sort_keys=True)
    assert before != after
    assert restored.metadata["rng_state_sha256"] == first.metadata["rng_state_sha256"]
    for name in first.columns:
        np.testing.assert_array_equal(first.columns[name], restored.columns[name])


def test_single_step_split_frequency_matches_independent_local_rate(generator):
    """Check Bernoulli merger frequencies against the small-step EPS rate.

    Parameters
    ----------
    generator : EPSMergerTreeGenerator
        Controlled analytic model with a single short output interval.

    Notes
    -----
    The interval is chosen for a 0.04 splitting probability, within all step
    controls; each run therefore makes one parent step. Across 4000 independent
    fixed-seed realizations, two-progenitor frequency must lie within five
    binomial standard deviations plus 3e-5 quadrature error of the independently
    integrated rate. This broad statistical tolerance tests the local draw, not
    the accuracy of a full EPS conditional mass function or N-body calibration.
    """
    rate, _ = quad(_white_noise_number_rate, 1e6, 5e7, epsrel=1e-11)
    delta_omega = 0.04 / rate
    rng = np.random.default_rng(731)
    runs = 4000
    split_count = 0
    for _ in range(runs):
        tree = generator.generate(1e8, [0, delta_omega], rng=rng)
        split_count += len(tree.progenitors(tree.root_id)) == 2
        assert tree.metadata["numerical_diagnostics"]["steps"] == 1
    measured = split_count / runs
    assert abs(measured - 0.04) < 5 * np.sqrt(0.04 * 0.96 / runs) + 3e-5


def test_resolution_terminal_branch_has_a_closed_mass_budget(generator):
    """Account for a branch whose resolved history ends before the requested limit.

    Parameters
    ----------
    generator : EPSMergerTreeGenerator
        Controlled model with a 1e6 Msun resolved mass floor.

    Notes
    -----
    An exactly floor-mass root has no resolved earlier progenitors: its full
    mass joins the unresolved reservoir in the next requested interval. Its
    boundary flag remains false, distinguishing a resolution endpoint from the
    last requested output. Exact equality is a bookkeeping identity rather than
    a prediction for physical halo formation below resolution.
    """
    tree = generator.generate(1e6, [0.3, 0.5, 1], rng=1)
    assert len(tree) == 1
    assert tree.columns["unresolved_accretion_mass"][0] == 1e6
    assert not tree.columns["boundary"][0]
    assert tree.columns["scale_factor"][0] == 1 / 1.3
    assert tree.metadata["numerical_diagnostics"]["steps"] == 0


@pytest.mark.parametrize("redshifts", [[0], [0, 0], [1, 0], [-1, 1], [0, np.inf], [[0, 1]]])
def test_invalid_epoch_grids_fail_before_drawing(generator, redshifts):
    """Protect the temporal direction and requested snapshot interpretation.

    Parameters
    ----------
    generator : EPSMergerTreeGenerator
        Controlled valid generator.
    redshifts : array_like
        Too short, repeated, decreasing, negative, nonfinite or multidimensional
        epoch coordinates.

    Notes
    -----
    Every listed grid must raise ValueError with unchanged caller RNG state.
    This prevents malformed chronological edges, rather than testing a physical
    choice of output spacing or time-convergence accuracy.
    """
    rng = np.random.default_rng(51)
    before = json.dumps(rng.bit_generator.state, sort_keys=True)
    with pytest.raises(ValueError, match="redshift"):
        generator.generate(1e8, redshifts, rng=rng)
    assert json.dumps(rng.bit_generator.state, sort_keys=True) == before


@pytest.mark.parametrize(
    "name,value",
    [
        ("max_split_probability", 0),
        ("max_split_probability", 0.5),
        ("max_accretion_fraction", np.nan),
        ("max_barrier_fraction", True),
        ("mass_grid_size", 16),
        ("mass_grid_size", 32.0),
        ("max_steps", 0),
        ("max_nodes", False),
    ],
)
def test_invalid_solver_controls_are_explicit(name, value):
    """Reject settings that invalidate probabilities, quadrature or work limits.

    Parameters
    ----------
    name : str
        Numerical control under test.
    value : object
        Nonpositive, nonfinite, overly large or incorrectly typed setting.

    Notes
    -----
    Each listed setting must raise ValueError naming its control. This is an
    input-domain contract; valid controls still require a convergence study for
    the chosen variance model and desired statistical observable.
    """
    with pytest.raises(ValueError, match=name):
        BinarySplitSolver(**{name: value})


def _non_markov_crossing(delta_variance, delta_barrier):
    """Represent an alternative crossing law whose binary generator is unspecified.

    Parameters
    ----------
    delta_variance, delta_barrier : array_like
        Common-reference EPS variance and barrier differences.

    Returns
    -------
    numpy.ndarray
        Zero controlled density, used only to identify an unsupported prescription.

    Notes
    -----
    The alternative callable must be rejected rather than silently replaced by
    the Markov formula. Its zero value has no asserted physical interpretation.
    """
    return np.zeros(np.broadcast_shapes(np.shape(delta_variance), np.shape(delta_barrier)))


def test_model_context_and_first_crossing_are_part_of_the_generator_contract(generator):
    """Protect physical model and mass-cutoff choices from implicit substitution.

    Parameters
    ----------
    generator : EPSMergerTreeGenerator
        Controlled valid EPS model.

    Notes
    -----
    Another crossing law, conflicting cosmology or inverted unresolved cutoff
    must fail during construction. These checks prevent silent use of a
    constant-barrier formula under another prescription; they provide no
    calibration for any accepted cosmology or mass definition.
    """
    other = ExtendedPressSchechter(
        _PowerLawVariance(), _LinearBarrier(), first_crossing=_non_markov_crossing
    )
    with pytest.raises(TypeError, match="MarkovFirstCrossing"):
        EPSMergerTreeGenerator(other, mass_resolution=1e6, minimum_mass=1e3)
    with pytest.raises(ValueError, match="cosmology"):
        EPSMergerTreeGenerator(
            generator.eps, mass_resolution=1e6, minimum_mass=1e3, cosmology_identifier="another"
        )
    with pytest.raises(ValueError, match="minimum_mass"):
        EPSMergerTreeGenerator(generator.eps, mass_resolution=1e6, minimum_mass=1e6)
    with pytest.raises(TypeError, match="rng"):
        generator.generate(1e8, [0, 1], rng=None)
    with pytest.raises(ValueError, match="root_mass"):
        generator.generate(5e5, [0, 1], rng=1)


@dataclass(frozen=True)
class _IncreasingVariance(_PowerLawVariance):
    """Supply a physically incompatible variance to detect inverted EPS ordering.

    Notes
    -----
    The positive mass slope is deliberately inconsistent with the hierarchy
    required by this generator. Raising on this input protects the scientific
    meaning of a positive progenitor-variance difference.
    """

    def __call__(self, mass, redshift=0):
        """Return an increasing controlled variance with the correct input shape.

        Parameters
        ----------
        mass, redshift : array_like
            Msun masses and redshift; redshift is irrelevant to this bad model.

        Returns
        -------
        numpy.ndarray
            Dimensionless value proportional to mass.
        """
        return np.asarray(mass) / 1e8

    def derivative(self, mass, redshift=0, *, wrt):
        """Expose the same positive slope independently of finite differencing.

        Parameters
        ----------
        mass, redshift : array_like
            Controlled input coordinates.
        wrt : str
            Logarithmic-mass derivative selector.

        Returns
        -------
        numpy.ndarray
            Positive dS/dln(M) of the invalid hierarchy.
        """
        return self(mass, redshift)


def test_invalid_variance_and_explicit_work_budgets_fail_with_no_partial_tree(generator):
    """Stop incompatible physics and bounded computations before returning results.

    Parameters
    ----------
    generator : EPSMergerTreeGenerator
        Valid reference model for work-budget checks.

    Notes
    -----
    Increasing variance must fail scientifically. One-step and one-node budgets
    must raise during a longer requested realization, rather than returning an
    incomplete graph as a successful full history. The checks concern declared
    execution bounds and do not establish performance for realistic CDM trees.
    """
    invalid = EPSMergerTreeGenerator(
        ExtendedPressSchechter(_IncreasingVariance(), _LinearBarrier()),
        mass_resolution=1e6,
        minimum_mass=1e3,
    )
    with pytest.raises(ValueError, match="decreasing"):
        invalid.generate(1e8, [0, 0.2], rng=1)
    for control in ("max_steps", "max_nodes"):
        bounded = EPSMergerTreeGenerator(
            generator.eps,
            mass_resolution=1e6,
            minimum_mass=1e3,
            solver=BinarySplitSolver(**{control: 1}),
        )
        with pytest.raises(RuntimeError, match=control):
            bounded.generate(1e8, [0, 0.2, 1], rng=1)
