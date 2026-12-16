"""Analytic numerical references for direct and compiled mass variance."""

from dataclasses import replace

import numpy as np
import pytest

from itamae.compilation import AccuracyTarget, MassRedshiftDomain
from itamae.eps import ExtendedPressSchechter
from itamae.power import PowerSpectrum, SharpKWindow, SphericalTopHatWindow
from itamae.variance import (
    CallableVarianceEvaluator,
    MassVariance,
    MeanDensityMassRadius,
    QuadratureVarianceEvaluator,
)


def analytic_variance(mass, z):
    """Define a smooth exact variance for interpolation checks.

    Parameters
    ----------
    mass, z : numpy.ndarray
        Positive mass in Msun and redshift.

    Returns
    -------
    numpy.ndarray
        Synthetic dimensionless S=M^-0.7 exp(-z).
    """
    return mass**-0.7 * np.exp(-z)


def analytic_dlnm(mass, z):
    """Differentiate the exact test variance with respect to natural log mass.

    Parameters
    ----------
    mass, z : numpy.ndarray
        Positive mass in Msun and redshift.

    Returns
    -------
    numpy.ndarray
        Dimensionless derivative -0.7 S.
    """
    return -0.7 * analytic_variance(mass, z)


def analytic_dz(mass, z):
    """Differentiate the exact test variance at fixed mass.

    Parameters
    ----------
    mass, z : numpy.ndarray
        Positive mass in Msun and redshift.

    Returns
    -------
    numpy.ndarray
        Dimensionless derivative -S.
    """
    return -analytic_variance(mass, z)


def scale_dependent_power(k, z):
    """Give a finite-band sharp-k spectrum with an analytic integral.

    Parameters
    ----------
    k, z : numpy.ndarray
        Positive comoving k in Mpc^-1 and redshift.

    Returns
    -------
    numpy.ndarray
        Synthetic P=k^-2(1+zk) in Mpc^3.
    """
    return k**-2 * (1 + z * k)


def build_analytic_variance():
    """Bind the exact value and coherent derivatives to a physical function.

    Returns
    -------
    MassVariance
        Synthetic analytic evaluator independent of a Fourier representation.
    """
    return MassVariance(
        evaluator=CallableVarianceEvaluator(
            analytic_variance, analytic_dlnm, analytic_dz, "exact-powerlaw-exp"
        )
    )


def test_direct_variance_integrates_scale_dependent_power():
    r"""Compare finite-band sharp-k quadrature to an independent exact integral.

    Notes
    -----
    Choosing rho=3/(4 pi) gives R=M^(1/3). For P=k^-2(1+zk),
    S=[kc-kmin+z(kc^2-kmin^2)/2]/(2pi^2). The moving-boundary mass
    derivative and redshift derivative are also analytic. Errors must be
    below 1e-10 for S/mass derivatives and 1e-7 for the finite-difference
    redshift derivative. These checks establish integration and coordinate
    consistency for this controlled spectrum, not a cosmological fit.
    """
    kmin = 1e-3
    variance = MassVariance(
        power=PowerSpectrum(scale_dependent_power, identifier="analytic-scale-dependent"),
        window=SharpKWindow(),
        mass_radius=MeanDensityMassRadius(3 / (4 * np.pi)),
        evaluator=QuadratureVarianceEvaluator(kmin, 2, n_k=33),
    )
    mass = np.array([1.0, 8.0, 27.0])[:, None]
    z = np.array([0.0, 0.4, 2.0])[None, :]
    kc = mass ** (-1 / 3)
    expected = (kc - kmin + z * (kc**2 - kmin**2) / 2) / (2 * np.pi**2)
    np.testing.assert_allclose(variance(mass, z), expected, rtol=1e-10)
    np.testing.assert_allclose(
        variance.derivative(mass, z, wrt="ln_mass"), -kc * (1 + z * kc) / (6 * np.pi**2), rtol=1e-10
    )
    np.testing.assert_allclose(
        variance.derivative(mass, z, wrt="mass") * mass,
        variance.derivative(mass, z, wrt="ln_mass"),
        rtol=1e-14,
    )
    np.testing.assert_allclose(
        variance.derivative(mass, z, wrt="redshift"),
        np.broadcast_to((kc**2 - kmin**2) / (4 * np.pi**2), (3, 3)),
        rtol=1e-7,
    )
    assert variance.derivative(1.0, 0.0, wrt="redshift") == pytest.approx(
        (1 - kmin**2) / (4 * np.pi**2), rel=1e-7
    )
    np.testing.assert_allclose(variance.rms(mass, z) ** 2, variance(mass, z), rtol=1e-14)


def test_compilation_preserves_values_and_derivatives_of_one_function():
    """Check interpolation and derivative consistency at off-grid coordinates.

    Notes
    -----
    ln(S) is affine in ln(M),z for the chosen analytic reference, so cubic
    interpolation should agree to floating-point precision. The report is
    a finite comparison to that source. This exact case tests the API and
    derivative convention; it does not bound errors for nonsmooth spectra.
    """
    source = build_analytic_variance()
    compiled = source.compile(
        domain=MassRedshiftDomain(1, 1000, 0, 3, 5, 5),
        accuracy=AccuracyTarget(rtol=1e-8, derivative_rtol=1e-8),
    )
    assert compiled is not source
    assert source.domain is None and source.accuracy_report is None
    m, z = np.array([1.3, 20.8, 800.0]), np.array([0.15, 1.2, 2.95])
    np.testing.assert_allclose(compiled(m, z), source(m, z), rtol=1e-12)
    for coordinate in ("mass", "ln_mass", "redshift"):
        np.testing.assert_allclose(
            compiled.derivative(m, z, wrt=coordinate),
            source.derivative(m, z, wrt=coordinate),
            rtol=1e-11,
        )
    assert compiled.accuracy_report.passed
    with pytest.raises(ValueError, match="outside"):
        compiled(1001, 1)
    with pytest.raises(ValueError, match="outside"):
        compiled(100, 3.1)
    with pytest.raises(ValueError, match="wrt"):
        compiled.derivative(10, 1, wrt="sigma")


def test_single_epoch_compilation_has_explicit_derivative_semantics():
    """Check bounded mass interpolation at one redshift.

    Notes
    -----
    A one-epoch table cannot infer redshift evolution. Its documented
    redshift derivative delegates to the source and must equal the analytic
    derivative, while an off-epoch value must fail. This protects the meaning
    of a singleton domain rather than measuring cosmological accuracy.
    """
    source = build_analytic_variance()
    compiled = source.compile(domain=MassRedshiftDomain(1, 1000, 1, 1, 5, 1))
    assert compiled(10, 1) == pytest.approx(source(10, 1), rel=1e-12)
    assert compiled.derivative(10, 1, wrt="redshift") == pytest.approx(analytic_dz(10, 1))
    with pytest.raises(ValueError, match="outside"):
        compiled(10, 1.01)


@pytest.mark.parametrize("single_epoch", [False, True])
def test_compilation_reuses_tables_and_rejects_changed_provider(single_epoch):
    """Demonstrate history-independent work reuse and stale-parameter rejection.

    Parameters
    ----------
    single_epoch : bool
        Select a table restricted to z=1 or covering 0 <= z <= 2.

    Notes
    -----
    The exact analytic evaluator counts numerical evaluations separately
    from its physical amplitude. Repeated compiled values and mass
    derivatives must add no evaluations. Changing the declared amplitude
    must raise for every public value/derivative path, including singleton
    redshift delegation. This covers declared state, not arbitrary
    undetected closure mutation or physical calibration.
    """
    evaluator = CountingVariance()
    source = MassVariance(evaluator=evaluator)
    domain = (
        MassRedshiftDomain(1, 100, 1, 1, 5, 1)
        if single_epoch
        else MassRedshiftDomain(1, 100, 0, 2, 5, 5)
    )
    compiled = source.compile(domain=domain)
    calls = evaluator.calls
    redshift = 1.0 if single_epoch else [0.3, 0.8, 1.7]
    compiled([2, 8, 50], redshift)
    compiled.derivative([2, 8, 50], redshift)
    assert evaluator.calls == calls
    evaluator.amplitude = 2
    with pytest.raises(ValueError, match="source changed"):
        compiled(10, 1)
    for coordinate in ("mass", "ln_mass", "redshift"):
        with pytest.raises(ValueError, match="source changed"):
            compiled.derivative(10, 1, wrt=coordinate)


@pytest.mark.parametrize("single_epoch", [False, True])
@pytest.mark.parametrize(
    "changed_field",
    ["power", "window", "mass_radius", "cosmology_identifier", "domain", "domain_removed"],
)
def test_compiled_variance_rejects_replaced_physics_and_domain(single_epoch, changed_field):
    """Keep cached variance tied to the owning model's declared configuration.

    Parameters
    ----------
    single_epoch : bool
        Select a singleton-z table to exercise its source derivative branch.
    changed_field : str
        Physical dependency or domain replaced on the compiled object.

    Notes
    -----
    A controlled analytic source carries identified power, smoothing and
    mass-radius dependencies. Replacing one compiled dependency, cosmology,
    or domain must require recompilation for values and every derivative,
    even at coordinates shared by both domains. This checks provenance and
    cache safety independently of a physical variance integral; it does not
    validate the synthetic dependency combination as a cosmological model.
    """
    source = replace(
        build_analytic_variance(),
        power=PowerSpectrum(scale_dependent_power, identifier="original-power"),
        window=SharpKWindow(),
        mass_radius=MeanDensityMassRadius(1.0),
        cosmology_identifier="original-cosmology",
    )
    domain = (
        MassRedshiftDomain(1, 100, 1, 1, 5, 1)
        if single_epoch
        else MassRedshiftDomain(1, 100, 0, 2, 5, 5)
    )
    compiled = source.compile(domain=domain)
    changes = {
        "power": {"power": PowerSpectrum(scale_dependent_power, identifier="changed-power")},
        "window": {"window": SphericalTopHatWindow()},
        "mass_radius": {"mass_radius": MeanDensityMassRadius(2.0)},
        "cosmology_identifier": {"cosmology_identifier": "changed-cosmology"},
        "domain": {"domain": replace(compiled.domain, mass_max=1000)},
        "domain_removed": {"domain": None},
    }
    changed = replace(compiled, **changes[changed_field])
    with pytest.raises(ValueError, match="compile"):
        changed(10, 1)
    for coordinate in ("mass", "ln_mass", "redshift"):
        with pytest.raises(ValueError, match="compile"):
            changed.derivative(10, 1, wrt=coordinate)
    if changed_field in ("domain", "domain_removed"):
        with pytest.raises(ValueError, match="compile"):
            changed(200, 1)


def test_compiled_variance_accepts_equivalent_dependency_replacements():
    """Allow table reuse when new objects declare the same physical state.

    Notes
    -----
    Distinct power, window, mass-radius and domain objects carry equal
    content identities. Every value and derivative must remain equal to
    the analytic reference within 1e-11 relative numerical accuracy. This
    protects reproducible reconstruction rather than relying on Python
    object identity; equal labels still require honest provider contracts.
    """
    source = replace(
        build_analytic_variance(),
        power=PowerSpectrum(scale_dependent_power, identifier="original-power"),
        window=SharpKWindow(),
        mass_radius=MeanDensityMassRadius(1.0),
        cosmology_identifier="original-cosmology",
    )
    compiled = source.compile(domain=MassRedshiftDomain(1, 100, 0, 2, 5, 5))
    equivalent = replace(
        compiled,
        power=PowerSpectrum(scale_dependent_power, identifier="original-power"),
        window=SharpKWindow(),
        mass_radius=MeanDensityMassRadius(1.0),
        domain=replace(compiled.domain),
    )
    assert equivalent(10, 1) == pytest.approx(source(10, 1), rel=1e-11)
    for coordinate in ("mass", "ln_mass", "redshift"):
        assert equivalent.derivative(10, 1, wrt=coordinate) == pytest.approx(
            source.derivative(10, 1, wrt=coordinate), rel=1e-11
        )


@pytest.mark.parametrize("single_epoch", [False, True])
def test_zero_plateau_compilation_refines_nonnegative_values_and_coherent_derivatives(single_epoch):
    """Resolve a smooth variance that reaches exact mass and redshift plateaus.

    Parameters
    ----------
    single_epoch : bool
        Use z=0 only, or a tensor table spanning 0 <= z <= 3.

    Notes
    -----
    The independent reference is S=max(1-ln(M),0)^4 max(1-z,0)^4.
    Its initial four mass nodes have ln(M)=0,1,2,3; direct cubic S
    interpolation undershoots the zero plateau at ln(M)=4/3. Refinement
    must meet explicit mixed value and derivative budgets, retain
    nonnegative off-grid values and reproduce zero grid nodes to roundoff.
    Finite differences check derivatives of the actual returned values.
    The checks cover this controlled C3 cutoff, not a uniform interpolation
    bound or physical calibration of small-scale spectral suppression.
    """
    source = MassVariance(
        evaluator=CallableVarianceEvaluator(
            plateau_variance, plateau_dlnm, plateau_dz, "quartic-zero-plateau"
        )
    )
    domain = (
        MassRedshiftDomain(1, np.exp(3), 0, 0, 4, 1)
        if single_epoch
        else MassRedshiftDomain(1, np.exp(3), 0, 3, 4, 4)
    )
    accuracy = AccuracyTarget(rtol=1e-3, atol=1e-4, derivative_rtol=1e-2, derivative_atol=1e-3)
    with pytest.raises(ValueError, match="did not meet"):
        source.compile(domain=domain, accuracy=accuracy, max_refinements=0)
    compiled = source.compile(domain=domain, accuracy=accuracy)
    assert compiled.domain.n_mass > domain.n_mass
    assert compiled.accuracy_report.passed
    mass = np.exp([0.07, 0.45, 0.92, 1.01, 4 / 3, 1.71, 2.89])[:, None]
    redshift = 0.0 if single_epoch else np.array([0.0, 0.15, 0.66, 0.94, 1.03, 4 / 3, 2.68])
    values = compiled(mass, redshift)
    assert np.all(np.isfinite(values)) and np.all(values >= 0)
    assert np.all(accuracy.accepts(values, source(mass, redshift)))
    assert compiled(np.exp(4 / 3), 0.0) <= accuracy.atol
    for coordinate in ("mass", "ln_mass", "redshift"):
        assert np.all(
            accuracy.accepts(
                compiled.derivative(mass, redshift, wrt=coordinate),
                source.derivative(mass, redshift, wrt=coordinate),
                derivative=True,
            )
        )

    grid_mass = compiled.domain.mass_nodes[:, None]
    grid_redshift = compiled.domain.redshift_nodes[None, :]
    grid_values = compiled(grid_mass, grid_redshift)
    zero_nodes = source(grid_mass, grid_redshift) == 0
    np.testing.assert_allclose(grid_values[zero_nodes], 0.0, rtol=0, atol=1e-28)

    probe_mass = np.exp([0.4, 0.9, 1.05, 4 / 3, 1.7])
    probe_z = 0.0 if single_epoch else np.array([0.23, 0.71, 0.9, 1.03, 4 / 3])
    step = 1e-5
    numerical_dlnm = (
        compiled(probe_mass * np.exp(step), probe_z) - compiled(probe_mass * np.exp(-step), probe_z)
    ) / (2 * step)
    np.testing.assert_allclose(
        compiled.derivative(probe_mass, probe_z, wrt="ln_mass"),
        numerical_dlnm,
        rtol=1e-6,
        atol=1e-9,
    )
    np.testing.assert_allclose(
        compiled.derivative(probe_mass, probe_z, wrt="mass") * probe_mass,
        compiled.derivative(probe_mass, probe_z, wrt="ln_mass"),
        rtol=1e-13,
        atol=1e-28,
    )
    if not single_epoch:
        numerical_dz = (
            compiled(probe_mass, probe_z + step) - compiled(probe_mass, probe_z - step)
        ) / (2 * step)
        np.testing.assert_allclose(
            compiled.derivative(probe_mass, probe_z, wrt="redshift"),
            numerical_dz,
            rtol=1e-6,
            atol=1e-9,
        )


@pytest.mark.parametrize("single_epoch", [False, True])
def test_compiled_mass_plateau_retains_eps_ordering(single_epoch):
    """Keep a flat low-power tail compatible with conditional EPS.

    Parameters
    ----------
    single_epoch : bool
        Use a z=0 table or a tensor table that also spans redshift.

    Notes
    -----
    The coarse quartic-with-cutoff reference has ln(M) nodes 0, 1, 2,
    and 3, with a genuinely zero high-mass plateau. A plain cubic of
    sqrt(S) yields a positive dS/dln(M) at 4/3 after squaring while its
    values still pass the deliberately loose empirical checks. Require
    exact zero on the plateau, nonpositive mass slopes even off-grid in
    both axes, and zero EPS abundance for two masses on the plateau.
    This tests interpolation shape and the public EPS interface, not
    physical calibration or an accuracy guarantee for coarse grids.
    """
    source = MassVariance(
        evaluator=CallableVarianceEvaluator(
            plateau_variance, plateau_dlnm, plateau_dz, "eps-zero-plateau"
        )
    )
    domain = MassRedshiftDomain(
        1, np.exp(3), 0, 0 if single_epoch else 3, 4, 1 if single_epoch else 4
    )
    compiled = source.compile(
        domain=domain, accuracy=AccuracyTarget(atol=0.1, derivative_atol=1), max_refinements=0
    )
    mass = np.exp(np.linspace(0, 3, 151))[:, None]
    redshift = 0.0 if single_epoch else np.linspace(0, 3, 61)
    values = compiled(mass, redshift)
    assert np.all(np.diff(values, axis=0) <= 1e-15)
    assert np.all(compiled.derivative(mass, redshift, wrt="ln_mass") <= 0)
    assert compiled(np.exp(4 / 3)) == 0
    assert compiled.derivative(np.exp(4 / 3), wrt="ln_mass") == 0
    eps = ExtendedPressSchechter(compiled, np.exp)
    abundance = eps.progenitor_mass_function(
        np.exp([0.25, 4 / 3]), 0.5, descendant_mass=np.exp(2.0)
    )
    assert np.isfinite(abundance[0]) and abundance[0] > 0
    assert abundance[1] == 0


def plateau_variance(mass, z):
    """Give a nonnegative reference with smooth zero plateaus in both coordinates.

    Parameters
    ----------
    mass, z : numpy.ndarray
        Broadcast mass in Msun and dimensionless nonnegative redshift.

    Returns
    -------
    numpy.ndarray
        Dimensionless S=max(1-ln(M),0)^4 max(1-z,0)^4, with M in Msun.
    """
    return np.maximum(1 - np.log(mass), 0) ** 4 * np.maximum(1 - z, 0) ** 4


def plateau_dlnm(mass, z):
    """Differentiate the synthetic cutoff with respect to natural log mass.

    Parameters
    ----------
    mass, z : numpy.ndarray
        Broadcast mass in Msun and dimensionless redshift.

    Returns
    -------
    numpy.ndarray
        Dimensionless dS/dln(M), continuously zero across the mass cutoff.
    """
    return -4 * np.maximum(1 - np.log(mass), 0) ** 3 * np.maximum(1 - z, 0) ** 4


def plateau_dz(mass, z):
    """Differentiate the synthetic cutoff with respect to redshift at fixed mass.

    Parameters
    ----------
    mass, z : numpy.ndarray
        Broadcast mass in Msun and dimensionless redshift.

    Returns
    -------
    numpy.ndarray
        Dimensionless dS/dz, continuously zero across the redshift cutoff.
    """
    return -4 * np.maximum(1 - np.log(mass), 0) ** 4 * np.maximum(1 - z, 0) ** 3


def test_failed_accuracy_target_is_reported_and_zero_variance_is_supported():
    """Protect empirical acceptance and the physical zero-spectrum limit.

    Notes
    -----
    A deliberately inconsistent derivative must fail compilation even when
    values interpolate well. An exact zero variance must remain zero with
    zero derivatives and preserve scalar/empty coordinate shapes. These are
    contract and limiting-case checks;
    neither establishes a uniform error theorem.
    """
    wrong = MassVariance(
        evaluator=CallableVarianceEvaluator(
            analytic_variance, analytic_dz, analytic_dz, "inconsistent-derivative"
        )
    )
    with pytest.raises(ValueError, match="did not meet"):
        wrong.compile(domain=MassRedshiftDomain(1, 100, 0, 2, 5, 5), max_refinements=0)
    zero = MassVariance(
        evaluator=CallableVarianceEvaluator(zero_function, zero_function, zero_function, "zero")
    )
    compiled = zero.compile(domain=MassRedshiftDomain(1, 100, 0, 2, 5, 5))
    assert compiled(10, 1) == 0
    assert compiled(10, 1).shape == ()
    assert compiled.derivative(10, 1) == 0
    for coordinate in ("mass", "ln_mass", "redshift"):
        assert compiled.derivative(10, 1, wrt=coordinate).shape == ()
        assert compiled.derivative([], 1, wrt=coordinate).shape == (0,)
    assert compiled([], 1).shape == (0,)


def zero_function(mass, z):
    """Give the exact zero-field limit for variance and all its derivatives.

    Parameters
    ----------
    mass, z : numpy.ndarray
        Broadcast physical coordinates.

    Returns
    -------
    numpy.ndarray
        Identically zero dimensionless values.
    """
    return np.zeros_like(mass)


class CountingVariance:
    """Track direct work separately from mutable physical amplitude.

    Notes
    -----
    This synthetic law is an independent analytic reference for reuse and
    dependency-invalidation tests. Its count is diagnostic, not physics.
    """

    identifier = "counting-analytic"

    def __init__(self):
        """Initialize a unit amplitude and an empty diagnostic count.

        Notes
        -----
        The selected values are synthetic setup, with no fitted coefficients.
        """
        self.amplitude = 1.0
        self.calls = 0

    def state_key(self):
        """Declare only the parameter affecting physical predictions.

        Returns
        -------
        dict
            Current dimensionless amplitude; diagnostic count is excluded.
        """
        return {"amplitude": self.amplitude}

    def evaluate(self, model, mass, z, *, wrt=None):
        """Count and evaluate an exact value or partial derivative.

        Parameters
        ----------
        model : MassVariance
            Owning function, unused by the analytic prescription.
        mass, z : numpy.ndarray
            Broadcast mass in Msun and redshift.
        wrt : str, optional
            Partial derivative coordinate, or None for the value.

        Returns
        -------
        numpy.ndarray
            Exact analytic result in the requested units.
        """
        self.calls += 1
        value = self.amplitude * analytic_variance(mass, z)
        if wrt is None:
            return value
        if wrt == "redshift":
            return -value
        return -0.7 * value / mass if wrt == "mass" else -0.7 * value
