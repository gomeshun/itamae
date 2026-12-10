"""Analytic numerical references for direct and compiled mass variance."""

import numpy as np
import pytest

from itamae.compilation import AccuracyTarget, MassRedshiftDomain
from itamae.power import PowerSpectrum, SharpKWindow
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


def test_compilation_reuses_tables_and_rejects_changed_provider():
    """Demonstrate history-independent work reuse and stale-parameter rejection.

    Notes
    -----
    The exact analytic evaluator counts numerical evaluations separately
    from its physical amplitude. Repeated compiled values/derivatives must
    add no evaluations. Changing the declared amplitude must raise before
    returning a stale table value. This covers declared state, not arbitrary
    undetected closure mutation.
    """
    evaluator = CountingVariance()
    source = MassVariance(evaluator=evaluator)
    compiled = source.compile(domain=MassRedshiftDomain(1, 100, 0, 2, 5, 5))
    calls = evaluator.calls
    compiled([2, 8, 50], [0.3, 0.8, 1.7])
    compiled.derivative([2, 8, 50], [0.3, 0.8, 1.7])
    assert evaluator.calls == calls
    evaluator.amplitude = 2
    with pytest.raises(ValueError, match="source changed"):
        compiled(10, 1)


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
