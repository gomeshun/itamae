"""Validate conditional excursion-set statistics and explicit source interpretation."""

from dataclasses import dataclass

import numpy as np
import pytest
from scipy.integrate import quad

from itamae.accretion import HostMassHistory
from itamae.eps import ExtendedPressSchechter, MarkovFirstCrossing


@dataclass(frozen=True)
class _ToyVariance:
    """Supply an analytic, deliberately redshift-dependent test variance.

    Parameters
    ----------
    cosmology_identifier : str, optional
        Controlled context identity for mismatch tests.

    Notes
    -----
    S=(mass/1e10 Msun)**(-1/2)/(1+z)**2 is a toy power law. Its explicit growth
    makes double-counting growth in the conditional EPS calculation detectable.
    """

    cosmology_identifier: str = "test-cosmology"
    identifier = "test-variance-power-law"

    def __call__(self, mass, z=0):
        """Evaluate a synthetic power-law S with a known reference epoch.

        Parameters
        ----------
        mass, z : array_like
            Positive mass in Msun and nonnegative redshift.

        Returns
        -------
        numpy.ndarray
            Dimensionless toy linear variance.
        """
        return (np.asarray(mass) / 1e10) ** (-0.5) / (1 + np.asarray(z)) ** 2

    def derivative(self, mass, z=0, *, wrt):
        """Return the analytic logarithmic-mass slope of the toy variance.

        Parameters
        ----------
        mass, z : array_like
            Coordinates in Msun and dimensionless redshift.
        wrt : str
            Required to be ln_mass for this controlled derivative provider.

        Returns
        -------
        numpy.ndarray
            dS/dln(mass)=-S/2, at fixed redshift.
        """
        assert wrt == "ln_mass"
        return -0.5 * self(mass, z)


@dataclass(frozen=True)
class _ToyBarrier:
    """Define a monotonic barrier with an exactly known redshift difference.

    Parameters
    ----------
    cosmology_identifier : str, optional
        Explicit context shared with the test variance and host.

    Notes
    -----
    The normalization two is a synthetic test choice, not a fitted collapse
    threshold or cosmological measurement.
    """

    cosmology_identifier: str = "test-cosmology"
    identifier = "test-barrier-two-times-one-plus-z"

    def __call__(self, redshift):
        """Evaluate the synthetic barrier 2(1+z).

        Parameters
        ----------
        redshift : array_like
            Dimensionless epoch.

        Returns
        -------
        numpy.ndarray
            Dimensionless reference-epoch barrier.
        """
        return 2 * (1 + np.asarray(redshift))


@dataclass(frozen=True)
class _ConstantAccretion:
    """Provide an explicit source mapping with independently integrable abundance.

    Notes
    -----
    Five objects per dln(m) dz is a controlled input. The callback demonstrates
    separation from EPS conditional progenitor statistics without claiming a
    calibrated mapping between progenitors and infall events.
    """

    identifier = "test-explicit-constant-source"

    def __call__(self, eps, mass, redshift, host_history):
        """Return the specified constant source on the supplied host trajectory.

        Parameters
        ----------
        eps : ExtendedPressSchechter
            Available progenitor statistics, unused by this controlled source.
        mass, redshift : numpy.ndarray
            Source quadrature nodes in Msun and redshift.
        host_history : HostMassHistory
            Fixed host conditioning the incoming source.

        Returns
        -------
        float
            Five expected objects per dln(mass) dz.
        """
        return 5.0


def test_markov_first_crossing_has_unit_mass_fraction():
    """Normalize the continuous first-crossing density independently by integration.

    Notes
    -----
    At fixed positive barrier difference the integral over Delta S from zero
    to infinity equals one. Adaptive quadrature and its numerical error estimate
    provide an independent normalization check at 1e-8 precision; this does not
    validate Markov assumptions for other smoothing windows.
    """
    kernel = MarkovFirstCrossing()
    integral, error = quad(kernel, 0, np.inf, args=(1.3,), epsabs=1e-10, epsrel=1e-10)
    assert abs(integral - 1) < 1e-8
    assert error < 1e-8
    assert kernel(0.0, 1.0) == 0.0
    with pytest.raises(ValueError, match="delta_barrier"):
        kernel(1.0, 0.0)


def test_conditional_abundance_uses_common_reference_variance():
    """Check number conversion and avoid applying redshift growth twice.

    Notes
    -----
    For m=1e10 Msun, M=4e10 Msun, z=1, z_desc=0, the toy models give Delta S=1/2,
    Delta omega=2 and |dS/dln(m)|=1/2 at z=0. The independent scalar result is
    8 exp(-4)/sqrt(pi). Evaluating S at z=1 would instead alter the exponential
    to exp(-16), so the 1e-13 relative check detects that convention error.
    It is a formula test, not empirical calibration of subhalo counts.
    """
    eps = ExtendedPressSchechter(_ToyVariance(), _ToyBarrier())
    value = eps.progenitor_mass_function(1e10, 1.0, descendant_mass=4e10)
    assert float(value) == pytest.approx(8 * np.exp(-4) / np.sqrt(np.pi), rel=1e-13)
    values = eps.progenitor_mass_function([1e10, 4e10, 5e10], 1.0, descendant_mass=4e10)
    np.testing.assert_array_equal(values[1:], [0.0, 0.0])
    with pytest.raises(ValueError, match="redshift"):
        eps.progenitor_mass_function(1e10, 0.0, descendant_mass=4e10)


def test_accretion_mapping_is_explicit_and_records_its_provenance():
    """Integrate an independently specified event source with each weight once.

    Notes
    -----
    A conditional progenitor model alone must request an explicit infall model.
    With the controlled constant rate, the selected mass/redshift rectangle has
    expected count 10 ln(100). Provenance must identify variance, barrier and
    source separately. This tests interpretation and integration, not a choice
    of physically calibrated infall prescription.
    """
    host = HostMassHistory([0.0, 3.0], [1e12, 1e11], cosmology_identifier="test-cosmology")
    eps = ExtendedPressSchechter(_ToyVariance(), _ToyBarrier())
    with pytest.raises(ValueError, match="accretion_model"):
        eps.subhalo_accretion_history(host, mass_edges=[1e6, 1e8], redshift_edges=[0.0, 2.0])
    source = ExtendedPressSchechter(
        _ToyVariance(), _ToyBarrier(), accretion_model=_ConstantAccretion()
    )
    history = source.subhalo_accretion_history(
        host, mass_edges=[1e6, 1e7, 1e8], redshift_edges=[0.0, 0.5, 2.0]
    )
    assert history.total_number == pytest.approx(10 * np.log(100), rel=3e-15)
    assert history.metadata["barrier_identifier"] == _ToyBarrier.identifier
    assert history.metadata["accretion_model_identifier"] == _ConstantAccretion.identifier
    assert history.metadata["variance_reference_redshift"] == 0.0


def test_known_cosmology_mismatches_fail_before_source_integration():
    """Protect EPS calculations from mixing explicitly different cosmic contexts.

    Notes
    -----
    Identical numerical toy functions with different declared cosmologies must
    fail when composed or attached to a host. This checks reproducibility and
    model conditioning; arbitrary unidentified callbacks remain the caller's
    responsibility rather than receiving an inferred cosmology.
    """
    with pytest.raises(ValueError, match="cosmology"):
        ExtendedPressSchechter(_ToyVariance(), _ToyBarrier("other-cosmology"))
    eps = ExtendedPressSchechter(
        _ToyVariance(), _ToyBarrier(), accretion_model=_ConstantAccretion()
    )
    host = HostMassHistory([0.0, 3.0], [1e12, 1e11], cosmology_identifier="other-cosmology")
    with pytest.raises(ValueError, match="cosmology"):
        eps.subhalo_accretion_history(host, mass_edges=[1e6, 1e8], redshift_edges=[0.0, 2.0])


def _misaligned_crossing(delta_variance, delta_barrier):
    """Introduce an undefined extra axis to test first-crossing shape validation.

    Parameters
    ----------
    delta_variance, delta_barrier : numpy.ndarray
        Flat excursion-set coordinates.

    Returns
    -------
    numpy.ndarray
        Deliberately invalid extra-axis probability density.
    """
    return np.ones((len(delta_variance), 1))


def test_crossing_output_cannot_broadcast_extra_population_axes():
    """Reject ambiguous crossing outputs that could multiply the progenitor count.

    Notes
    -----
    A density with shape (n,1) for n flat queries must fail before abundance
    weighting. This guards callback composition rather than asserting a
    particular physical crossing prescription.
    """
    eps = ExtendedPressSchechter(_ToyVariance(), _ToyBarrier(), first_crossing=_misaligned_crossing)
    with pytest.raises(ValueError, match="query shape"):
        eps.progenitor_mass_function([1e9, 1e10], 1.0, descendant_mass=4e10)
