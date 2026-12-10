"""Verify host conditioning and the incoming expected-number integration measure."""

import numpy as np
import pytest

from itamae.accretion import HostMassHistory, SubhaloAccretionHistory


def _host():
    """Construct a controlled constant host spanning the source integration range.

    Returns
    -------
    HostMassHistory
        Mass 1e12 Msun between redshifts zero and three, with an explicit toy
        cosmology identity used only by these numerical tests.
    """
    return HostMassHistory([0.0, 3.0], [1e12, 1e12], cosmology_identifier="test-cosmology")


def _polynomial_density(mass, redshift):
    """Provide a positive polynomial with an exact ln(mass)-redshift integral.

    Parameters
    ----------
    mass, redshift : numpy.ndarray
        Quadrature coordinates in Msun and dimensionless redshift.

    Returns
    -------
    numpy.ndarray
        2 + ln(mass/1e5 Msun) + redshift**2, in expected counts per dln(m) dz.
    """
    return 2 + np.log(mass / 1e5) + redshift**2


def test_host_log_mass_interpolation_and_domain():
    """Check the fixed host trajectory against an exactly representable growth law.

    Notes
    -----
    M(z)=1e12 exp(-z) is linear in ln(M). Agreement at intermediate epochs to
    rounding error establishes the interpolation convention. Rejected outside
    queries prevent a compiled tidal response from silently extrapolating the
    host; this test does not calibrate a cosmological growth history.
    """
    host = HostMassHistory(
        [0.0, 1.0, 3.0],
        1e12 * np.exp(-np.array([0.0, 1.0, 3.0])),
        cosmology_identifier="test-cosmology",
    )
    z = np.array([0.0, 0.25, 1.5, 3.0])
    np.testing.assert_allclose(host(z), 1e12 * np.exp(-z), rtol=5e-15)
    with pytest.raises(ValueError, match="lie in"):
        host(3.01)
    with pytest.raises(ValueError, match="lie in"):
        host(-0.01)


def test_number_measure_includes_each_quadrature_weight_once():
    """Recover independently integrated polynomial source counts and epoch moment.

    Notes
    -----
    On ln(m/1e5) in [0,3] and z in [0,3], the source 2+x+z**2 has total 58.5
    and first redshift moment 108. A two-node Gauss rule integrates each
    polynomial exactly; roundoff-level agreement tests the dln(m) dz measure,
    including nonuniform cell widths. It does not certify arbitrary source
    functions or infer time-rate Jacobians.
    """
    history = SubhaloAccretionHistory.from_density(
        _polynomial_density,
        mass_edges=1e5 * np.exp([0.0, 1.0, 3.0]),
        redshift_edges=[0.0, 0.25, 2.0, 3.0],
        host_history=_host(),
        quadrature_order=2,
    )
    assert history.total_number == pytest.approx(58.5, rel=3e-15)
    assert history.integrate(history.redshift) == pytest.approx(108.0, rel=3e-15)
    assert np.all(history.weights > 0)


def test_immutable_host_and_source_identity_separate_weights():
    """Keep source normalization changes distinct from fixed host physics.

    Notes
    -----
    Mutating caller-owned arrays must leave the constructed history unchanged,
    and immutable array storage must refuse write-enabling. Reweighting changes
    source identity while preserving the host identity; different cosmologies
    change host identity even for identical mass tracks. These are cache-safety
    checks rather than tests of any growth or stripping prescription.
    """
    mass = np.array([1e7, 1e8])
    weights = np.array([2.0, 3.0])
    history = SubhaloAccretionHistory(mass, [1.0, 2.0], weights, host_history=_host())
    identity = history.identifier
    mass[:] = 4e9
    weights[:] = 99
    np.testing.assert_array_equal(history.mass, [1e7, 1e8])
    assert history.total_number == 5
    with pytest.raises(ValueError):
        history.mass.flags.writeable = True
    changed = history.with_weights([4.0, 6.0])
    assert changed.identifier != identity
    assert changed.host_history.identifier == history.host_history.identifier
    other = HostMassHistory([0.0, 3.0], [1e12, 1e12], cosmology_identifier="other-cosmology")
    assert other.identifier != history.host_history.identifier


@pytest.mark.parametrize("weights", [[-1.0, 2.0], [np.inf, 2.0], [1.0]])
def test_invalid_source_weight_is_rejected(weights):
    """Reject abundance factors that cannot represent aligned expected counts.

    Parameters
    ----------
    weights : list
        Negative, nonfinite or misaligned source weights.

    Notes
    -----
    Every case must raise ValueError before a source can enter the evolution
    pipeline. This protects number-measure semantics and does not validate the
    physical source normalization selected by the user.
    """
    with pytest.raises(ValueError):
        SubhaloAccretionHistory([1e7, 1e8], [1.0, 2.0], weights, host_history=_host())


def test_empty_accretion_and_source_domain():
    """Represent zero incoming abundance while enforcing the fixed host domain.

    Notes
    -----
    An empty quadrature has expected number zero and accepts an aligned empty
    observable. A source epoch outside its host domain must fail. These boundary
    cases protect reusable evolution inputs; they imply no physical cutoff.
    """
    empty = SubhaloAccretionHistory([], [], [], host_history=_host())
    assert empty.total_number == 0.0
    with pytest.raises(ValueError, match="lie in"):
        SubhaloAccretionHistory([1e7], [4.0], [1.0], host_history=_host())


def test_density_output_axes_and_time_measure_are_explicit():
    """Reject extra density axes that could duplicate statistical weights.

    Notes
    -----
    A two-dimensional output for flat quadrature coordinates is ambiguous and
    must fail rather than broadcast into a larger population. A scalar density
    remains supported and integrates over dln(m) dz exactly; no dt/dz conversion
    is inserted by the numerical container.
    """
    with pytest.raises(ValueError, match="aligned"):
        SubhaloAccretionHistory.from_density(
            _bad_density,
            mass_edges=[1e5, 1e6],
            redshift_edges=[0.0, 1.0],
            host_history=_host(),
        )
    history = SubhaloAccretionHistory.from_density(
        _constant_density,
        mass_edges=[1e5, 1e6],
        redshift_edges=[0.0, 2.0],
        host_history=_host(),
    )
    assert history.total_number == pytest.approx(6 * np.log(10), rel=3e-15)


def _bad_density(mass, redshift):
    """Return an intentionally misaligned source for the shape-contract check.

    Parameters
    ----------
    mass, redshift : numpy.ndarray
        Flat source coordinates supplied by Gauss quadrature.

    Returns
    -------
    numpy.ndarray
        An extra output axis, which has no defined source-measure interpretation.
    """
    return np.ones((len(mass), 1))


def _constant_density(mass, redshift):
    """Supply a spatially constant toy incoming number density.

    Parameters
    ----------
    mass, redshift : numpy.ndarray
        Unused flat source coordinates, in Msun and redshift.

    Returns
    -------
    float
        Three expected objects per dln(m) dz.
    """
    return 3.0
