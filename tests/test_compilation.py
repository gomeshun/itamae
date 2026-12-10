"""Scientific input and empirical-error contracts for reusable model tables."""

from dataclasses import dataclass

import numpy as np
import pytest

from itamae.compilation import (
    AccuracyReport,
    AccuracyTarget,
    MassRedshiftDomain,
    dependency_key,
)


def test_mixed_error_budgets_handle_zero_values_and_independent_derivatives():
    """Distinguish value accuracy from derivative accuracy near physical zeros.

    Notes
    -----
    Controlled values include a zero reference, where relative error alone is
    insufficient. The mixed budget must accept an error below atol and reject
    one above it. A derivative has a deliberately tighter relative budget and
    must fail even when the same value error passes. This verifies tolerance
    semantics, without asserting a uniform interpolation error bound.
    """
    target = AccuracyTarget(rtol=0.1, atol=1e-6, derivative_rtol=0.001, derivative_atol=1e-9)
    np.testing.assert_array_equal(
        target.accepts([5e-7, 2e-6, 1.05], [0, 0, 1]), [True, False, True]
    )
    assert not target.accepts(1.05, 1, derivative=True)
    purely_relative = AccuracyTarget(rtol=0.01, atol=0)
    assert purely_relative.accepts(0, 0)
    assert not purely_relative.accepts(1e-100, 0)
    with pytest.raises(ValueError, match="finite"):
        target.accepts(np.nan, 1)


def test_report_records_only_empirical_evidence_and_all_measured_errors():
    """Keep successful value checks from concealing a derivative failure.

    Notes
    -----
    One finite-sample report has an acceptable value ratio and a failed
    derivative ratio. The overall report must fail and serialization must
    retain the explicit empirical status. This guards interpretation of
    accuracy evidence; the test itself supplies no physical calibration.
    """
    report = AccuracyReport(AccuracyTarget(), 0.25, 12, "analytic toy at cell midpoints", 1.1)
    assert not report.passed
    assert report.as_dict()["kind"] == "empirical"
    assert report.as_dict()["derivative_max_scaled_error"] == 1.1
    with pytest.raises(ValueError, match="positive integer"):
        AccuracyReport(AccuracyTarget(), 0.0, 0, "no observations")


def test_domain_uses_physical_mass_and_redshift_bounds_without_extrapolation():
    """Protect compiled halo calculations from queries outside their checked region.

    Notes
    -----
    A mass range of 1e6..1e10 Msun and z=0..2 includes both endpoints. Queries
    just outside either physical bound, nonfinite values, and incompatible
    broadcast shapes must fail. A single-epoch domain supplies exactly that
    epoch. These checks establish input coverage, not interpolation accuracy.
    """
    domain = MassRedshiftDomain(1e6, 1e10, 0, 2, n_mass=9, n_redshift=5)
    domain.validate(domain.mass_nodes[:, None], domain.redshift_nodes[None, :])
    np.testing.assert_array_equal(domain.mass_nodes[[0, -1]], [1e6, 1e10])
    with pytest.raises(ValueError, match="outside"):
        domain.validate(1e6 - 1, 1)
    with pytest.raises(ValueError, match="outside"):
        domain.validate(1e8, 2.001)
    with pytest.raises(ValueError):
        domain.validate([1e8, 1e9], [0, 1, 2])
    with pytest.raises(ValueError, match="finite"):
        domain.validate(np.inf, 0)
    one_epoch = MassRedshiftDomain(1e6, 1e10, 0, 0)
    np.testing.assert_array_equal(one_epoch.redshift_nodes, [0])
    with pytest.raises(ValueError, match="outside"):
        one_epoch.validate(1e8, 0.01)


@dataclass
class MutablePrescription:
    """Expose deliberately mutable toy coefficients for cache-safety checks.

    Parameters
    ----------
    coefficients : numpy.ndarray
        Dimensionless parameters standing in for a mass-loss prescription.

    Notes
    -----
    The constant label deliberately stays unchanged when coefficients change;
    state_key must include the actual mutable data affecting the calculation.
    """

    coefficients: np.ndarray
    identifier: str = "same-prescription-label"

    def state_key(self):
        """Return the physical coefficients relevant to the numerical response.

        Returns
        -------
        dict
            Explicit toy law coefficients and its physical-prescription label.
        """
        return {"coefficients": self.coefficients, "prescription": self.identifier}


def test_dependency_identity_tracks_content_and_rejects_implicit_object_identity():
    """Require recompilation when a callback's declared physical inputs change.

    Notes
    -----
    Two providers with equal numerical coefficients must share their key.
    Mutating one coefficient while keeping its label must change the key,
    while an object with no explicit dependency contract must fail. This
    checks the declared state; arbitrary hidden callback dependencies remain
    the provider author's responsibility.
    """
    first = MutablePrescription(np.array([0.2, 0.0]))
    second = MutablePrescription(np.array([0.2, 0.0]))
    original = dependency_key(first)
    assert original == dependency_key(second)
    first.coefficients[0] = 0.4
    assert original != dependency_key(first)
    with pytest.raises(TypeError, match="state_key"):
        dependency_key(object())


def test_dependency_identity_preserves_array_shape():
    """Distinguish scalar coefficients from arrays with explicit model axes.

    Notes
    -----
    Zero-, one-, and two-dimensional arrays contain the same single floating
    value and have identical data bytes. Their dependency keys must still
    differ because array axes can change a scientific provider's behavior.
    This verifies declared shape identity, not undeclared callback state.
    """
    value = np.array(0.2)
    keys = {
        dependency_key(MutablePrescription(value)),
        dependency_key(MutablePrescription(value.reshape(1))),
        dependency_key(MutablePrescription(value.reshape(1, 1))),
    }
    assert len(keys) == 3


def test_dependency_identity_normalizes_byte_order_and_memory_layout():
    """Reuse equivalent coefficients across array storage conventions.

    Notes
    -----
    A controlled coefficient matrix is represented in little- and big-endian
    storage, Fortran order, and a noncontiguous view. Equal values, dtypes,
    and logical shapes must yield the same dependency key. This protects
    reproducible cache reuse while leaving physical calibration outside
    the serialization contract.
    """
    values = np.array([[0.2, 0.4], [0.6, 0.8]], dtype="<f8")
    expected = dependency_key(MutablePrescription(values))
    equivalent = (
        values.astype(">f8"),
        np.asfortranarray(values),
        np.repeat(values, 2, axis=1)[:, ::2],
    )
    for coefficients in equivalent:
        assert dependency_key(MutablePrescription(coefficients)) == expected


@pytest.mark.parametrize(
    "kwargs",
    [dict(rtol=-1), dict(atol=np.nan), dict(rtol=True), dict(rtol=0, atol=0)],
)
def test_invalid_accuracy_target_fails_before_expensive_precomputation(kwargs):
    """Reject error budgets that cannot describe meaningful numerical accuracy.

    Parameters
    ----------
    kwargs : dict
        Negative, nonfinite, boolean, or identically zero tolerance input.

    Notes
    -----
    Each listed malformed budget must raise before any table is constructed.
    Valid-budget behavior is covered by the independent mixed-error test;
    these failures protect scientific input interpretation.
    """
    with pytest.raises(ValueError):
        AccuracyTarget(**kwargs)
