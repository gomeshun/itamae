"""Contracts for reusable numerical representations of physical models."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import asdict, dataclass
import hashlib
import json
from typing import Any

import numpy as np


def _real_finite(value: Any, name: str) -> np.ndarray:
    """Keep domain coordinates and error estimates real and finite.

    Parameters
    ----------
    value : array_like
        Numerical values in the units specified by the calling contract.
    name : str
        Quantity name for a useful input error.

    Returns
    -------
    numpy.ndarray
        Float array retaining the input shape.

    Raises
    ------
    ValueError
        If a value is complex, boolean, nonnumeric, or nonfinite.
    """
    raw = np.asarray(value)
    if raw.dtype.kind not in "iuf" or np.iscomplexobj(raw):
        raise ValueError(f"{name} must contain real finite numerical values.")
    array = np.asarray(raw, dtype=float)
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must contain real finite numerical values.")
    return array


@dataclass(frozen=True)
class AccuracyTarget:
    """Specify mixed absolute/relative targets for empirical table checks.

    Parameters
    ----------
    rtol : float
        Nonnegative relative tolerance for a physical quantity.
    atol : float
        Nonnegative absolute tolerance in that quantity's units.
    derivative_rtol : float
        Relative tolerance for derivatives, assessed independently of values.
    derivative_atol : float
        Absolute tolerance in the units of the derivative being checked.

    Notes
    -----
    A check passes when ``abs(actual-reference) <= atol + rtol*abs(reference)``.
    These are numerical targets against an explicitly chosen reference. They
    become neither a physical calibration nor a uniform mathematical error
    bound merely because finitely many validation samples pass. A compiler
    must document the physical quantity and derivative used in its report.
    """

    rtol: float = 1e-3
    atol: float = 1e-10
    derivative_rtol: float = 1e-2
    derivative_atol: float = 1e-10

    def __post_init__(self) -> None:
        """Validate meaningful value and derivative error budgets.

        Raises
        ------
        ValueError
            If a tolerance is negative, nonscalar, or nonfinite, or both
            tolerances in one mixed budget are zero.
        """
        for name in ("rtol", "atol", "derivative_rtol", "derivative_atol"):
            value = _real_finite(getattr(self, name), name)
            if value.ndim or value < 0:
                raise ValueError(f"{name} must be a nonnegative finite scalar.")
            object.__setattr__(self, name, float(value))
        if self.rtol == self.atol == 0 or self.derivative_rtol == self.derivative_atol == 0:
            raise ValueError("Each error budget needs a positive relative or absolute tolerance.")

    def scaled_error(self, actual: Any, reference: Any, *, derivative: bool = False) -> np.ndarray:
        """Measure numerical disagreement in units of the requested tolerance.

        Parameters
        ----------
        actual, reference : array_like
            Finite broadcastable candidate and reference values, in the same
            physical units. The reference sets the relative-error scale.
        derivative : bool
            Select the separately specified derivative error budget.

        Returns
        -------
        numpy.ndarray
            Nonnegative error ratios. A ratio at most one passes; a nonzero
            error with a zero budget has infinite ratio.
        """
        values, expected = np.broadcast_arrays(
            _real_finite(actual, "actual"), _real_finite(reference, "reference")
        )
        relative = self.derivative_rtol if derivative else self.rtol
        absolute = self.derivative_atol if derivative else self.atol
        budget = absolute + relative * np.abs(expected)
        error = np.abs(values - expected)
        result = np.full(error.shape, np.inf)
        np.divide(error, budget, out=result, where=budget > 0)
        return np.where((error == 0) & (budget == 0), 0.0, result)

    def accepts(self, actual: Any, reference: Any, *, derivative: bool = False) -> np.ndarray:
        """Compare each sample with its numerical accuracy budget.

        Parameters
        ----------
        actual, reference : array_like
            Candidate and reference values with broadcastable shapes and
            matching physical units.
        derivative : bool
            Use the derivative budget instead of the value budget.

        Returns
        -------
        numpy.ndarray
            Boolean pass mask with the broadcast shape.
        """
        return self.scaled_error(actual, reference, derivative=derivative) <= 1


@dataclass(frozen=True)
class AccuracyReport:
    """Record finite-sample evidence supporting a compiled representation.

    Parameters
    ----------
    target : AccuracyTarget
        Requested value and derivative tolerances.
    max_scaled_error : float
        Largest observed value error divided by its mixed error budget.
    sample_count : int
        Number of validation points compared with the stated reference.
    method : str
        Description of the reference, checked quantities, and sampling rule.
    derivative_max_scaled_error : float, optional
        Largest observed scaled derivative error, when assessed.

    Notes
    -----
    A passing report refers to these validation samples. The direct solver's
    quadrature/ODE error, model assumptions, and unsampled behavior require
    their own assessment. A report is deliberately distinct from a certified
    error bound.
    """

    target: AccuracyTarget
    max_scaled_error: float
    sample_count: int
    method: str
    derivative_max_scaled_error: float | None = None

    def __post_init__(self) -> None:
        """Reject reports with ambiguous references or invalid error statistics.

        Raises
        ------
        ValueError
            If the count, method, target, or nonnegative error ratios are
            invalid. Infinite ratios are retained as explicit failed checks.
        """
        if not isinstance(self.target, AccuracyTarget):
            raise ValueError("target must be an AccuracyTarget.")
        if (
            isinstance(self.sample_count, (bool, np.bool_))
            or not isinstance(self.sample_count, (int, np.integer))
            or self.sample_count < 1
        ):
            raise ValueError("sample_count must be a positive integer.")
        if not isinstance(self.method, str) or not self.method.strip():
            raise ValueError("method must describe the numerical reference and checked samples.")
        for name in ("max_scaled_error", "derivative_max_scaled_error"):
            value = getattr(self, name)
            if value is None and name == "derivative_max_scaled_error":
                continue
            array = np.asarray(value)
            if array.dtype.kind not in "iuf" or array.ndim or np.isnan(array) or array < 0:
                raise ValueError(f"{name} must be a nonnegative scalar error ratio.")
            object.__setattr__(self, name, float(array))
        object.__setattr__(self, "sample_count", int(self.sample_count))

    @property
    def passed(self) -> bool:
        """Report whether every recorded empirical error meets its target.

        Returns
        -------
        bool
            True when the value ratio and every assessed derivative ratio
            are at most one. Unmeasured derivatives remain explicitly None.
        """
        return self.max_scaled_error <= 1 and (
            self.derivative_max_scaled_error is None or self.derivative_max_scaled_error <= 1
        )

    def as_dict(self) -> dict[str, Any]:
        """Expose numerical validation evidence for calculation metadata.

        Returns
        -------
        dict
            Copy of report fields, the pass result, and an explicit empirical
            status so downstream results retain the meaning of the evidence.
        """
        return {**asdict(self), "passed": self.passed, "kind": "empirical"}


@dataclass(frozen=True)
class MassRedshiftDomain:
    """Define a finite mass/redshift region and an initial interpolation grid.

    Parameters
    ----------
    mass_min, mass_max : float
        Strictly increasing positive halo masses in solar masses.
    z_min, z_max : float
        Nonnegative redshift bounds. Equal bounds select one epoch.
    n_mass : int
        Initial number of logarithmically spaced mass nodes, at least four.
    n_redshift : int
        Initial number of linearly spaced redshift nodes, at least four for
        an interval. A single-epoch domain always has one redshift node.

    Notes
    -----
    A compiler may refine this initial grid while preserving the physical
    bounds. Query validation rejects extrapolation; extending a domain is an
    explicit new compilation request.
    """

    mass_min: float
    mass_max: float
    z_min: float = 0.0
    z_max: float = 10.0
    n_mass: int = 65
    n_redshift: int = 33

    def __post_init__(self) -> None:
        """Validate the physical bounds and the initial interpolation resolution.

        Raises
        ------
        ValueError
            If bounds are nonfinite or unphysical, or grid sizes are invalid.
        """
        for name in ("mass_min", "mass_max", "z_min", "z_max"):
            value = _real_finite(getattr(self, name), name)
            if value.ndim:
                raise ValueError(f"{name} must be scalar.")
            object.__setattr__(self, name, float(value))
        if not 0 < self.mass_min < self.mass_max:
            raise ValueError("Mass bounds must satisfy 0 < mass_min < mass_max.")
        if not 0 <= self.z_min <= self.z_max:
            raise ValueError("Redshift bounds must satisfy 0 <= z_min <= z_max.")
        for name in ("n_mass", "n_redshift"):
            value = getattr(self, name)
            lower = 1 if name == "n_redshift" and self.z_min == self.z_max else 4
            if (
                isinstance(value, (bool, np.bool_))
                or not isinstance(value, (int, np.integer))
                or value < lower
            ):
                raise ValueError(f"{name} must be an integer >= {lower}.")
            object.__setattr__(self, name, int(value))
        if self.z_min == self.z_max:
            object.__setattr__(self, "n_redshift", 1)

    @property
    def mass_nodes(self) -> np.ndarray:
        """Generate the logarithmic mass grid in solar masses.

        Returns
        -------
        numpy.ndarray
            New positive array of shape ``(n_mass,)`` including both bounds.
        """
        return np.geomspace(self.mass_min, self.mass_max, self.n_mass)

    @property
    def redshift_nodes(self) -> np.ndarray:
        """Generate the increasing redshift grid.

        Returns
        -------
        numpy.ndarray
            New dimensionless array of shape ``(n_redshift,)``.
        """
        return np.linspace(self.z_min, self.z_max, self.n_redshift)

    @property
    def identifier(self) -> str:
        """Identify physical bounds and numerical resolution for provenance.

        Returns
        -------
        str
            Content-based identity of this domain specification.
        """
        return "mass-redshift:" + _digest(asdict(self))

    def validate(self, mass: Any, z: Any) -> None:
        """Require broadcastable queries inside the compiled physical domain.

        Parameters
        ----------
        mass : array_like
            Halo masses in solar masses.
        z : array_like
            Dimensionless redshifts broadcastable with mass.

        Raises
        ------
        ValueError
            If coordinates are malformed, nonfinite, or outside the domain.
        """
        masses, redshifts = np.broadcast_arrays(_real_finite(mass, "mass"), _real_finite(z, "z"))
        if np.any((masses < self.mass_min) | (masses > self.mass_max)):
            raise ValueError("Mass query is outside the compiled domain; compile a wider domain.")
        if np.any((redshifts < self.z_min) | (redshifts > self.z_max)):
            raise ValueError(
                "Redshift query is outside the compiled domain; compile a wider domain."
            )


def _canonical(value: Any) -> Any:
    """Encode dependency state by content without process-specific addresses.

    Parameters
    ----------
    value : object
        JSON-like state or a real numerical NumPy scalar/array. Mapping keys
        are strings; sequences retain order.

    Returns
    -------
    object
        JSON-serializable content with array shape and dtype retained.

    Raises
    ------
    TypeError
        If an unsupported object or nonstring mapping key is supplied.
    ValueError
        If numerical state contains nonfinite values.

    Notes
    -----
    Array bytes use a common byte order and contiguous layout, while shape
    describes the original array, including zero-dimensional inputs. This
    keeps distinct model axes from sharing a compiled dependency identity.
    """
    if isinstance(value, np.ndarray):
        if value.dtype.kind not in "biuf":
            raise TypeError("Dependency arrays must contain boolean or real numerical data.")
        if not np.all(np.isfinite(value)):
            raise ValueError("Dependency arrays must be finite.")
        canonical = np.ascontiguousarray(value.astype(value.dtype.newbyteorder("<")))
        return {
            "array_dtype": canonical.dtype.str,
            "shape": list(value.shape),
            "sha256": hashlib.sha256(canonical.tobytes()).hexdigest(),
        }
    if isinstance(value, np.generic):
        return _canonical(value.item())
    if value is None or isinstance(value, (str, bool, int)):
        return value
    if isinstance(value, float):
        if not np.isfinite(value):
            raise ValueError("Dependency numbers must be finite.")
        return value
    if isinstance(value, Mapping):
        if not all(isinstance(key, str) for key in value):
            raise TypeError("Dependency mapping keys must be strings.")
        return {key: _canonical(item) for key, item in sorted(value.items())}
    if isinstance(value, (tuple, list)):
        return [_canonical(item) for item in value]
    raise TypeError("Dependency state must use explicit values, not callbacks or object reprs.")


def _digest(value: Any) -> str:
    """Hash an explicitly declared numerical or physical dependency state.

    Parameters
    ----------
    value : object
        State accepted by the canonical dependency encoder.

    Returns
    -------
    str
        SHA256 digest with deterministic mapping order and array content.
    """
    content = json.dumps(_canonical(value), sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(content.encode("utf-8")).hexdigest()


def dependency_key(value: Any) -> str:
    """Identify all declared dependencies before reusing numerical tables.

    Parameters
    ----------
    value : object
        A provider with ``state_key()`` or a nonempty string ``identifier``.
        Mutable providers must implement ``state_key()`` with every value
        affecting their calculation, including captured callback parameters.

    Returns
    -------
    str
        SHA256 content identity including the provider's qualified type.

    Raises
    ------
    TypeError
        If the provider has no explicit identity or returns unsupported state.

    Notes
    -----
    A string identifier is a provider contract: its owner is responsible for
    changing it when its physical or numerical inputs change. Process memory
    addresses and callback names alone cannot establish safe cache reuse.
    """
    key = getattr(value, "state_key", None)
    if callable(key):
        state = key()
    else:
        state = getattr(value, "identifier", None)
        if not isinstance(state, str) or not state:
            raise TypeError("A reusable dependency must supply state_key() or a stable identifier.")
    return _digest({"type": f"{type(value).__module__}.{type(value).__qualname__}", "state": state})
