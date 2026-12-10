"""Immutable host trajectories and expected-count accretion measures."""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass, field
from hashlib import sha256
import json
from types import MappingProxyType
from typing import Any

import numpy as np
from numpy.polynomial.legendre import leggauss


def _vector(value: Any, name: str) -> np.ndarray:
    """Copy a finite one-dimensional physical coordinate into immutable storage.

    Parameters
    ----------
    value : array_like
        Real one-dimensional values, in units declared by the caller.
    name : str
        Quantity name used to identify invalid scientific input.

    Returns
    -------
    numpy.ndarray
        Float64 array backed by immutable bytes, with the original shape.

    Raises
    ------
    ValueError
        If values are complex, nonnumeric, nonfinite or not one-dimensional.
    """
    array = np.asarray(value)
    if array.ndim != 1 or array.dtype.kind not in "iuf":
        raise ValueError(f"{name} must be a real one-dimensional array.")
    array = np.asarray(array, dtype=np.float64)
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must contain finite values.")
    return np.frombuffer(array.tobytes(), dtype=np.float64)


def _edges(value: Any, name: str, *, positive: bool = False) -> np.ndarray:
    """Validate integration-cell edges before attaching number-measure weights.

    Parameters
    ----------
    value : array_like
        One-dimensional increasing cell boundaries.
    name : str
        Physical axis name for diagnostics.
    positive : bool, optional
        Require positive boundaries, as needed for logarithmic mass cells.

    Returns
    -------
    numpy.ndarray
        Immutable finite increasing boundaries with at least two entries.

    Raises
    ------
    ValueError
        If cells have zero/negative width or a logarithm is undefined.
    """
    array = _vector(value, name)
    if len(array) < 2 or np.any(np.diff(array) <= 0):
        raise ValueError(f"{name} must have at least two strictly increasing edges.")
    if positive and np.any(array <= 0):
        raise ValueError(f"{name} must be positive.")
    return array


def _fingerprint(label: str, arrays: tuple[np.ndarray, ...], settings: Any) -> str:
    """Identify fixed physical coordinates so cached host responses remain valid.

    Parameters
    ----------
    label : str
        Scientific object type and representation version.
    arrays : tuple of numpy.ndarray
        Canonical float arrays whose contents affect the represented measure.
    settings : object
        JSON-serializable physical conventions such as cosmology or mass definition.

    Returns
    -------
    str
        Versioned SHA-256 identity independent of Python object addresses.
    """
    digest = sha256(json.dumps(settings, sort_keys=True, separators=(",", ":")).encode())
    for array in arrays:
        digest.update(str(array.shape).encode())
        digest.update(np.asarray(array, dtype="<f8").tobytes())
    return f"{label}:{digest.hexdigest()}"


@dataclass(frozen=True, slots=True, eq=False)
class HostMassHistory:
    """Specify a fixed host's mass growth, independently of subhalo abundance.

    Parameters
    ----------
    redshift : array_like, shape (n,)
        Nonnegative strictly increasing redshifts with at least two nodes.
    mass : array_like, shape (n,)
        Positive host masses in Msun, using ``mass_definition`` throughout.
    cosmology_identifier : str
        Identity of the cosmology used to construct this host trajectory.
    mass_definition : str, optional
        Halo mass convention, for example ``"200c"`` or ``"vir"``.

    Notes
    -----
    Evaluation linearly interpolates ln(mass) in redshift. The tabulated domain
    is part of the physical input; calls outside it raise ValueError. Monotonic
    mass growth is a choice of input model rather than a container constraint.
    Immutable copied coordinates make ``identifier`` suitable for checking a
    compiled evolution response against a new accretion source.
    """

    redshift: np.ndarray
    mass: np.ndarray
    cosmology_identifier: str = field(kw_only=True)
    mass_definition: str = field(default="200c", kw_only=True)
    identifier: str = field(init=False)

    def __post_init__(self) -> None:
        """Validate and freeze the host trajectory and its physical conventions.

        Raises
        ------
        ValueError
            If axes, masses, cosmology identity or mass convention are invalid.
        """
        redshift = _edges(self.redshift, "host redshift")
        mass = _vector(self.mass, "host mass")
        if np.any(redshift < 0) or mass.shape != redshift.shape or np.any(mass <= 0):
            raise ValueError("Host mass must be positive and aligned with nonnegative redshift.")
        for name in ("cosmology_identifier", "mass_definition"):
            value = getattr(self, name)
            if not isinstance(value, str) or not value.strip():
                raise ValueError(f"{name} must be a nonempty string.")
        object.__setattr__(self, "redshift", redshift)
        object.__setattr__(self, "mass", mass)
        object.__setattr__(
            self,
            "identifier",
            _fingerprint(
                "host-mass-history:v1",
                (redshift, mass),
                [self.cosmology_identifier, self.mass_definition, "log-mass-linear-redshift"],
            ),
        )

    @property
    def domain(self) -> tuple[float, float]:
        """Return the closed redshift interval covered by the host trajectory.

        Returns
        -------
        tuple of float
            Minimum and maximum dimensionless redshift.
        """
        return float(self.redshift[0]), float(self.redshift[-1])

    def __call__(self, redshift: Any) -> np.ndarray:
        """Evaluate the host mass at scalar or array redshifts.

        Parameters
        ----------
        redshift : float or array_like
            Finite dimensionless redshift within ``domain``.

        Returns
        -------
        numpy.ndarray
            Positive host mass in Msun with the query shape.

        Raises
        ------
        ValueError
            If any point lies outside the declared host trajectory.
        """
        z = np.asarray(redshift)
        if z.dtype.kind not in "iuf":
            raise ValueError("Host redshift queries must be real numerical values.")
        z = np.asarray(z, dtype=float)
        if np.any(~np.isfinite(z)) or np.any(z < self.redshift[0]) or np.any(z > self.redshift[-1]):
            raise ValueError(f"Host redshift query must lie in {self.domain}.")
        return np.exp(np.interp(z, self.redshift, np.log(self.mass)))


@dataclass(frozen=True, slots=True, eq=False)
class SubhaloAccretionHistory:
    """Store an incoming subhalo number measure from quadrature or resolved events.

    Parameters
    ----------
    mass : array_like, shape (n,)
        Positive accreted masses in Msun, in the host's mass convention.
    redshift : array_like, shape (n,)
        Nonnegative accretion redshifts inside ``host_history.domain``.
    weights : array_like, shape (n,)
        Nonnegative number weights at each node. Quadrature sources use expected
        counts, already including integration-cell widths and concentration/orbit
        probabilities when present. Resolved tree events use unit counts; their
        metadata records this realized-count interpretation.
    host_history : HostMassHistory
        Fixed host growth and cosmology, distinct from this incoming source.
    concentration : array_like, shape (n,), optional
        Positive concentrations already assigned at accretion. Omit when the
        evolution model supplies its own concentration prescription.
    metadata : mapping, optional
        Descriptive source provenance. Physical identity is based on all numeric
        coordinates, weights, concentration and the host identity.

    Notes
    -----
    The represented measure is sum_i weights[i] delta_(mass[i], redshift[i]).
    Its normalization is the expected count for an intensity model, or the
    realized count for events extracted from a tree, with no requirement to sum
    to one. The measure contains one-point event information. Ancestry, merger
    delays and event correlations require additional information when building
    a tree from it. Coordinate arrays are copied into immutable storage.
    """

    mass: np.ndarray
    redshift: np.ndarray
    weights: np.ndarray
    host_history: HostMassHistory = field(kw_only=True)
    concentration: np.ndarray | None = field(default=None, kw_only=True)
    metadata: Mapping[str, Any] = field(default_factory=dict, kw_only=True)
    identifier: str = field(init=False)

    def __post_init__(self) -> None:
        """Freeze aligned source nodes and protect nonnegative number weights.

        Raises
        ------
        TypeError
            If host growth is not represented by HostMassHistory.
        ValueError
            If shapes differ or coordinates/weights are physically invalid.
        """
        if not isinstance(self.host_history, HostMassHistory):
            raise TypeError("host_history must be a HostMassHistory.")
        mass = _vector(self.mass, "accretion mass")
        redshift = _vector(self.redshift, "accretion redshift")
        weights = _vector(self.weights, "accretion weights")
        if mass.shape != redshift.shape or weights.shape != mass.shape:
            raise ValueError("Accretion mass, redshift and weights must share one flat shape.")
        if np.any(mass <= 0) or np.any(redshift < 0) or np.any(weights < 0):
            raise ValueError("Accretion mass must be positive; redshift and weights nonnegative.")
        self.host_history(redshift)
        arrays = [mass, redshift, weights]
        if self.concentration is not None:
            concentration = _vector(self.concentration, "accretion concentration")
            if concentration.shape != mass.shape or np.any(concentration <= 0):
                raise ValueError("Accretion concentrations must be positive and node-aligned.")
            object.__setattr__(self, "concentration", concentration)
            arrays.append(concentration)
        object.__setattr__(self, "mass", mass)
        object.__setattr__(self, "redshift", redshift)
        object.__setattr__(self, "weights", weights)
        object.__setattr__(self, "metadata", MappingProxyType(dict(self.metadata)))
        object.__setattr__(
            self,
            "identifier",
            _fingerprint(
                "subhalo-accretion:v1",
                tuple(arrays),
                [self.host_history.identifier, self.concentration is not None],
            ),
        )

    @property
    def total_number(self) -> float:
        """Return the integrated number accreted over the represented domain.

        Returns
        -------
        float
            Sum of the incoming weights: an expected or realized count according
            to the explicitly chosen source interpretation.
        """
        return self.integrate(np.ones_like(self.mass))

    def integrate(self, values: Any) -> float:
        """Integrate an observable against the incoming number measure.

        Parameters
        ----------
        values : array_like or callable
            Values aligned with source nodes, or ``values(mass, redshift)``.
            A scalar observable is broadcast over every node.

        Returns
        -------
        float
            Sum of observable values times expected counts, in observable units.

        Raises
        ------
        ValueError
            If values are nonfinite, complex, misaligned or the sum overflows.
        """
        array = np.asarray(values(self.mass, self.redshift) if callable(values) else values)
        if array.dtype.kind not in "biuf":
            raise ValueError("Accretion observables must be real numerical values.")
        if array.shape not in ((), self.mass.shape) or np.any(~np.isfinite(array)):
            raise ValueError("Accretion observables must be finite and scalar or node-aligned.")
        with np.errstate(over="raise", invalid="raise"):
            try:
                result = float(np.sum(array * self.weights))
            except FloatingPointError as error:
                raise ValueError("The accretion integral must be finite.") from error
        return result

    def with_weights(self, weights: Any) -> SubhaloAccretionHistory:
        """Construct a new source on the same nodes for response-table reuse.

        Parameters
        ----------
        weights : array_like, shape (n,)
            Replacement nonnegative expected-count weights, already integrated
            over any source/concentration quadrature.

        Returns
        -------
        SubhaloAccretionHistory
            Independent source sharing the same fixed host and coordinates.
        """
        return type(self)(
            self.mass,
            self.redshift,
            weights,
            host_history=self.host_history,
            concentration=self.concentration,
            metadata=self.metadata,
        )

    @classmethod
    def from_density(
        cls,
        density: Callable[[Any, Any], Any],
        *,
        mass_edges: Any,
        redshift_edges: Any,
        host_history: HostMassHistory,
        quadrature_order: int = 2,
        concentration: Callable[[Any, Any], Any] | None = None,
        metadata: Mapping[str, Any] | None = None,
    ) -> SubhaloAccretionHistory:
        """Discretize dN/(d ln mass dz) with positive product Gauss quadrature.

        Parameters
        ----------
        density : callable
            ``density(mass, redshift)`` returning nonnegative dN/dln(mass)/dz.
            Inputs are broadcast flat node arrays, in Msun and redshift.
        mass_edges : array_like
            Positive increasing physical mass edges in Msun. Integration uses
            their natural logarithms, with no extra mass Jacobian afterwards.
        redshift_edges : array_like
            Increasing redshift edges within the host domain. This density is
            per redshift; a density per cosmic time needs |dt/dz| supplied by
            the physical source model.
        host_history : HostMassHistory
            Fixed host growth for the incoming source.
        quadrature_order : int, optional
            Positive number of Gauss-Legendre nodes per cell in each axis.
        concentration : callable, optional
            ``concentration(mass, redshift)`` giving deterministic concentrations.
            A scatter model can instead construct expanded weighted nodes.
        metadata : mapping, optional
            Descriptive provenance to retain with the discretized measure.

        Returns
        -------
        SubhaloAccretionHistory
            Immutable flat nodes with each dln(mass) and dz weight included once.

        Raises
        ------
        ValueError
            If edges, quadrature order or evaluated source values are invalid.
        """
        mass_edges = _edges(mass_edges, "mass_edges", positive=True)
        redshift_edges = _edges(redshift_edges, "redshift_edges")
        host_history(redshift_edges)
        if (
            isinstance(quadrature_order, bool)
            or not isinstance(quadrature_order, (int, np.integer))
            or quadrature_order < 1
        ):
            raise ValueError("quadrature_order must be a positive integer.")
        nodes, weights = leggauss(quadrature_order)
        ln_edges = np.log(mass_edges)
        ln_half = np.diff(ln_edges) / 2
        z_half = np.diff(redshift_edges) / 2
        ln_nodes = ((ln_edges[:-1] + ln_edges[1:])[:, None] / 2 + ln_half[:, None] * nodes).ravel()
        z_nodes = (
            (redshift_edges[:-1] + redshift_edges[1:])[:, None] / 2 + z_half[:, None] * nodes
        ).ravel()
        mass, redshift = np.meshgrid(np.exp(ln_nodes), z_nodes, indexing="ij")
        mass, redshift = mass.ravel(), redshift.ravel()
        cell_weights = np.multiply.outer(
            (ln_half[:, None] * weights).ravel(), (z_half[:, None] * weights).ravel()
        ).ravel()
        source = np.asarray(density(mass, redshift))
        if source.dtype.kind not in "iuf" or source.shape not in ((), mass.shape):
            raise ValueError(
                "The accretion density must be scalar or aligned with quadrature nodes."
            )
        with np.errstate(over="raise", invalid="raise"):
            try:
                count = source * cell_weights
            except FloatingPointError as error:
                raise ValueError("Accretion quadrature weights must be finite.") from error
        c = (
            None
            if concentration is None
            else np.broadcast_to(concentration(mass, redshift), mass.shape)
        )
        return cls(
            mass,
            redshift,
            count,
            host_history=host_history,
            concentration=c,
            metadata={} if metadata is None else metadata,
        )
