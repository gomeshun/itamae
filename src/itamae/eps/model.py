"""Extended Press-Schechter statistics at a common variance reference epoch."""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from itamae.accretion import HostMassHistory, SubhaloAccretionHistory


def _real(value: Any, name: str) -> np.ndarray:
    """Validate real finite excursion-set coordinates before probability arithmetic.

    Parameters
    ----------
    value : array_like
        Scalar or array numerical input in the caller's stated convention.
    name : str
        Variance, barrier, mass or epoch name for diagnostics.

    Returns
    -------
    numpy.ndarray
        Finite floating-point array with unchanged shape.

    Raises
    ------
    ValueError
        If the input is complex, nonnumeric or nonfinite.
    """
    array = np.asarray(value)
    if array.dtype.kind not in "iuf" or np.any(~np.isfinite(array)):
        raise ValueError(f"{name} must contain finite real values.")
    return np.asarray(array, dtype=float)


def _aligned(value: Any, shape: tuple[int, ...], name: str) -> np.ndarray:
    """Keep numerical outputs aligned with the requested progenitor nodes.

    Parameters
    ----------
    value : array_like
        Physical quantity returned by a variance, barrier or crossing model.
    shape : tuple of int
        Requested broadcast node shape.
    name : str
        Physical quantity name used in a shape diagnostic.

    Returns
    -------
    numpy.ndarray
        Finite real output broadcast from a scalar or retaining exactly shape.

    Raises
    ------
    ValueError
        If a model returns extra axes or otherwise misaligns physical nodes.
    """
    array = _real(value, name)
    if array.shape not in ((), shape):
        raise ValueError(f"{name} must be scalar or have the query shape {shape}.")
    return np.broadcast_to(array, shape)


def _component_identifier(component: Any) -> str:
    """Record available model provenance without inventing a callback version.

    Parameters
    ----------
    component : object
        Physical law or a bound cosmology method.

    Returns
    -------
    str
        Explicit identifier, identified owner's method, or ``user-supplied``.
        The unresolved label is descriptive and never used as a cache key.
    """
    identifier = getattr(component, "identifier", None)
    if identifier is not None:
        return str(identifier)
    owner = getattr(component, "__self__", None)
    if owner is not None and getattr(owner, "identifier", None) is not None:
        return f"{owner.identifier}:{component.__name__}"
    return "user-supplied"


def _cosmology_identifier(component: Any) -> str | None:
    """Read an explicitly associated cosmology before combining source models.

    Parameters
    ----------
    component : object
        Physical quantity with cosmology_identifier, or a bound cosmology method.

    Returns
    -------
    str or None
        Known cosmology identity. None denotes an unspecified context, which
        callers must keep scientifically consistent themselves.
    """
    identity = getattr(component, "cosmology_identifier", None)
    owner = getattr(component, "__self__", None)
    if identity is None and owner is not None:
        identity = getattr(owner, "cosmology_identifier", None)
        if (
            identity is None
            and callable(getattr(owner, "H", None))
            and callable(getattr(owner, "rho_m", None))
        ):
            identity = getattr(owner, "identifier", None)
    return None if identity is None else str(identity)


@dataclass(frozen=True, slots=True)
class MarkovFirstCrossing:
    r"""Evaluate the constant-barrier Brownian first-crossing density in variance.

    Notes
    -----
    The conditional density is
    f(Delta S, Delta omega) = Delta omega exp[-Delta omega**2/(2 Delta S)]
    / [sqrt(2 pi) Delta S**(3/2)]. It assumes Markov walks (the usual sharp-k
    construction) and a barrier independent of smoothing scale. A different
    window does not by itself establish this assumption; use another crossing
    prescription when scale correlations are required.

    References
    ----------
    Lacey & Cole (1993), Eq. (2.15), doi:10.1093/mnras/262.3.627.
    """

    identifier: str = field(default="markov-constant-barrier:v1", init=False)

    def __call__(self, delta_variance: Any, delta_barrier: Any) -> np.ndarray:
        """Evaluate f(Delta S, Delta omega) without double-counting growth.

        Parameters
        ----------
        delta_variance : float or array_like
            Nonnegative dimensionless variance difference, evaluated at a common
            reference redshift. Zero returns the continuous zero limit for
            strictly positive ``delta_barrier``.
        delta_barrier : float or array_like
            Positive barrier difference between earlier and later epochs.

        Returns
        -------
        numpy.ndarray
            Density per unit Delta S with broadcast input shape.

        Raises
        ------
        ValueError
            If Delta S is negative, Delta omega is nonpositive, or the result
            exceeds finite floating-point representation. Delta omega=0 is a
            delta measure and is handled outside this continuous density.

        References
        ----------
        Lacey & Cole (1993), Eq. (2.15), doi:10.1093/mnras/262.3.627.
        """
        ds, dw = np.broadcast_arrays(
            _real(delta_variance, "delta_variance"), _real(delta_barrier, "delta_barrier")
        )
        if np.any(ds < 0) or np.any(dw <= 0):
            raise ValueError("First crossing requires delta_variance >= 0 and delta_barrier > 0.")
        result = np.zeros(ds.shape, dtype=float)
        positive = ds > 0
        with np.errstate(over="ignore", under="ignore", divide="ignore"):
            log_density = (
                np.log(dw[positive])
                - 0.5 * np.log(2 * np.pi)
                - 1.5 * np.log(ds[positive])
                - 0.5 * (dw[positive] / np.sqrt(ds[positive])) ** 2
            )
            result[positive] = np.exp(log_density)
        if np.any(~np.isfinite(result)):
            raise ValueError("First-crossing density exceeds finite numerical representation.")
        return result


@dataclass(frozen=True, slots=True)
class ExtendedPressSchechter:
    """Connect a mass variance, collapse barrier and explicit accretion model.

    Parameters
    ----------
    variance : MassVariance or compatible object
        Callable S(mass,z), with derivative(mass,z,wrt="ln_mass"). The classical
        conditional mass function always uses S(mass,0) for both masses.
    barrier : callable
        ``barrier(z)`` in the same reference-epoch convention, conventionally
        omega(z)=delta_c/D(z) with D(0)=1.
    first_crossing : callable, optional
        ``first_crossing(delta_variance, delta_barrier)`` returning a density in
        variance. Default is the Markov, constant-barrier solution.
    accretion_model : callable, optional
        ``accretion_model(eps, mass, redshift, host_history)`` returning
        dN_acc/(d ln mass dz). This is an explicit physical mapping from
        progenitor/merger statistics to incoming subhaloes.

    Notes
    -----
    A progenitor conditional distribution at one epoch and a rate of distinct
    accretion events carry different meanings. The accretion mapping is thus
    supplied explicitly. Growth enters through the barrier while the variance
    reference remains z=0; this prevents applying growth twice.

    References
    ----------
    Lacey & Cole (1993), Eq. (2.15), doi:10.1093/mnras/262.3.627.
    """

    variance: Any
    barrier: Callable[[Any], Any]
    first_crossing: Callable[[Any, Any], Any] = field(default_factory=MarkovFirstCrossing)
    accretion_model: Callable[[Any, Any, Any, HostMassHistory], Any] | None = None

    def __post_init__(self) -> None:
        """Require explicit probability and abundance providers before computation.

        Raises
        ------
        TypeError
            If required physical quantities cannot be evaluated as functions.

        References
        ----------
        Lacey & Cole (1993), doi:10.1093/mnras/262.3.627; the implemented
        conditional distribution uses their common-reference variance convention.
        """
        if not callable(self.variance) or not callable(getattr(self.variance, "derivative", None)):
            raise TypeError("variance must evaluate S(m,z) and its mass derivative.")
        if not callable(self.barrier) or not callable(self.first_crossing):
            raise TypeError("barrier and first_crossing must be callable.")
        if self.accretion_model is not None and not callable(self.accretion_model):
            raise TypeError("accretion_model must be callable when supplied.")
        self._check_cosmology()

    def _check_cosmology(self, host_history: HostMassHistory | None = None) -> None:
        """Require agreement among all explicitly declared source cosmologies.

        Parameters
        ----------
        host_history : HostMassHistory, optional
            Host growth to combine with the EPS physical prescriptions.

        Raises
        ------
        ValueError
            If known variance, barrier, source or host cosmologies differ.
        """
        identities = {
            _cosmology_identifier(component)
            for component in (
                self.variance,
                self.barrier,
                self.first_crossing,
                self.accretion_model,
            )
        }
        identities.discard(None)
        if host_history is not None:
            identities.add(host_history.cosmology_identifier)
        if len(identities) > 1:
            raise ValueError(
                "EPS variance, barrier, accretion model and host must share one cosmology."
            )

    def progenitor_mass_function(
        self,
        mass: Any,
        redshift: Any,
        *,
        descendant_mass: Any,
        descendant_redshift: Any = 0.0,
    ) -> np.ndarray:
        r"""Evaluate the conditional progenitor abundance dN/dln(mass).

        Parameters
        ----------
        mass : float or array_like
            Positive progenitor mass in Msun, in the variance's mass convention.
        redshift : float or array_like
            Earlier nonnegative epoch, strictly above ``descendant_redshift``.
        descendant_mass : float or array_like
            Positive later-time descendant mass in the same convention.
        descendant_redshift : float or array_like, optional
            Later nonnegative epoch, default zero.

        Returns
        -------
        numpy.ndarray
            (M_desc/m) f(S(m,0)-S(M_desc,0), omega(z)-omega(z_desc))
            times |dS/dln(m)|, with broadcast input shape. Masses at or above the
            descendant mass have zero continuous density.

        Raises
        ------
        ValueError
            If epochs have the wrong order, masses are invalid, the variance
            increases with mass, or the barrier fails the required ordering.

        Notes
        -----
        This computes an expected number of progenitors at one earlier epoch.
        Accretion rates additionally require ``accretion_model``. The same-epoch
        delta measure is outside the supported continuous-density domain.

        References
        ----------
        Lacey & Cole (1993), Eq. (2.15), doi:10.1093/mnras/262.3.627; the
        mass-fraction density is converted to numbers by M_desc/m.
        """
        m, z, host, z_host = np.broadcast_arrays(
            _real(mass, "progenitor mass"),
            _real(redshift, "progenitor redshift"),
            _real(descendant_mass, "descendant mass"),
            _real(descendant_redshift, "descendant redshift"),
        )
        if np.any(m <= 0) or np.any(host <= 0) or np.any(z_host < 0) or np.any(z <= z_host):
            raise ValueError(
                "Positive masses and redshift > descendant_redshift >= 0 are required."
            )
        active = m < host
        result = np.zeros(m.shape, dtype=float)
        if not np.any(active):
            return result
        shape = m[active].shape
        progenitor_s = _aligned(self.variance(m[active], 0.0), shape, "progenitor variance")
        descendant_s = _aligned(self.variance(host[active], 0.0), shape, "descendant variance")
        ds = progenitor_s - descendant_s
        dw = _aligned(self.barrier(z[active]), shape, "progenitor barrier") - _aligned(
            self.barrier(z_host[active]), shape, "descendant barrier"
        )
        slope = _aligned(
            self.variance.derivative(m[active], 0.0, wrt="ln_mass"), shape, "variance derivative"
        )
        if (
            np.any(progenitor_s < 0)
            or np.any(descendant_s < 0)
            or np.any(ds < 0)
            or np.any(slope > 0)
        ):
            raise ValueError("EPS requires a nonnegative variance decreasing with mass.")
        if np.any(dw <= 0):
            raise ValueError("EPS requires a positive earlier-minus-later barrier difference.")
        crossing = _aligned(self.first_crossing(ds, dw), shape, "first-crossing density")
        if np.any(crossing < 0):
            raise ValueError("First-crossing probabilities must be nonnegative.")
        with np.errstate(over="raise", invalid="raise"):
            try:
                result[active] = host[active] / m[active] * crossing * (-slope)
            except FloatingPointError as error:
                raise ValueError("The progenitor abundance must be finite.") from error
        return result

    def subhalo_accretion_history(
        self,
        host_history: HostMassHistory,
        *,
        mass_edges: Any = None,
        redshift_edges: Any = None,
        domain: Any = None,
        quadrature_order: int = 2,
        concentration: Callable[[Any, Any], Any] | None = None,
        metadata: Mapping[str, Any] | None = None,
    ) -> SubhaloAccretionHistory:
        """Integrate the selected physical infall rate into a weighted history.

        Parameters
        ----------
        host_history : HostMassHistory
            Fixed host growth and mass/cosmology conventions.
        mass_edges, redshift_edges : array_like, optional
            Increasing physical mass (Msun) and redshift integration edges.
            Supply both, or use ``domain``.
        domain : MassRedshiftDomain, optional
            Uses its mass_nodes and redshift_nodes as integration-cell edges.
        quadrature_order : int, optional
            Positive Gauss-Legendre order in each logarithmic-mass/redshift cell.
        concentration : callable, optional
            Deterministic accretion concentration, if owned by this source.
        metadata : mapping, optional
            Additional descriptive provenance for the generated history.

        Returns
        -------
        SubhaloAccretionHistory
            Discretized number measure dN_acc with quadrature weights applied once.

        Raises
        ------
        ValueError
            If an explicit accretion mapping or integration domain is missing.

        Notes
        -----
        The callback receives this EPS object's progenitor statistics and the
        chosen host. Its returned rate is per unit redshift; conversion from a
        time rate belongs to that physical prescription.
        """
        accretion_model = self.accretion_model
        if accretion_model is None:
            raise ValueError("Supply accretion_model to map EPS progenitors into dN_acc/dln(m)/dz.")
        if not isinstance(host_history, HostMassHistory):
            raise TypeError("host_history must be a HostMassHistory.")
        self._check_cosmology(host_history)
        if domain is not None:
            if mass_edges is not None or redshift_edges is not None:
                raise ValueError("Supply either domain or explicit integration edges.")
            mass_edges, redshift_edges = domain.mass_nodes, domain.redshift_nodes
        if mass_edges is None or redshift_edges is None:
            raise ValueError("Supply mass_edges and redshift_edges, or a MassRedshiftDomain.")
        provenance = dict(metadata or {})
        provenance["variance_reference_redshift"] = 0.0
        provenance["source_measure"] = "dN_acc/dln(mass)/dz"
        provenance["variance_identifier"] = _component_identifier(self.variance)
        provenance["first_crossing_identifier"] = _component_identifier(self.first_crossing)
        provenance["barrier_identifier"] = _component_identifier(self.barrier)
        provenance["accretion_model_identifier"] = _component_identifier(self.accretion_model)
        provenance["cosmology_identifier"] = host_history.cosmology_identifier

        def density(mass: Any, redshift: Any) -> Any:
            """Evaluate the explicitly selected physical incoming number density.

            Parameters
            ----------
            mass, redshift : numpy.ndarray
                Flat source quadrature coordinates in Msun and redshift.

            Returns
            -------
            array_like
                Model-supplied dN_acc/dln(mass)/dz on the same nodes.
            """
            return accretion_model(self, mass, redshift, host_history)

        return SubhaloAccretionHistory.from_density(
            density,
            mass_edges=mass_edges,
            redshift_edges=redshift_edges,
            host_history=host_history,
            quadrature_order=quadrature_order,
            concentration=concentration,
            metadata=provenance,
        )
