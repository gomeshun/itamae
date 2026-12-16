"""Physical two-coordinate power spectra in canonical cosmological units."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable

import numpy as np

from itamae.compilation import dependency_key

from .spectrum import _real_array


def _provider_identity(provider: Any, fallback: str) -> str:
    """Use a provider's declared changing state for safe table reuse.

    Parameters
    ----------
    provider : object
        Scientific callable with optional state_key or identifier.
    fallback : str
        Explicit immutable-callable identity supplied by the user.

    Returns
    -------
    str
        Content identity when available, otherwise the declared fixed label.
    """
    if callable(getattr(provider, "state_key", None)) or isinstance(
        getattr(provider, "identifier", None), str
    ):
        return dependency_key(provider)
    return fallback


@dataclass(frozen=True, slots=True, init=False)
class PowerSpectrum:
    r"""Represent a density power spectrum :math:`P(k,z)`.

    Parameters
    ----------
    evaluator : callable
        ``evaluator(k, z)`` on broadcast arrays. Wavenumber is comoving
        Mpc^-1 and the returned nonnegative power is comoving Mpc^3.
    identifier : str
        Complete physical identity, including normalization, component and
        any captured parameters. Custom evaluators must keep those fixed.
    cosmology_identifier : str, optional
        Cosmological parameter identity, used to reject inconsistent variance
        and background combinations.
    component : str
        Density field whose two-point spectrum is represented.
    linear : bool
        Whether the supplied spectrum describes linear perturbations.

    Notes
    -----
    Redshift dependence is evaluated directly. A scale-independent growth law
    is an explicit optional construction through :meth:`from_reference`.
    Evaluation broadcasts scalar providers but rejects additional output axes.
    """

    evaluator: Callable
    _identifier: str
    cosmology_identifier: str | None
    component: str
    linear: bool

    def __init__(
        self,
        evaluator: Callable,
        *,
        identifier: str,
        cosmology_identifier: str | None = None,
        component: str = "total_matter",
        linear: bool = True,
    ) -> None:
        """Bind a fixed physical spectrum to a numerical provider.

        Parameters
        ----------
        evaluator : callable
            Two-coordinate provider in Mpc^-1 and Mpc^3.
        identifier : str
            Complete physical prescription identity.
        cosmology_identifier : str, optional
            Identity of the parameters used by the power calculation.
        component : str
            Density component represented by the spectrum.
        linear : bool
            State whether the spectrum is linear.

        Raises
        ------
        ValueError
            If identities are empty or the evaluator is not callable.
        """
        if not callable(evaluator):
            raise TypeError("evaluator must implement P(k, z).")
        for name, value in (("identifier", identifier), ("component", component)):
            if not isinstance(value, str) or not value.strip():
                raise ValueError(f"{name} must be a nonempty string.")
        if cosmology_identifier is not None and (
            not isinstance(cosmology_identifier, str) or not cosmology_identifier.strip()
        ):
            raise ValueError("cosmology_identifier must be a nonempty string or None.")
        if not isinstance(linear, bool):
            raise TypeError("linear must be boolean.")
        object.__setattr__(self, "evaluator", evaluator)
        object.__setattr__(self, "_identifier", identifier)
        object.__setattr__(self, "cosmology_identifier", cosmology_identifier)
        object.__setattr__(self, "component", component)
        object.__setattr__(self, "linear", linear)

    @property
    def identifier(self) -> str:
        """Identify the physical spectrum and its current provider state.

        Returns
        -------
        str
            Parameter-complete identity for numerical cache separation.
        """
        provider = _provider_identity(self.evaluator, self._identifier)
        return (
            f"power:v1:{self._identifier};provider={provider};"
            f"cosmology={self.cosmology_identifier};component={self.component};"
            f"linear={self.linear};units=Mpc^-1,Mpc^3"
        )

    @property
    def integration_breakpoints(self) -> np.ndarray:
        """Expose known spectral knots to sharp-k integration.

        Returns
        -------
        numpy.ndarray
            Positive comoving wavenumbers in Mpc^-1, or an empty array.
        """
        return np.asarray(getattr(self.evaluator, "integration_breakpoints", ()), dtype=float)

    def __call__(self, wavenumber: Any, z: Any = 0.0) -> np.ndarray:
        """Evaluate the physical spectrum at broadcast Fourier coordinates.

        Parameters
        ----------
        wavenumber : array_like
            Positive comoving wavenumber in Mpc^-1.
        z : array_like
            Nonnegative dimensionless redshift.

        Returns
        -------
        numpy.ndarray
            Nonnegative power in Mpc^3 with the broadcast input shape.

        Raises
        ------
        ValueError
            If coordinates or provider values violate the stated contract.
        """
        k = _real_array(wavenumber, "Wavenumber")
        redshift = _real_array(z, "Redshift")
        if np.any(k <= 0) or np.any(redshift < 0):
            raise ValueError("Wavenumber must be positive and redshift nonnegative.")
        k, redshift = np.broadcast_arrays(k, redshift)
        values = _real_array(self.evaluator(k, redshift), "Power spectrum")
        if values.ndim == 0:
            values = np.broadcast_to(values, k.shape)
        if values.shape != k.shape or np.any(values < 0):
            raise ValueError("Power spectrum must return aligned nonnegative values.")
        return values

    @classmethod
    def from_reference(
        cls,
        power: Any,
        *,
        growth_function: Callable,
        growth_identifier: str,
        cosmology_identifier: str | None = None,
        component: str = "total_matter",
    ) -> PowerSpectrum:
        r"""Construct the explicitly separable law :math:`P(k,z)=D^2(z)P(k,0)`.

        Parameters
        ----------
        power : callable
            Reference spectrum ``power(k)`` in canonical units, with an
            ``identifier`` property.
        growth_function : callable
            Nonnegative growth normalized to unity at redshift zero.
        growth_identifier : str
            Complete growth prescription identity.
        cosmology_identifier : str, optional
            Parameters shared with the reference spectrum and growth. Defaults
            to the reference spectrum's ``cosmology_identifier`` when present.
            An explicit identity must agree with a tagged reference.
        component : str
            Matter component whose growth is modeled.

        Returns
        -------
        PowerSpectrum
            Spectrum with explicit scale-independent growth and the reference's
            linearity flag when supplied. Separable growth does not render
            a nonlinear reference linear.

        Raises
        ------
        ValueError
            If the growth normalization or identities are inconsistent.
        """
        if not callable(power) or not isinstance(getattr(power, "identifier", None), str):
            raise ValueError("Reference power requires a callable and physical identifier.")
        reference_cosmology = getattr(power, "cosmology_identifier", None)
        if cosmology_identifier is None:
            cosmology_identifier = reference_cosmology
        elif reference_cosmology is not None and cosmology_identifier != reference_cosmology:
            raise ValueError("Reference power cosmology must match cosmology_identifier.")
        if (
            not callable(growth_function)
            or not isinstance(growth_identifier, str)
            or not growth_identifier.strip()
        ):
            raise ValueError("A growth function and its identity are required.")
        growth0 = _real_array(growth_function(0.0), "Growth normalization")
        if growth0.ndim != 0 or not np.isclose(growth0, 1.0, rtol=1e-10, atol=1e-12):
            raise ValueError("Reference growth must satisfy D(0)=1.")
        evaluator = _ReferenceGrowth(power, growth_function, growth_identifier)
        return cls(
            evaluator,
            identifier=evaluator.identifier,
            cosmology_identifier=cosmology_identifier,
            component=component,
            linear=getattr(power, "linear", True),
        )

    def with_power_ratio(self, power_ratio: Callable, *, identifier: str) -> PowerSpectrum:
        r"""Multiply the spectrum by an already squared transfer ratio.

        Parameters
        ----------
        power_ratio : callable
            ``power_ratio(k,z)`` returns :math:`P_\mathrm{new}/P_\mathrm{base}`.
            An amplitude transfer function must be squared by its provider.
        identifier : str
            Physical identity of the ratio, including dark-matter parameters.

        Returns
        -------
        PowerSpectrum
            Spectrum with the same field, units and cosmological parameters.
        """
        if not callable(power_ratio) or not isinstance(identifier, str) or not identifier.strip():
            raise ValueError("A callable power ratio and nonempty identity are required.")
        return PowerSpectrum(
            _PowerRatio(self, power_ratio, identifier),
            identifier=f"ratio:{identifier}",
            cosmology_identifier=self.cosmology_identifier,
            component=self.component,
            linear=self.linear,
        )


@dataclass(frozen=True, slots=True)
class _ReferenceGrowth:
    """Keep the reference power and growth dependence explicitly separate.

    Parameters
    ----------
    power : callable
        Identified spectrum at redshift zero in canonical units.
    growth : callable
        Scale-independent dimensionless growth.
    growth_identifier : str
        Physical identity of the growth prescription.
    """

    power: Any
    growth: Callable
    growth_identifier: str

    @property
    def identifier(self) -> str:
        """Identify both factors of the separable spectrum.

        Returns
        -------
        str
            Reference and growth identities.
        """
        return (
            f"reference={dependency_key(self.power)};"
            f"growth={_provider_identity(self.growth, self.growth_identifier)}"
        )

    @property
    def integration_breakpoints(self) -> np.ndarray:
        """Retain integration knots from the reference spectrum.

        Returns
        -------
        numpy.ndarray
            Comoving wavenumber knots in Mpc^-1.
        """
        return np.asarray(getattr(self.power, "integration_breakpoints", ()), dtype=float)

    def __call__(self, k: np.ndarray, z: np.ndarray) -> np.ndarray:
        """Apply the squared growth to the reference power.

        Parameters
        ----------
        k, z : numpy.ndarray
            Broadcast wavenumber in Mpc^-1 and redshift.

        Returns
        -------
        numpy.ndarray
            Power in Mpc^3 with the query shape.
        """
        growth = _real_array(self.growth(z), "Growth factor")
        if np.any(growth < 0):
            raise ValueError("Growth factor must be nonnegative.")
        return self.power(k) * growth**2


@dataclass(frozen=True, slots=True)
class _PowerRatio:
    """Retain the physical dependencies of a power-ratio modification.

    Parameters
    ----------
    base : PowerSpectrum
        Unmodified power spectrum in canonical units.
    ratio : callable
        Nonnegative power ratio on broadcast k,z inputs.
    ratio_identifier : str
        Complete identity of the modifying physical law.
    """

    base: PowerSpectrum
    ratio: Callable
    ratio_identifier: str

    @property
    def identifier(self) -> str:
        """Identify both physical factors for invalidation.

        Returns
        -------
        str
            Base and power-ratio identities.
        """
        return (
            f"{self.base.identifier};"
            f"power-ratio={_provider_identity(self.ratio, self.ratio_identifier)}"
        )

    @property
    def integration_breakpoints(self) -> np.ndarray:
        """Preserve base and ratio breakpoints for finite-band quadrature.

        Returns
        -------
        numpy.ndarray
            Sorted union of comoving wavenumber knots in Mpc^-1.
        """
        return np.unique(
            np.concatenate(
                (
                    self.base.integration_breakpoints,
                    np.asarray(getattr(self.ratio, "integration_breakpoints", ())),
                )
            )
        )

    def __call__(self, k: np.ndarray, z: np.ndarray) -> np.ndarray:
        """Evaluate the already squared ratio once.

        Parameters
        ----------
        k, z : numpy.ndarray
            Broadcast comoving wavenumber in Mpc^-1 and redshift.

        Returns
        -------
        numpy.ndarray
            Modified power in Mpc^3.
        """
        ratio = _real_array(self.ratio(k, z), "Power ratio")
        if ratio.ndim == 0:
            ratio = np.broadcast_to(ratio, k.shape)
        if ratio.shape != k.shape or np.any(ratio < 0):
            raise ValueError("Power ratio must return aligned nonnegative values.")
        return self.base(k, z) * ratio
