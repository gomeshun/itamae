"""Cosmological parameters, named instances and capability-based computation."""

from __future__ import annotations

from dataclasses import dataclass
from hashlib import sha256
import json
from typing import Any

import numpy as np

from itamae.compilation import dependency_key
from itamae.power.model import PowerSpectrum
from itamae.variance.model import MassVariance, MeanDensityMassRadius

from .native import NativeFlatLCDM


@dataclass(frozen=True, slots=True)
class CosmologyParameters:
    """Fix the physical parameters of a flat matter-plus-Lambda cosmology.

    Parameters
    ----------
    omega_m0, h : float
        Present total matter fraction and H0/(100 km/s/Mpc).
    omega_b0, n_s, sigma8 : float, optional
        Present baryon fraction, primordial scalar tilt, and the linear rms
        fluctuation at 8/h Mpc. Required by the Colossus power provider.
    name : str
        Human-readable parameter-set label.
    reference : str
        Dataset and scientific source from which a preset was adopted.

    Notes
    -----
    Numerical backends select approximations separately. The native
    background neglects radiation and uses its documented growth
    approximation. These five parameters are a supported late-time model;
    general massive-neutrino or non-Lambda cosmologies need an extended
    parameter schema and a backend supporting those physical degrees of freedom.
    """

    omega_m0: float
    h: float
    omega_b0: float | None = None
    n_s: float | None = None
    sigma8: float | None = None
    name: str = "custom"
    reference: str = "user-specified"

    def __post_init__(self) -> None:
        """Validate a coherent positive cosmological parameter set.

        Raises
        ------
        ValueError
            If the background or optional power parameters are invalid.
        """
        for name in ("omega_m0", "h", "omega_b0", "n_s", "sigma8"):
            value = getattr(self, name)
            if value is None and name not in ("omega_m0", "h"):
                continue
            array = np.asarray(value)
            if array.ndim or array.dtype.kind not in "iuf" or not np.isfinite(array) or array <= 0:
                raise ValueError(f"{name} must be a positive finite scalar.")
            object.__setattr__(self, name, float(array))
        if self.omega_m0 > 1 or (self.omega_b0 is not None and self.omega_b0 > self.omega_m0):
            raise ValueError("Require 0 < omega_b0 <= omega_m0 <= 1 when baryons are supplied.")
        if not isinstance(self.name, str) or not self.name.strip():
            raise ValueError("A nonempty parameter-set name is required.")
        if not isinstance(self.reference, str) or not self.reference.strip():
            raise ValueError("A nonempty source description is required.")

    @property
    def identifier(self) -> str:
        """Identify physical parameter values independently of their label.

        Returns
        -------
        str
            Deterministic identity of the supported cosmological parameters.
        """
        payload = {
            name: getattr(self, name) for name in ("omega_m0", "h", "omega_b0", "n_s", "sigma8")
        }
        return "flat-lcdm:" + sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()


def _planck18_parameters() -> CosmologyParameters:
    """Build the explicitly identified Planck 2018 plus BAO parameter preset.

    Returns
    -------
    CosmologyParameters
        h=0.6766, Omega_m=0.3111, Omega_b=0.0490, sigma8=0.8102 and
        n_s=0.9665, following the published Colossus ``planck18`` preset.

    Notes
    -----
    This is the TT,TE,EE+lowE+lensing+BAO combination. Omega_b is rounded
    to four decimal places, as in Colossus. Naming and provenance identify
    this specific combination rather than all Planck 2018 likelihood choices.

    References
    ----------
    .. [1] Planck Collaboration (2020), A&A 641, A6, Table 2.
       https://arxiv.org/abs/1807.06209
    .. [2] Colossus cosmology presets and published parameter values.
       https://bdiemer.bitbucket.io/colossus/_static/tutorial_cosmology_basics.html
    """
    return CosmologyParameters(
        omega_m0=0.3111,
        h=0.6766,
        omega_b0=0.0490,
        n_s=0.9665,
        sigma8=0.8102,
        name="Planck18",
        reference="Planck 2018 Table 2 TT,TE,EE+lowE+lensing+BAO; Colossus planck18 rounding; arXiv:1807.06209",
    )


Planck18Parameters = _planck18_parameters()


@dataclass(frozen=True, slots=True, init=False)
class Cosmology:
    """Provide cosmological calculations with explicit backend capabilities.

    Parameters
    ----------
    parameters : CosmologyParameters
        Immutable physical parameters.
    background_backend : object, optional
        Bound provider of H, densities, growth and time in canonical units.
        It must expose matching ``omega_m0`` and ``h`` attributes, or a
        matching ``parameters`` value. The default is NativeFlatLCDM.
    perturbation_backend : object, optional
        Provider of ``power_spectrum(parameters) -> PowerSpectrum``.
        Optional packages are imported only by their own provider.
    backend : object, optional
        Convenience for a provider exposing background methods and/or
        ``power_spectrum``. Explicit capability arguments take precedence;
        specifying the same capability twice raises an error.

    Notes
    -----
    Background calculations and linear perturbation calculations are
    distinct capabilities. A native background is immediately available;
    producing physical power requires an explicitly chosen provider or a
    supplied PowerSpectrum. Parameters bind both capabilities consistently.
    """

    parameters: CosmologyParameters
    background_backend: Any
    perturbation_backend: Any

    def __init__(
        self,
        parameters: CosmologyParameters,
        *,
        background_backend: Any = None,
        perturbation_backend: Any = None,
        backend: Any = None,
    ) -> None:
        """Bind physical parameters and available computational capabilities.

        Parameters
        ----------
        parameters : CosmologyParameters
            Supported physical cosmological parameters.
        background_backend : object, optional
            Bound background provider in canonical units.
        perturbation_backend : object, optional
            Factory of a parameter-consistent physical spectrum.
        backend : object, optional
            Provider of one or both named capabilities.

        Raises
        ------
        ValueError
            If physical parameters disagree with a supplied background.
        TypeError
            If a provider lacks the requested capability.
        """
        if not isinstance(parameters, CosmologyParameters):
            raise TypeError("parameters must be CosmologyParameters.")
        if backend is not None:
            has_background = callable(getattr(backend, "H", None))
            has_power = callable(getattr(backend, "power_spectrum", None))
            if not (has_background or has_power):
                raise TypeError("backend must expose a background or power-spectrum capability.")
            if has_background:
                if background_backend is not None:
                    raise ValueError("Specify a background capability once.")
                background_backend = backend
            if has_power:
                if perturbation_backend is not None:
                    raise ValueError("Specify a perturbation capability once.")
                perturbation_backend = backend
        background = background_backend or NativeFlatLCDM(parameters.omega_m0, parameters.h)
        required = ("H", "rho_crit", "rho_m", "omega_m", "growth_factor", "cosmic_time")
        if not all(callable(getattr(background, name, None)) for name in required):
            raise TypeError("Background backend must provide H, densities, growth and cosmic time.")
        backend_parameters = getattr(background, "parameters", None)
        if backend_parameters is not None:
            matched = backend_parameters.identifier == parameters.identifier
        else:
            matched = (
                getattr(background, "omega_m0", None) == parameters.omega_m0
                and getattr(background, "h", None) == parameters.h
            )
        if not matched:
            raise ValueError("Background backend parameters must match Cosmology.parameters.")
        if not isinstance(getattr(background, "identifier", None), str):
            raise ValueError("Background backend requires a numerical identity.")
        if perturbation_backend is not None and not callable(
            getattr(perturbation_backend, "power_spectrum", None)
        ):
            raise TypeError("Perturbation backend must implement power_spectrum(parameters).")
        object.__setattr__(self, "parameters", parameters)
        object.__setattr__(self, "background_backend", background)
        object.__setattr__(self, "perturbation_backend", perturbation_backend)

    @property
    def identifier(self) -> str:
        """Identify the bound physical parameters and background calculation.

        Returns
        -------
        str
            Identity used when conditioning host and evolution calculations.
        """
        return f"cosmology:{self.parameters.identifier};background={self.background_backend.identifier}"

    def state_key(self) -> dict:
        """Declare every configured provider to consumers that cache calculations.

        Returns
        -------
        dict
            Physical parameter identity and numerical background/perturbation
            dependencies. This includes the perturbation capability even
            though a host's ``identifier`` uses only its background context.

        Raises
        ------
        TypeError
            If a custom provider has no explicit reusable dependency identity.
        """
        return {
            "parameters": self.parameters.identifier,
            "background": dependency_key(self.background_backend),
            "perturbations": None
            if self.perturbation_backend is None
            else dependency_key(self.perturbation_backend),
        }

    def H(self, z: Any) -> Any:
        """Evaluate the Hubble rate with the bound background.

        Parameters
        ----------
        z : array_like
            Dimensionless redshift greater than -1.

        Returns
        -------
        array_like
            Hubble rate in km/s/Mpc with the input shape.
        """
        return self.background_backend.H(z)

    def rho_crit(self, z: Any) -> Any:
        """Evaluate physical critical density in canonical units.

        Parameters
        ----------
        z : array_like
            Dimensionless redshift greater than -1.

        Returns
        -------
        array_like
            Physical critical density in Msun/Mpc^3.
        """
        return self.background_backend.rho_crit(z)

    def rho_m(self, z: Any) -> Any:
        """Evaluate physical mean matter density in canonical units.

        Parameters
        ----------
        z : array_like
            Dimensionless redshift greater than -1.

        Returns
        -------
        array_like
            Physical matter density in Msun/Mpc^3.
        """
        return self.background_backend.rho_m(z)

    def omega_m(self, z: Any) -> Any:
        """Evaluate the matter fraction at the requested epoch.

        Parameters
        ----------
        z : array_like
            Dimensionless redshift greater than -1.

        Returns
        -------
        array_like
            Dimensionless matter density fraction.
        """
        return self.background_backend.omega_m(z)

    def growth_factor(self, z: Any) -> Any:
        """Evaluate the backend's scale-independent growth convention.

        Parameters
        ----------
        z : array_like
            Dimensionless redshift in the backend's supported domain.

        Returns
        -------
        array_like
            Dimensionless growth D(z), normalized at zero.

        Notes
        -----
        Calling this background convenience does not impose separable growth
        on a supplied PowerSpectrum(k,z).
        """
        return self.background_backend.growth_factor(z)

    def cosmic_time(self, z: Any) -> Any:
        """Evaluate cosmic age using the bound background.

        Parameters
        ----------
        z : array_like
            Dimensionless redshift greater than -1.

        Returns
        -------
        array_like
            Cosmic age in Gyr with the input shape.
        """
        return self.background_backend.cosmic_time(z)

    def collapse_threshold(self, z: Any) -> Any:
        """Evaluate the backend's reference-epoch spherical-collapse barrier.

        Parameters
        ----------
        z : array_like
            Nonnegative dimensionless redshift for EPS applications.

        Returns
        -------
        array_like
            Reference-epoch barrier, using 1.686/D(z) in the native backend.

        Raises
        ------
        ValueError
            If the selected background has no collapse-barrier capability.

        Notes
        -----
        Pair this convention with S(M,0) in standard Markov EPS. Applying
        the growth factor to both S and this barrier would count it twice.

        References
        ----------
        .. [1] Ludlow et al. (2016), Appendix C, Eqs. C8-C12,
           https://arxiv.org/abs/1601.02624
        """
        evaluate = getattr(self.background_backend, "collapse_threshold", None)
        if not callable(evaluate):
            raise ValueError("Selected background has no collapse_threshold capability.")
        return evaluate(z)

    def lookback_time(self, z: Any) -> Any:
        """Evaluate elapsed cosmic time between redshift z and today.

        Parameters
        ----------
        z : array_like
            Dimensionless redshift greater than -1.

        Returns
        -------
        array_like
            Present age minus the age at z, in Gyr.
        """
        return self.cosmic_time(0.0) - self.cosmic_time(z)

    def power_spectrum(self) -> PowerSpectrum:
        """Construct the selected physical linear-perturbation spectrum.

        Returns
        -------
        PowerSpectrum
            P(k,z) in canonical comoving units with bound parameter identity.

        Raises
        ------
        ValueError
            If no power capability was configured or parameters disagree.
        """
        if self.perturbation_backend is None:
            raise ValueError(
                "Choose a perturbation_backend to calculate P(k,z), or supply power to mass_variance."
            )
        power = self.perturbation_backend.power_spectrum(self.parameters)
        if not isinstance(power, PowerSpectrum):
            raise TypeError("Perturbation backend must return a PowerSpectrum.")
        if power.cosmology_identifier != self.parameters.identifier:
            raise ValueError("Power backend must bind the exact CosmologyParameters identity.")
        return power

    def mass_variance(
        self,
        *,
        window: Any,
        evaluator: Any,
        power: PowerSpectrum | None = None,
        mass_radius: MeanDensityMassRadius | None = None,
    ) -> MassVariance:
        """Construct a physical mass variance with an explicit numerical evaluator.

        Parameters
        ----------
        window : callable
            Identified Fourier-space smoothing window.
        evaluator : object
            Quadrature or other numerical representation of the variance.
        power : PowerSpectrum, optional
            Explicit linear spectrum; otherwise use the perturbation backend.
            Untagged externally supplied spectra are accepted as explicit
            user input. A tagged spectrum must match these parameters.
        mass_radius : MeanDensityMassRadius, optional
            Explicit mass assignment, defaulting to rho_m(0) and filter_scale=1.

        Returns
        -------
        MassVariance
            Function S(M,z) and coherent derivatives of S.

        Raises
        ------
        ValueError
            If a supplied cosmological identity conflicts with this model.
        """
        power = self.power_spectrum() if power is None else power
        if not isinstance(power, PowerSpectrum):
            raise TypeError("power must be a PowerSpectrum.")
        if power.cosmology_identifier not in (None, self.parameters.identifier):
            raise ValueError("Power spectrum cosmology does not match the background parameters.")
        if mass_radius is None:
            mass_radius = MeanDensityMassRadius(float(self.rho_m(0.0)))
        return MassVariance(
            power=power,
            window=window,
            mass_radius=mass_radius,
            evaluator=evaluator,
            cosmology_identifier=self.identifier,
        )


# Importing a preset performs no power-spectrum integration or optional import.
Planck18 = Cosmology(Planck18Parameters)
