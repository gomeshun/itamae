"""Optional Colossus linear power with explicit canonical-unit conversion."""

from __future__ import annotations

from dataclasses import dataclass
from importlib.metadata import version
from typing import Any

import numpy as np

from itamae.power.model import PowerSpectrum

from .model import CosmologyParameters


@dataclass(frozen=True, slots=True)
class ColossusLinearPower:
    """Select a Colossus linear power prescription for fixed parameters.

    Parameters
    ----------
    model : {'eisenstein98', 'eisenstein98_zb', 'sugiyama95'}
        Named analytic transfer approximation implemented by Colossus.
    interpolation : bool
        Use Colossus's internal interpolation. The default is False so its
        growth evaluation is smooth at z=0 when differentiating S(M,z).
        Bounded precomputation is available through MassVariance.compile.

    Notes
    -----
    The backend creates its own Colossus Cosmology object, avoiding changes
    to Colossus's global current cosmology. All inputs and outputs exposed by
    ITAMAE use k in Mpc^-1 and P in Mpc^3. Colossus normalizes to the supplied
    sigma8 and assumes scale-independent growth for these analytic models.

    References
    ----------
    .. [1] Diemer (2018), Colossus, https://arxiv.org/abs/1712.04512
    .. [2] Eisenstein & Hu (1998), https://arxiv.org/abs/astro-ph/9709112
    .. [3] Colossus power and unit conventions:
       https://bdiemer.bitbucket.io/colossus/cosmology_cosmology.html
    """

    model: str = "eisenstein98"
    interpolation: bool = False

    def __post_init__(self) -> None:
        """Validate the supported transfer-function capability.

        Raises
        ------
        ValueError
            If the requested provider requires an unsupported parameter set.
        """
        if self.model not in ("eisenstein98", "eisenstein98_zb", "sugiyama95"):
            raise ValueError("Choose an available analytic Colossus transfer model.")
        if not isinstance(self.interpolation, bool):
            raise TypeError("interpolation must be boolean.")

    @property
    def identifier(self) -> str:
        """Identify the chosen optional perturbation provider.

        Returns
        -------
        str
            Provider and transfer-model identity.
        """
        return f"colossus-linear-power:{self.model};interpolation={self.interpolation}"

    def power_spectrum(self, parameters: CosmologyParameters) -> PowerSpectrum:
        """Build a self-contained, normalized Colossus spectrum.

        Parameters
        ----------
        parameters : CosmologyParameters
            Physical set including Omega_b, n_s and sigma8.

        Returns
        -------
        PowerSpectrum
            Linear total-matter P(k,z) in canonical comoving units.

        Raises
        ------
        ImportError
            If the optional Colossus package is unavailable.
        ValueError
            If required physical parameters are absent.

        Notes
        -----
        Colossus's analytic transfer uses its standard CMB temperature and
        relativistic-species defaults. This backend declares those values in
        its identity. A native matter-plus-Lambda background remains a
        separate late-time approximation.

        References
        ----------
        .. [1] Diemer (2018), https://arxiv.org/abs/1712.04512
        .. [2] Fixsen (2009), T_CMB=2.7255 K,
           https://arxiv.org/abs/0911.1955
        """
        if not isinstance(parameters, CosmologyParameters):
            raise TypeError("parameters must be CosmologyParameters.")
        if any(getattr(parameters, name) is None for name in ("omega_b0", "n_s", "sigma8")):
            raise ValueError("Colossus power requires omega_b0, n_s and sigma8.")
        try:
            from colossus.cosmology.cosmology import Cosmology as ColossusCosmology
        except ImportError as exc:
            raise ImportError(
                "Install sashimi-itamae[colossus] to use ColossusLinearPower."
            ) from exc
        provider = ColossusCosmology(
            name="itamae-" + parameters.identifier.rsplit(":", 1)[1],
            flat=True,
            H0=100.0 * parameters.h,
            Om0=parameters.omega_m0,
            Ob0=parameters.omega_b0,
            ns=parameters.n_s,
            sigma8=parameters.sigma8,
            persistence="",
            interpolation=self.interpolation,
        )
        evaluator = _ColossusPower(provider, parameters, self.model, version("colossus"))
        return PowerSpectrum(
            evaluator, identifier=evaluator.identifier, cosmology_identifier=parameters.identifier
        )


@dataclass(frozen=True, slots=True)
class _ColossusPower:
    """Bind one optional provider without modifying global cosmology state.

    Parameters
    ----------
    provider : object
        Privately owned Colossus cosmology object.
    parameters : CosmologyParameters
        Fixed physical input values.
    model, version : str
        Transfer model and installed backend version.
    """

    provider: Any
    parameters: CosmologyParameters
    model: str
    version: str

    @property
    def identifier(self) -> str:
        """Identify normalization, transfer prescription and backend defaults.

        Returns
        -------
        str
            Parameter-complete identity of this numerical spectrum.
        """
        return (
            f"colossus:{self.version};model={self.model};{self.parameters.identifier};"
            f"Tcmb={self.provider.Tcmb0};Neff={self.provider.Neff};"
            f"relspecies={self.provider.relspecies};H0={self.provider.H0};"
            f"interpolation={self.provider.interpolation};"
            f"Om={self.provider.Om0};Ob={self.provider.Ob0};"
            f"ns={self.provider.ns};sigma8={self.provider.sigma8}"
        )

    def __call__(self, k: np.ndarray, z: np.ndarray) -> np.ndarray:
        """Convert canonical coordinates to Colossus and back.

        Parameters
        ----------
        k, z : numpy.ndarray
            Broadcast comoving k in Mpc^-1 and redshift.

        Returns
        -------
        numpy.ndarray
            P(k,z) in Mpc^3 with the input shape.

        Notes
        -----
        Colossus takes k/h in h/Mpc and returns power in (Mpc/h)^3;
        dividing that numerical power by h^3 produces canonical Mpc^3.

        References
        ----------
        .. [1] https://bdiemer.bitbucket.io/colossus/cosmology_cosmology.html
        """
        output = np.empty(k.shape, dtype=float)
        for zi in np.unique(z):
            mask = z == zi
            output[mask] = (
                self.provider.matterPowerSpectrum(
                    k[mask] / self.parameters.h, z=float(zi), model=self.model
                )
                / self.parameters.h**3
            )
        return output
