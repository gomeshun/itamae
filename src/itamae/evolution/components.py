"""Explicit, composable prescriptions for a mass-only subhalo evolution model.

These components describe controlled approximations. In particular, homologous
rescaling is an explicitly selected structural model, not a calibrated tidal
track or a replacement for SIDM internal evolution.
"""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

from itamae.halo.nfw import _G_MPC_KMS2_MSUN, nfw_mass_function


def _finite(value, name):
    """Read a finite real physical field without discarding an imaginary part.

    Parameters
    ----------
    value : array_like
        Physical values in the units declared by the caller.
    name : str
        Quantity named in an invalid-input error.

    Returns
    -------
    numpy.ndarray
        Finite floating-point values retaining the input shape.

    Raises
    ------
    ValueError
        If the input is complex, nonnumeric, or nonfinite.
    """
    raw = np.asarray(value)
    if raw.dtype.kind not in "iuf" or not np.all(np.isfinite(raw)):
        raise ValueError(f"{name} must contain finite real values.")
    return np.asarray(raw, dtype=float)


@dataclass(frozen=True, slots=True)
class ConstantConcentration:
    """Assign an explicit concentration to every incoming subhalo.

    Parameters
    ----------
    value : float
        Positive dimensionless concentration ``r200c / r_s``. The caller
        selects this controlled relation; no fitted value is adopted.

    Notes
    -----
    A source containing concentration quadrature should carry its values and
    probabilities in ``SubhaloAccretionHistory`` instead of also supplying
    this component to the evolution model.
    """

    value: float

    def __post_init__(self):
        """Require a positive scalar halo concentration.

        Raises
        ------
        ValueError
            If the concentration is nonfinite, nonpositive, or nonscalar.
        """
        value = _finite(self.value, "concentration")
        if value.ndim or value <= 0:
            raise ValueError("concentration must be a positive scalar.")
        object.__setattr__(self, "value", float(value))

    @property
    def identifier(self):
        """Identify the selected concentration without assigning it a calibration.

        Returns
        -------
        str
            Physical prescription and exact floating-point parameter.
        """
        return f"constant-concentration:{self.value.hex()}"

    def __call__(self, mass, redshift, cosmology):
        """Return concentration values on broadcast incoming halo coordinates.

        Parameters
        ----------
        mass : array_like
            Incoming ``M200c`` in Msun.
        redshift : array_like
            Dimensionless incoming redshift.
        cosmology : object
            Cosmology of the incoming population; the constant relation is
            independent of its parameters.

        Returns
        -------
        numpy.ndarray
            Dimensionless concentrations with the broadcast input shape.
        """
        shape = np.broadcast_shapes(np.shape(mass), np.shape(redshift))
        return np.full(shape, self.value)


@dataclass(frozen=True, slots=True)
class PowerLawMassLoss:
    r"""Specify a redshift-coordinate power-law mass-loss equation.

    Parameters
    ----------
    rate : float
        Nonnegative coefficient per unit redshift, selected by the caller.
    exponent : float, optional
        Exponent of the current bound-to-host mass ratio. The default zero
        makes the equation independent of the host mass.

    Notes
    -----
    The equation is ``d ln(m) / dz = rate * (m / M_host(z))**exponent``.
    Integration from a larger accretion redshift to a smaller target redshift
    decreases the mass. This explicit mathematical family adopts no fitted
    coefficient and performs no conversion from a time-coordinate tidal law.
    Laws calibrated per unit cosmic time should implement their conversion
    using the supplied cosmology in a custom component.
    """

    rate: float
    exponent: float = 0.0

    def __post_init__(self):
        """Check that the chosen equation has a finite nonnegative rate.

        Raises
        ------
        ValueError
            If either coefficient is nonscalar or the rate is negative.
        """
        for name in ("rate", "exponent"):
            value = _finite(getattr(self, name), name)
            if value.ndim or (name == "rate" and value < 0):
                raise ValueError(f"{name} must be a valid scalar coefficient.")
            object.__setattr__(self, name, float(value))

    @property
    def identifier(self):
        """Identify the mass law and its exact coefficients.

        Returns
        -------
        str
            Physical model identity, independent of the numerical solver.
        """
        return f"power-law-mass-loss:{self.rate.hex()}:{self.exponent.hex()}"

    def state_key(self):
        """Expose all physical dependencies used by a compiled mass response.

        Returns
        -------
        tuple
            Immutable rate and exponent. A custom law should include every
            mutable dependency in the value returned by this method.
        """
        return (self.rate, self.exponent)

    def __call__(self, mass, redshift, host_mass, cosmology):
        """Evaluate the logarithmic mass derivative per unit redshift.

        Parameters
        ----------
        mass : array_like
            Current positive bound mass in Msun.
        redshift : float
            Integration redshift; the constant coefficients are independent
            of this coordinate.
        host_mass : float
            Positive host mass in Msun at the integration redshift.
        cosmology : object
            Cosmology of this evolution; retained for the general law API.

        Returns
        -------
        numpy.ndarray
            Nonnegative ``d ln(m)/dz`` with the input mass shape.
        """
        return self.rate * (np.asarray(mass) / host_mass) ** self.exponent


def _peak_equation(radius):
    r"""Find the stationary circular speed of an NFW profile.

    Parameters
    ----------
    radius : float
        Dimensionless radius ``r/r_s``.

    Returns
    -------
    float
        ``x*f'(x) - f(x)``, which vanishes at the unrestricted speed maximum.

    References
    ----------
    .. [1] Navarro, Frenk & White (1997), https://arxiv.org/abs/astro-ph/9611107.
       The root condition follows by differentiating their NFW enclosed mass.
    """
    return radius**2 / (1.0 + radius) ** 2 - float(nfw_mass_function(radius))


_NFW_PEAK_RADIUS = brentq(_peak_equation, 1.0, 4.0)


def _nfw_observables(r_s, rho_s, r_trunc):
    """Compute circular-speed observables for a truncated NFW profile.

    Parameters
    ----------
    r_s, r_trunc : array_like
        Positive scale and truncation radii in Mpc, aligned by halo.
    rho_s : array_like
        Positive scale density in Msun/Mpc**3.

    Returns
    -------
    dict[str, numpy.ndarray]
        ``rmax`` in Mpc and ``vmax`` in km/s. When truncation is inside the
        unrestricted peak, the maximum occurs at the truncation radius.

    References
    ----------
    .. [1] Navarro, Frenk & White (1997), https://arxiv.org/abs/astro-ph/9611107.
       Circular speed is computed as ``G*M(<r)/r`` from the NFW mass profile.
    """
    x = np.minimum(_NFW_PEAK_RADIUS, r_trunc / r_s)
    rmax = r_s * x
    vmax = np.sqrt(4 * np.pi * _G_MPC_KMS2_MSUN * rho_s * r_s**2 * nfw_mass_function(x) / x)
    return {"rmax": rmax, "vmax": vmax}


@dataclass(frozen=True, slots=True)
class NFWInitialStructure:
    """Convert incoming ``M200c`` and concentration to a truncated NFW halo.

    Notes
    -----
    The incoming truncation radius equals ``r200c``. Radii are physical Mpc,
    density is Msun/Mpc**3, and incoming mass is Msun. The model uses the
    cosmology's critical density at accretion and adopts no concentration fit.

    References
    ----------
    .. [1] Navarro, Frenk & White (1997), https://arxiv.org/abs/astro-ph/9611107.
    """

    @property
    def identifier(self):
        """Identify the incoming profile and its mass convention.

        Returns
        -------
        str
            ``M200c`` truncated NFW structural prescription.
        """
        return "nfw-initial-structure:200c"

    def __call__(self, mass, redshift, concentration, cosmology):
        """Initialize halo scale density and radii from incoming mass.

        Parameters
        ----------
        mass : array_like
            Positive incoming ``M200c`` in Msun.
        redshift : array_like
            Accretion redshift, aligned with mass.
        concentration : array_like
            Positive ``r200c/r_s`` aligned with mass.
        cosmology : object
            Supplies ``rho_crit(z)`` in Msun/Mpc**3.

        Returns
        -------
        dict[str, numpy.ndarray]
            ``r_s``, ``rho_s``, ``r_trunc``, ``rmax`` and ``vmax``.

        References
        ----------
        .. [1] Navarro, Frenk & White (1997), https://arxiv.org/abs/astro-ph/9611107.
           The scale-density normalization follows their enclosed mass.
        """
        mass, redshift, concentration = np.broadcast_arrays(
            _finite(mass, "mass"),
            _finite(redshift, "redshift"),
            _finite(concentration, "concentration"),
        )
        if np.any(mass <= 0) or np.any(concentration <= 0) or np.any(redshift < 0):
            raise ValueError("NFW initialization requires mass>0, concentration>0 and redshift>=0.")
        rho_crit = _finite(cosmology.rho_crit(redshift), "critical density")
        if np.any(rho_crit <= 0):
            raise ValueError("critical density must be positive.")
        r_trunc = (3.0 * mass / (4.0 * np.pi * 200.0 * rho_crit)) ** (1.0 / 3.0)
        r_s = r_trunc / concentration
        rho_s = mass / (4.0 * np.pi * r_s**3 * nfw_mass_function(concentration))
        return {
            "r_s": r_s,
            "rho_s": rho_s,
            "r_trunc": r_trunc,
            **_nfw_observables(r_s, rho_s, r_trunc),
        }


@dataclass(frozen=True, slots=True)
class HomologousProfileEvolution:
    r"""Explicitly assume constant-density homologous evolution of NFW halos.

    Notes
    -----
    For retained mass fraction ``q``, scale every radius by ``q**(1/3)`` and
    keep ``rho_s`` fixed. The enclosed mass then scales by exactly ``q``.
    This controlled ansatz is useful for architecture examples and comparisons;
    it has no calibration to simulated tidal evolution. A tidal-track or SIDM
    component can replace it through the same call interface.

    References
    ----------
    .. [1] Navarro, Frenk & White (1997), https://arxiv.org/abs/astro-ph/9611107.
       NFW describes the profile shape; the homologous rescaling is an explicit
       additional assumption made by this component.
    """

    @property
    def identifier(self):
        """Identify the chosen structural approximation.

        Returns
        -------
        str
            Fixed-density homologous NFW rescaling identity.
        """
        return "homologous-nfw:constant-scale-density"

    def __call__(self, initial, mass_fraction):
        """Rescale an incoming NFW profile to its retained mass.

        Parameters
        ----------
        initial : Mapping[str, array_like]
            Aligned incoming ``r_s``, ``rho_s`` and ``r_trunc`` from
            ``NFWInitialStructure``, in Mpc and Msun/Mpc**3.
        mass_fraction : array_like
            Positive retained mass fraction, at most one.

        Returns
        -------
        dict[str, numpy.ndarray]
            Evolved scale density, radii and circular-speed observables.

        References
        ----------
        .. [1] Navarro, Frenk & White (1997), https://arxiv.org/abs/astro-ph/9611107.
           The mass normalization uses NFW; the rescaling ansatz is stated in
           this class's Notes and is not attributed to that paper.
        """
        fraction = _finite(mass_fraction, "retained mass fraction")
        if np.any(fraction <= 0) or np.any(fraction > 1.0):
            raise ValueError("retained mass fraction must lie in (0, 1].")
        scale = np.cbrt(fraction)
        r_s = np.asarray(initial["r_s"]) * scale
        rho_s = np.asarray(initial["rho_s"])
        r_trunc = np.asarray(initial["r_trunc"]) * scale
        return {
            "r_s": r_s,
            "rho_s": rho_s,
            "r_trunc": r_trunc,
            **_nfw_observables(r_s, rho_s, r_trunc),
        }


@dataclass(frozen=True, slots=True)
class BoundMassThreshold:
    """Select surviving subhalos using explicit retained-mass thresholds.

    Parameters
    ----------
    minimum_mass : float, optional
        Minimum surviving bound mass in Msun, inclusive.
    minimum_fraction : float, optional
        Minimum surviving bound-to-incoming mass fraction in [0, 1], inclusive.

    Notes
    -----
    This selection changes expected-count weights while preserving the
    evolved physical rows. Its thresholds are user choices, not a fitted
    tidal-disruption calibration.
    """

    minimum_mass: float = 0.0
    minimum_fraction: float = 0.0

    def __post_init__(self):
        """Require physically meaningful scalar disruption thresholds.

        Raises
        ------
        ValueError
            If the mass is negative or the fraction lies outside [0, 1].
        """
        for name in ("minimum_mass", "minimum_fraction"):
            value = _finite(getattr(self, name), name)
            if value.ndim or value < 0 or (name == "minimum_fraction" and value > 1):
                raise ValueError(f"{name} is outside its allowed range.")
            object.__setattr__(self, name, float(value))

    @property
    def identifier(self):
        """Identify the retained-mass selection and its thresholds.

        Returns
        -------
        str
            Exact scalar disruption parameters.
        """
        return f"bound-mass-threshold:{self.minimum_mass.hex()}:{self.minimum_fraction.hex()}"

    def __call__(self, mass, incoming_mass, initial, evolved):
        """Select surviving nodes without changing their physical values.

        Parameters
        ----------
        mass, incoming_mass : array_like
            Current bound and incoming halo masses in Msun, aligned by node.
        initial, evolved : Mapping[str, array_like]
            Structural fields available for general disruption prescriptions;
            this mass-threshold component uses only the two mass arrays.

        Returns
        -------
        numpy.ndarray
            Boolean survival mask, aligned with the incoming nodes.
        """
        mass = np.asarray(mass)
        return (mass >= self.minimum_mass) & (mass / incoming_mass >= self.minimum_fraction)
