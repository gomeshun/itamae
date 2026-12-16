"""Mass variance as one physical function with interchangeable evaluators."""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Any, Callable

import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline

from itamae.compilation import AccuracyReport, AccuracyTarget, MassRedshiftDomain, dependency_key
from itamae.power.model import PowerSpectrum

from ._validation import aligned, coordinates, real_array
from .integrated import IntegratedVarianceModel


@dataclass(frozen=True, slots=True)
class MeanDensityMassRadius:
    r"""Assign comoving smoothing radii to Lagrangian halo masses.

    Parameters
    ----------
    rho_mean : float
        Present mean matter density in Msun/Mpc^3.
    filter_scale : float
        Positive coefficient in the Fourier window argument ``k R / c``.
        Its value is an explicit model choice; one gives the usual top-hat
        mass assignment. A calibrated sharp-k coefficient is supplied by the
        physical model that adopts it.

    Notes
    -----
    The geometric radius is :math:`R=(3M/(4\pi\rho_\mathrm{mean}))^{1/3}`.
    The density is fixed at the reference epoch; using physical rho_m(z)
    here would mix a comoving spectrum with an evolving mass assignment.
    """

    rho_mean: float
    filter_scale: float = 1.0

    def __post_init__(self) -> None:
        """Validate the density and window-scale convention.

        Raises
        ------
        ValueError
            If a parameter is nonpositive, nonfinite or nonscalar.
        """
        for name in ("rho_mean", "filter_scale"):
            value = real_array(getattr(self, name), name)
            if value.ndim or value <= 0:
                raise ValueError(f"{name} must be a positive finite scalar.")
            object.__setattr__(self, name, float(value))

    @property
    def identifier(self) -> str:
        """Identify the physical mass assignment.

        Returns
        -------
        str
            Mean density and filter-scale identity in canonical units.
        """
        return f"mean-density:{self.rho_mean:.17g};filter-scale={self.filter_scale:.17g}"

    def __call__(self, mass: Any) -> np.ndarray:
        """Return the comoving geometric smoothing radius.

        Parameters
        ----------
        mass : array_like
            Positive Lagrangian mass in Msun.

        Returns
        -------
        numpy.ndarray
            Radius in Mpc, with the mass input shape.
        """
        mass, _ = coordinates(mass, 0.0)
        return np.cbrt(3.0 * mass / (4.0 * np.pi * self.rho_mean))


@dataclass(frozen=True, slots=True)
class _FixedRedshiftPower:
    """Present one epoch of a two-coordinate spectrum to the existing integrator.

    Parameters
    ----------
    power : PowerSpectrum
        Physical spectrum in Mpc^3 at k in Mpc^-1.
    redshift : float
        Epoch whose scale-dependent power is integrated.
    """

    power: PowerSpectrum
    redshift: float

    @property
    def identifier(self) -> str:
        """Identify this epoch without assuming separable growth.

        Returns
        -------
        str
            Power identity and the fixed redshift.
        """
        return f"{self.power.identifier};z={self.redshift:.17g}"

    @property
    def integration_breakpoints(self) -> np.ndarray:
        """Retain known power knots for the sharp-k integral.

        Returns
        -------
        numpy.ndarray
            Comoving wavenumbers in Mpc^-1.
        """
        return self.power.integration_breakpoints

    def __call__(self, wavenumber: Any) -> np.ndarray:
        """Evaluate this epoch's spectrum.

        Parameters
        ----------
        wavenumber : array_like
            Positive comoving wavenumber in Mpc^-1.

        Returns
        -------
        numpy.ndarray
            Physical power in Mpc^3.
        """
        return self.power(wavenumber, self.redshift)


@dataclass(frozen=True, slots=True)
class QuadratureVarianceEvaluator:
    """Integrate mass variance using the existing finite-band quadrature.

    Parameters
    ----------
    k_min, k_max : float
        Positive comoving integration bounds in Mpc^-1.
    n_k : int
        Logarithmic wavenumber node count.
    derivative_step : float
        Relative logarithmic mass step for smooth-window derivatives.
        Sharp-k mass derivatives use the moving integration boundary.
    redshift_step : float
        Finite-difference step times ``max(1, 1+z)`` for redshift derivatives.
    chunk_size : int
        Maximum mass rows in each vectorized integration allocation.
    sharp_k_order : int
        Gauss-Legendre order within fixed sharp-k integration cells.

    Notes
    -----
    Each distinct redshift samples its own P(k,z). This preserves
    scale-dependent growth. Integration bounds and node counts define a
    numerical approximation; interpolation error checks are relative to this
    evaluator and do not certify power truncation or quadrature accuracy.
    """

    k_min: float
    k_max: float
    n_k: int = 2049
    derivative_step: float = 1e-4
    redshift_step: float = 1e-4
    chunk_size: int = 256
    sharp_k_order: int = 8

    def __post_init__(self) -> None:
        """Validate finite-band numerical controls before evaluation.

        Raises
        ------
        ValueError
            If an integration interval or numerical control is invalid.
        """
        for name in ("k_min", "k_max", "derivative_step", "redshift_step"):
            value = real_array(getattr(self, name), name)
            if value.ndim or value <= 0:
                raise ValueError(f"{name} must be a positive finite scalar.")
        if self.k_min >= self.k_max:
            raise ValueError("k_min must be smaller than k_max.")
        for name, minimum in (("n_k", 3), ("chunk_size", 1), ("sharp_k_order", 2)):
            value = getattr(self, name)
            if (
                isinstance(value, bool)
                or not isinstance(value, (int, np.integer))
                or value < minimum
            ):
                raise ValueError(f"{name} must be an integer >= {minimum}.")

    @property
    def identifier(self) -> str:
        """Identify all quadrature and differentiation controls.

        Returns
        -------
        str
            Numerical prescription identity; chunk allocation is omitted.
        """
        return (
            f"quadrature-v1:k={self.k_min:.17g},{self.k_max:.17g};n={self.n_k};"
            f"dm={self.derivative_step:.17g};dz={self.redshift_step:.17g};"
            f"sharp-order={self.sharp_k_order}"
        )

    def evaluate(
        self, model: MassVariance, mass: Any, z: Any, *, wrt: str | None = None
    ) -> np.ndarray:
        """Evaluate S or a partial derivative with the same mass assignment.

        Parameters
        ----------
        model : MassVariance
            Bound spectrum, window and reference density.
        mass, z : array_like
            Broadcast Lagrangian mass in Msun and nonnegative redshift.
        wrt : {None, 'mass', 'ln_mass', 'redshift'}
            Derivative coordinate; other coordinates are fixed.

        Returns
        -------
        numpy.ndarray
            S, dS/dM in Msun^-1, or dimensionless dS/dlnM or dS/dz.
        """
        mass, redshift = coordinates(mass, z)
        power, mass_radius = model.power, model.mass_radius
        if power is None or mass_radius is None:
            raise ValueError("Quadrature requires a power spectrum and mass-radius assignment.")
        if wrt == "redshift":
            step = self.redshift_step * np.maximum(1.0, 1.0 + redshift)
            # A second-order forward formula retains the z>=0 domain at zero.
            centered = redshift >= step
            lower = np.where(centered, redshift - step, redshift)
            upper = redshift + step
            low = self.evaluate(model, mass, lower)
            high = self.evaluate(model, mass, upper)
            result = np.asarray((high - low) / (2.0 * step))
            if np.any(~centered):
                far = self.evaluate(
                    model, mass[~centered], redshift[~centered] + 2.0 * step[~centered]
                )
                result[~centered] = (-3.0 * low[~centered] + 4.0 * high[~centered] - far) / (
                    2.0 * step[~centered]
                )
            return result
        result = np.empty(mass.shape, dtype=float)
        for zi in np.unique(redshift):
            mask = redshift == zi
            integrated = IntegratedVarianceModel(
                power=_FixedRedshiftPower(power, float(zi)),
                window=model.window,
                rho_mean=mass_radius.rho_mean,
                filter_scale=mass_radius.filter_scale,
                k_min=self.k_min,
                k_max=self.k_max,
                n_k=self.n_k,
                derivative_step=self.derivative_step,
                chunk_size=self.chunk_size,
                sharp_k_order=self.sharp_k_order,
            )
            if wrt is None:
                result[mask] = integrated.variance(mass[mask])
            else:
                result[mask] = integrated.dvariance_dmass(mass[mask])
                if wrt == "ln_mass":
                    result[mask] *= mass[mask]
        return result


@dataclass(frozen=True, slots=True)
class CallableVarianceEvaluator:
    """Supply an analytic or external approximation for the same S(M,z).

    Parameters
    ----------
    value : callable
        Dimensionless ``S(mass,z)`` at mass in Msun.
    d_dlnm : callable
        Partial derivative dS/dlnM with natural logarithm at fixed z.
    d_dz : callable
        Partial derivative dS/dz at fixed mass.
    identifier : str
        Complete physical and numerical identity of the approximation.

    Notes
    -----
    Custom callbacks keep their parameters fixed. Mutable providers should
    expose an updated identifier through a custom evaluator instead.
    """

    value: Callable
    d_dlnm: Callable
    d_dz: Callable
    identifier: str

    def __post_init__(self) -> None:
        """Validate the three coherent variance functions.

        Raises
        ------
        ValueError
            If a callable or physical identity is missing.
        """
        if not all(callable(f) for f in (self.value, self.d_dlnm, self.d_dz)):
            raise ValueError("Value and both partial derivatives must be callable.")
        if not isinstance(self.identifier, str) or not self.identifier.strip():
            raise ValueError("An explicit variance prescription identity is required.")

    def evaluate(
        self, model: MassVariance, mass: Any, z: Any, *, wrt: str | None = None
    ) -> np.ndarray:
        """Evaluate the externally supplied variance or partial derivative.

        Parameters
        ----------
        model : MassVariance
            Owning physical function, retained for the evaluator protocol.
        mass, z : array_like
            Mass in Msun and dimensionless redshift.
        wrt : {None, 'mass', 'ln_mass', 'redshift'}
            Requested partial derivative, or the value.

        Returns
        -------
        numpy.ndarray
            Broadcast value or derivative in the declared coordinate units.
        """
        if wrt is None:
            return self.value(mass, z)
        if wrt == "redshift":
            return self.d_dz(mass, z)
        derivative = self.d_dlnm(mass, z)
        return derivative / mass if wrt == "mass" else derivative


@dataclass(frozen=True, slots=True)
class MassVariance:
    r"""Represent :math:`S(M,z)=\sigma^2(M,z)` and its partial derivatives.

    Parameters
    ----------
    power : PowerSpectrum, optional
        Linear density spectrum in Mpc^3 at comoving k in Mpc^-1.
    window : callable, optional
        Fourier smoothing window with a physical ``identifier``.
    mass_radius : MeanDensityMassRadius, optional
        Reference mass-to-radius convention.
    evaluator : object
        Numerical representation implementing ``evaluate(model,mass,z,wrt)``
        and ``identifier``. Quadrature requires all three physical inputs;
        a CallableVarianceEvaluator can describe a self-contained analytic law.
    domain : MassRedshiftDomain, optional
        Accepted interpolation domain of a compiled object.
    accuracy_report : AccuracyReport, optional
        Empirical interpolation check relative to the source evaluator.
    cosmology_identifier : str, optional
        Full background context from Cosmology.mass_variance, used to detect
        mixing a variance with a host evaluated in a different cosmology.

    Notes
    -----
    ``__call__`` returns S, ``rms`` returns sqrt(S), and all derivatives
    differentiate S. ``compile`` returns a separate bounded interpolant;
    the source object remains usable for direct computation.
    """

    power: PowerSpectrum | None = None
    window: Any = None
    mass_radius: MeanDensityMassRadius | None = None
    evaluator: Any = None
    domain: MassRedshiftDomain | None = None
    accuracy_report: AccuracyReport | None = None
    cosmology_identifier: str | None = None

    def __post_init__(self) -> None:
        """Require a complete physical definition for each evaluator.

        Raises
        ------
        ValueError
            If quadrature inputs or the evaluator identity are missing.
        """
        if not callable(getattr(self.evaluator, "evaluate", None)) or not isinstance(
            getattr(self.evaluator, "identifier", None), str
        ):
            raise ValueError("An identified variance evaluator is required.")
        if isinstance(self.evaluator, QuadratureVarianceEvaluator):
            if not isinstance(self.power, PowerSpectrum) or not self.power.linear:
                raise ValueError("Variance quadrature requires a linear PowerSpectrum.")
            if not callable(self.window) or not isinstance(
                getattr(self.window, "identifier", None), str
            ):
                raise ValueError("An identified Fourier window is required.")
            if not isinstance(self.mass_radius, MeanDensityMassRadius):
                raise TypeError("Quadrature requires a MeanDensityMassRadius assignment.")
        if self.cosmology_identifier is not None and (
            not isinstance(self.cosmology_identifier, str) or not self.cosmology_identifier.strip()
        ):
            raise ValueError("cosmology_identifier must be a nonempty string or None.")

    @property
    def identifier(self) -> str:
        """Identify the physical variance and numerical representation.

        Returns
        -------
        str
            Full dependency identity used by subsequent EPS calculations.
        """
        return (
            f"mass-variance:v1;power={dependency_key(self.power) if self.power is not None else None};"
            f"window={dependency_key(self.window) if self.window is not None else None};"
            f"mass-radius={dependency_key(self.mass_radius) if self.mass_radius is not None else None};"
            f"evaluator={dependency_key(self.evaluator)};cosmology={self.cosmology_identifier}"
        )

    def __call__(self, mass: Any, z: Any = 0.0) -> np.ndarray:
        """Evaluate dimensionless linear variance S(M,z).

        Parameters
        ----------
        mass, z : array_like
            Positive Lagrangian mass in Msun and nonnegative redshift.

        Returns
        -------
        numpy.ndarray
            Nonnegative S with the broadcast coordinate shape.
        """
        mass, redshift = self._coordinates(mass, z)
        return aligned(
            self.evaluator.evaluate(self, mass, redshift),
            mass.shape,
            "Mass variance",
            nonnegative=True,
            scalar_ok=True,
        )

    def _coordinates(self, mass: Any, z: Any) -> tuple[np.ndarray, np.ndarray]:
        """Check the physical and compiled domains before evaluation.

        Parameters
        ----------
        mass, z : array_like
            Mass in Msun and nonnegative redshift.

        Returns
        -------
        tuple of numpy.ndarray
            Broadcast coordinates within the allowed physical domain.
        """
        mass, redshift = coordinates(mass, z)
        if np.any(redshift < 0):
            raise ValueError("Mass variance uses nonnegative redshifts.")
        if self.domain is not None:
            self.domain.validate(mass, redshift)
        return mass, redshift

    def rms(self, mass: Any, z: Any = 0.0) -> np.ndarray:
        """Evaluate the rms density fluctuation sqrt(S).

        Parameters
        ----------
        mass, z : array_like
            Lagrangian mass in Msun and redshift.

        Returns
        -------
        numpy.ndarray
            Dimensionless sigma with the broadcast shape.
        """
        return np.sqrt(self(mass, z))

    def derivative(self, mass: Any, z: Any = 0.0, *, wrt: str = "ln_mass") -> np.ndarray:
        """Evaluate a partial derivative of S with a named coordinate.

        Parameters
        ----------
        mass, z : array_like
            Positive Lagrangian mass in Msun and nonnegative redshift.
        wrt : {'mass', 'ln_mass', 'redshift'}
            Differentiate at fixed other coordinate. ``ln_mass`` denotes
            natural logarithm, so dS/dlnM = M dS/dM.

        Returns
        -------
        numpy.ndarray
            dS/dM in Msun^-1, or dimensionless dS/dlnM or dS/dz.

        Raises
        ------
        ValueError
            If a coordinate name or requested domain is unsupported.
        """
        if wrt not in ("mass", "ln_mass", "redshift"):
            raise ValueError("wrt must be 'mass', 'ln_mass', or 'redshift'.")
        mass, redshift = self._coordinates(mass, z)
        return aligned(
            self.evaluator.evaluate(self, mass, redshift, wrt=wrt),
            mass.shape,
            "Mass variance derivative",
            scalar_ok=True,
        )

    def compile(
        self,
        *,
        domain: MassRedshiftDomain,
        accuracy: AccuracyTarget | None = None,
        max_refinements: int = 3,
    ) -> MassVariance:
        """Precompute a bounded interpolation of S and its derivatives.

        Parameters
        ----------
        domain : MassRedshiftDomain
            Mass/redshift range and initial tensor-grid resolution.
        accuracy : AccuracyTarget, optional
            Mixed absolute/relative targets for values and derivatives.
        max_refinements : int
            Maximum global grid doublings after the initial grid.

        Returns
        -------
        MassVariance
            New object with the same evaluation API and a numerical report.

        Raises
        ------
        ValueError
            If empirical value or derivative targets remain unmet, or the
            source dependencies or domain change during compilation.

        Notes
        -----
        Interpolation uses ln(M) and z. Strictly positive grids
        interpolate ln(S). Grids containing zeros interpolate sqrt(S) and
        square the interpolant, ensuring nonnegative values; derivatives
        follow the same transformation by the chain rule. Nonincreasing
        mass grids use cubic interpolation that preserves this ordering
        between nodes and redshifts, including flat intervals wherever the
        interpolated mass differences are zero. Independent
        cell-interior checks include S, dS/dlnM and dS/dz. At a singleton
        redshift only mass interpolation is available; redshift derivatives
        use the source evaluator explicitly. The compiled object retains
        snapshots of its physical dependencies and domain and checks these
        before reuse. This is a finite numerical check, not a rigorous bound
        over the full domain.
        """
        if not isinstance(domain, MassRedshiftDomain):
            raise TypeError("domain must be a MassRedshiftDomain.")
        if (
            isinstance(max_refinements, bool)
            or not isinstance(max_refinements, int)
            or max_refinements < 0
        ):
            raise ValueError("max_refinements must be a nonnegative integer.")
        accuracy = AccuracyTarget() if accuracy is None else accuracy
        if not isinstance(accuracy, AccuracyTarget):
            raise TypeError("accuracy must be an AccuracyTarget.")
        source_identifier = self.identifier
        source_context = _variance_context(self)
        current = domain
        for refinement in range(max_refinements + 1):
            mass = current.mass_nodes
            redshift = current.redshift_nodes
            values = self(mass[:, None], redshift[None, :])
            if self.identifier != source_identifier or _variance_context(self) != source_context:
                raise ValueError("Mass variance source changed during compilation.")
            evaluator = _SplineVarianceEvaluator(self, current, values)
            compiled = replace(self, evaluator=evaluator, domain=current, accuracy_report=None)
            # Two interior offsets per cell test curvature beyond grid nodes.
            lm = np.log(mass)
            check_lm = np.concatenate(
                (lm, (2.0 * lm[:-1] + lm[1:]) / 3.0, (lm[:-1] + 2.0 * lm[1:]) / 3.0)
            )
            if len(redshift) > 1:
                check_z = np.concatenate(
                    (
                        redshift,
                        (2.0 * redshift[:-1] + redshift[1:]) / 3.0,
                        (redshift[:-1] + 2.0 * redshift[1:]) / 3.0,
                    )
                )
            else:
                check_z = redshift
            cm, cz = np.broadcast_arrays(np.exp(check_lm)[:, None], check_z[None, :])
            # exp(log(endpoint)) can move one ulp outside the closed domain.
            cm = np.clip(cm, current.mass_min, current.mass_max)
            value_error = float(np.max(accuracy.scaled_error(compiled(cm, cz), self(cm, cz))))
            derivative_error = float(
                np.max(
                    accuracy.scaled_error(
                        compiled.derivative(cm, cz, wrt="ln_mass"),
                        self.derivative(cm, cz, wrt="ln_mass"),
                        derivative=True,
                    )
                )
            )
            if len(redshift) > 1:
                derivative_error = max(
                    derivative_error,
                    float(
                        np.max(
                            accuracy.scaled_error(
                                compiled.derivative(cm, cz, wrt="redshift"),
                                self.derivative(cm, cz, wrt="redshift"),
                                derivative=True,
                            )
                        )
                    ),
                )
            report = AccuracyReport(
                target=accuracy,
                max_scaled_error=value_error,
                derivative_max_scaled_error=derivative_error,
                sample_count=cm.size,
                method=(
                    f"{evaluator.scheme} {'ln(S)' if evaluator.logarithmic else 'sqrt(S)'} interpolation "
                    "versus source at grid and cell thirds; finite check"
                ),
            )
            if self.identifier != source_identifier or _variance_context(self) != source_context:
                raise ValueError("Mass variance source changed during compilation.")
            if report.passed:
                return replace(compiled, accuracy_report=report)
            if refinement < max_refinements:
                current = replace(
                    current,
                    n_mass=2 * current.n_mass - 1,
                    n_redshift=1 if current.z_min == current.z_max else 2 * current.n_redshift - 1,
                )
        raise ValueError(
            "MassVariance.compile did not meet the empirical interpolation targets: "
            f"value scaled error={value_error:.3g}, derivative={derivative_error:.3g}. "
            "Increase grid resolution/refinements or inspect source smoothness."
        )


def _variance_context(model: MassVariance) -> tuple[str | None, ...]:
    """Snapshot the physical inputs and bounded domain of a mass variance.

    Parameters
    ----------
    model : MassVariance
        Direct or compiled variance whose declared dependencies are read.

    Returns
    -------
    tuple of str or None
        Content identities of power, Fourier window, mass-radius relation,
        cosmology and domain, in that order. The numerical evaluator is
        excluded so a table can preserve its direct source's physical inputs.

    Notes
    -----
    Keeping the domain identity as a string records both bounds and grid
    resolution independently of later object replacement. This prevents
    reuse of a smoothing table with a changed mass assignment, cosmology
    or claimed validity range while accepting equivalent dependency objects.
    """
    return (
        dependency_key(model.power) if model.power is not None else None,
        dependency_key(model.window) if model.window is not None else None,
        dependency_key(model.mass_radius) if model.mass_radius is not None else None,
        model.cosmology_identifier,
        model.domain.identifier if model.domain is not None else None,
    )


class _MonotoneMassSpline:
    """Interpolate a decreasing tensor table with coherent cubic derivatives.

    Parameters
    ----------
    ln_mass, redshift : numpy.ndarray
        Increasing node coordinates in ln(M/Msun) and dimensionless z.
        Redshift may have a single node.
    values : numpy.ndarray
        Transformed variance, nonincreasing down each mass column.
    nonnegative : bool
        Whether the transformed coordinate is sqrt(S), not signed ln(S).

    Notes
    -----
    Write each mass cubic in terms of its right endpoint and three
    nonnegative differences between consecutive Bernstein controls. Its
    endpoint differences are h*d/3 for the shared nonnegative knot slope
    magnitudes d and log-mass interval width h. Interpolate the slopes,
    remaining middle differences and last mass value in redshift with
    cubics with limited knot slopes. Reconstruct node values by summing
    the differences. This
    preserves mass ordering and the shared mass slopes at every redshift,
    while keeping both partial derivatives tied to the same surface.
    """

    def __init__(
        self, ln_mass: np.ndarray, redshift: np.ndarray, values: np.ndarray, *, nonnegative: bool
    ) -> None:
        """Precompute the local control polygons of the transformed table.

        Parameters
        ----------
        ln_mass, redshift : numpy.ndarray
            Log-mass and redshift knots of the closed domain.
        values : numpy.ndarray
            Transformed variance at each (mass, redshift) node.
        nonnegative : bool
            Enforce a nonnegative base ordinate for the square-root transform.
        """
        h3 = np.diff(ln_mass)[:, None] / 3.0
        drop = -np.diff(values, axis=0)
        slopes = np.maximum(-CubicSpline(ln_mass, values)(ln_mass, 1), 0.0)
        used = h3 * (slopes[:-1] + slopes[1:])
        scale = np.divide(drop, used, out=np.ones_like(drop), where=used > drop)
        slopes[:-1] *= scale
        # The second endpoint needs the same bound. At shared knots the
        # product of both neighboring bounds is at most either bound.
        slopes[1:] *= scale
        middle = np.maximum(drop - h3 * slopes[:-1] - h3 * slopes[1:], 0.0)

        profiles = np.concatenate((slopes, middle, values[-1:]), axis=0).T
        limited = slice(None) if nonnegative else slice(None, -1)
        if len(redshift) == 1:
            controls = profiles[:, None, :]
        else:
            dz3 = np.diff(redshift)[:, None] / 3.0
            dz = CubicSpline(redshift, profiles)(redshift, 1)
            # Bound the shared z slope at each knot so that the adjacent
            # interior controls stay nonnegative. The base profile in log
            # coordinates is signed and does not need this restriction.
            dz[:-1, limited] = np.maximum(dz[:-1, limited], -profiles[:-1, limited] / dz3)
            dz[1:, limited] = np.minimum(dz[1:, limited], profiles[1:, limited] / dz3)
            controls = np.stack(
                (
                    profiles[:-1],
                    profiles[:-1] + dz3 * dz[:-1],
                    profiles[1:] - dz3 * dz[1:],
                    profiles[1:],
                ),
                axis=1,
            )
        # These limited profiles have nonnegative Bézier controls; remove
        # negative roundoff at exact zeros only. The
        # last profile (base value) is allowed to be negative for ln(S).
        controls[..., limited] = np.maximum(controls[..., limited], 0.0)
        n = len(ln_mass)
        left = controls[..., : n - 1] * h3[:, 0]
        right = controls[..., 1:n] * h3[:, 0]
        middle = controls[..., n:-1]
        drops = left + middle + right
        suffix = np.cumsum(drops[..., ::-1], axis=-1)[..., ::-1]
        base = controls[..., -1:] + np.concatenate(
            (suffix[..., 1:], np.zeros_like(suffix[..., :1])), axis=-1
        )
        self.controls = np.stack((base, left, middle, right), axis=-1)
        self.ln_mass = ln_mass
        self.redshift = redshift

    def evaluate(self, ln_mass: np.ndarray, z: np.ndarray, *, wrt: str | None = None) -> np.ndarray:
        """Evaluate the transformed surface or its analytic partial derivative.

        Parameters
        ----------
        ln_mass, z : numpy.ndarray
            Paired coordinates inside the table, with matching shapes.
        wrt : str or None
            None for values, 'redshift' for d/dz, or a mass derivative
            coordinate for d/dln(M). The caller handles d/dM conversion.

        Returns
        -------
        numpy.ndarray
            Value or derivative with the same shape as the coordinates.
        """
        x = np.clip(
            np.searchsorted(self.ln_mass, ln_mass, side="right") - 1, 0, len(self.ln_mass) - 2
        )
        h = self.ln_mass[x + 1] - self.ln_mass[x]
        t = np.clip((ln_mass - self.ln_mass[x]) / h, 0, 1)
        u = 1 - t
        if len(self.redshift) == 1:
            base, left, middle, right = np.moveaxis(self.controls[0, 0, x, :], -1, 0)
        else:
            j = np.clip(
                np.searchsorted(self.redshift, z, side="right") - 1, 0, len(self.redshift) - 2
            )
            dz = self.redshift[j + 1] - self.redshift[j]
            v = np.clip((z - self.redshift[j]) / dz, 0, 1)
            w = 1 - v
            c = self.controls[j, :, x, :]
            if wrt == "redshift":
                b = np.stack((w**2, 2 * v * w, v**2), axis=-1)
                c = np.diff(c, axis=-2)
                q = 3 * np.einsum("...i,...ij->...j", b, c) / dz[..., None]
            else:
                b = np.stack((w**3, 3 * v * w**2, 3 * v**2 * w, v**3), axis=-1)
                q = np.einsum("...i,...ij->...j", b, c)
            base, left, middle, right = np.moveaxis(q, -1, 0)
        if wrt is None or wrt == "redshift":
            return base + u**3 * left + u**2 * (1 + 2 * t) * middle + u * (1 + t + t * t) * right
        return -3 * (u**2 * left + 2 * t * u * middle + t**2 * right) / h


@dataclass(frozen=True, slots=True, init=False)
class _SplineVarianceEvaluator:
    """Store a bounded, source-identified interpolation of one mass variance.

    Parameters
    ----------
    source : MassVariance
        Direct evaluator against which the table is checked.
    domain : MassRedshiftDomain
        Closed physical domain of the tensor table.
    values : numpy.ndarray
        Nonnegative S with shape (n_mass, n_redshift).

    Notes
    -----
    Source and owning-model identities are compared with compilation
    snapshots before every value or derivative. The owning domain records
    the actual table, while the source may retain a different validity
    domain. A positive grid interpolates ln(S); a grid containing zeros
    interpolates sqrt(S) and returns its square, with coherent chain-rule
    derivatives. Samples ordered in mass retain that ordering throughout
    the table; genuinely nonmonotone input is not forcibly reordered.
    Custom callbacks must honor their declared identities;
    arbitrary Python closure mutations require an updated provider identity.
    """

    source: MassVariance
    source_identifier: str
    source_context: tuple[str | None, ...]
    compiled_context: tuple[str | None, ...]
    domain: MassRedshiftDomain
    spline: Any
    logarithmic: bool
    scheme: str

    def __init__(
        self, source: MassVariance, domain: MassRedshiftDomain, values: np.ndarray
    ) -> None:
        """Build an interpolation in log mass and optionally redshift.

        Parameters
        ----------
        source : MassVariance
            Identified direct numerical reference.
        domain : MassRedshiftDomain
            Closed mass/redshift interpolation range.
        values : numpy.ndarray
            S values on the domain tensor grid.
        """
        logarithmic = bool(np.all(values > 0))
        tabulated = np.log(values) if logarithmic else np.sqrt(values)
        lm, redshift = np.log(domain.mass_nodes), domain.redshift_nodes
        monotone = bool(np.all(np.diff(tabulated, axis=0) <= 0))
        if monotone:
            spline = _MonotoneMassSpline(lm, redshift, tabulated, nonnegative=not logarithmic)
        elif len(redshift) == 1:
            spline = CubicSpline(lm, tabulated[:, 0], extrapolate=False)
        else:
            spline = RectBivariateSpline(
                lm, redshift, tabulated, kx=min(3, len(lm) - 1), ky=min(3, len(redshift) - 1), s=0
            )
        object.__setattr__(self, "source", source)
        object.__setattr__(self, "source_identifier", source.identifier)
        source_context = _variance_context(source)
        object.__setattr__(self, "source_context", source_context)
        object.__setattr__(self, "compiled_context", (*source_context[:-1], domain.identifier))
        object.__setattr__(self, "domain", domain)
        object.__setattr__(self, "spline", spline)
        object.__setattr__(self, "logarithmic", logarithmic)
        object.__setattr__(self, "scheme", "monotone-mass cubic" if monotone else "cubic")

    @property
    def identifier(self) -> str:
        """Identify the source physics and finite interpolation grid.

        Returns
        -------
        str
            Numerical table identity, including the source evaluator.
        """
        transform = "ln(S)" if self.logarithmic else "sqrt(S)"
        return (
            f"spline:v3:{self.compiled_context[-1]};transform={transform};scheme={self.scheme};"
            f"source={self.source_identifier};source-domain={self.source_context[-1]}"
        )

    def evaluate(
        self, model: MassVariance, mass: Any, z: Any, *, wrt: str | None = None
    ) -> np.ndarray:
        """Evaluate the same interpolant for the value and its derivatives.

        Parameters
        ----------
        model : MassVariance
            Owning compiled variance object.
        mass, z : array_like
            Mass in Msun and nonnegative redshift within the table domain.
        wrt : {None, 'mass', 'ln_mass', 'redshift'}
            Requested partial derivative coordinate.

        Returns
        -------
        numpy.ndarray
            Interpolated value or derivative in the requested units.

        Raises
        ------
        ValueError
            If the source or owning physical dependencies/domain differ
            from their compilation snapshots, or a query is outside the
            actual table domain. Rebuild from the intended source model.
        """
        if (
            self.source.identifier != self.source_identifier
            or _variance_context(self.source) != self.source_context
        ):
            raise ValueError("Mass variance source changed; compile a new table.")
        if _variance_context(model) != self.compiled_context:
            raise ValueError(
                "Compiled mass variance dependencies or domain changed; "
                "compile a new table from the source model."
            )
        self.domain.validate(mass, z)
        lm = np.log(mass)
        singleton = self.domain.z_min == self.domain.z_max
        if singleton and wrt == "redshift":
            return self.source.derivative(mass, z, wrt=wrt)
        if isinstance(self.spline, _MonotoneMassSpline):
            raw = self.spline.evaluate(lm, z)
        else:
            raw = np.asarray(self.spline(lm) if singleton else self.spline.ev(lm, z)).reshape(
                mass.shape
            )
        value = np.exp(raw) if self.logarithmic else raw**2
        if wrt is None:
            return value
        if isinstance(self.spline, _MonotoneMassSpline):
            derivative = self.spline.evaluate(lm, z, wrt=wrt)
        elif singleton:
            derivative = self.spline(lm, 1)
        else:
            derivative = self.spline.ev(lm, z, dx=int(wrt != "redshift"), dy=int(wrt == "redshift"))
        derivative = np.asarray(derivative).reshape(mass.shape)
        derivative = value * derivative if self.logarithmic else 2 * raw * derivative
        return derivative / mass if wrt == "mass" else derivative
