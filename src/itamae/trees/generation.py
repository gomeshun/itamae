"""Mass-conserving binary EPS realizations with an explicit unresolved cutoff."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from hashlib import sha256
import json
import math
from typing import Any

import numpy as np
from scipy.integrate import cumulative_trapezoid

from itamae.eps import ExtendedPressSchechter, MarkovFirstCrossing
from itamae.eps.model import _component_identifier, _cosmology_identifier

from .core import MergerTree


def _real_array(value: Any, name: str) -> np.ndarray:
    """Require finite real coordinates before computing merger probabilities.

    Parameters
    ----------
    value : array_like
        Mass, variance, derivative or barrier values in the caller's units.
    name : str
        Physical quantity used to identify malformed input.

    Returns
    -------
    numpy.ndarray
        Finite float64 values with unchanged shape.

    Raises
    ------
    ValueError
        If values are complex, nonnumeric or outside finite float64 range.
    """
    array = np.asarray(value)
    if array.dtype.kind not in "iuf":
        raise ValueError(f"{name} must contain finite real values.")
    with np.errstate(over="ignore", invalid="ignore"):
        array = np.asarray(array, dtype=np.float64)
    if np.any(~np.isfinite(array)):
        raise ValueError(f"{name} must contain finite real values.")
    return array


def _aligned(value: Any, shape: tuple[int, ...], name: str) -> np.ndarray:
    """Keep EPS rates aligned with the masses at which they are integrated.

    Parameters
    ----------
    value : array_like
        Finite real output from a physical model.
    shape : tuple of int
        Requested mass or redshift shape.
    name : str
        Model quantity for diagnostic messages.

    Returns
    -------
    numpy.ndarray
        Scalar output broadcast to shape, or an exactly aligned array.

    Raises
    ------
    ValueError
        If the model introduces an unrelated axis or nonfinite values.
    """
    array = _real_array(value, name)
    if array.shape not in ((), shape):
        raise ValueError(f"{name} must be scalar or have shape {shape}.")
    return np.broadcast_to(array, shape)


def _json_numeric(value: Any) -> Any:
    """Preserve a NumPy random generator's full state as reproducible provenance.

    Parameters
    ----------
    value : object
        NumPy array or scalar encountered while serializing RNG state.

    Returns
    -------
    object
        A JSON-compatible list or scalar with all state bits retained.

    Raises
    ------
    TypeError
        If an RNG exposes a state object without a supported numeric encoding.
    """
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(f"Unsupported random-state value: {type(value).__name__}.")


@dataclass(frozen=True, slots=True)
class BinarySplitSolver:
    """Control the numerical realization of the small-step binary EPS process.

    Parameters
    ----------
    max_split_probability : float, optional
        Upper bound on the expected resolved splits in an internal barrier step.
        The numerical default 0.05 keeps multiple-split corrections small.
    max_accretion_fraction : float, optional
        Maximum smoothly removed mass fraction per internal step, default 0.01.
    max_barrier_fraction : float, optional
        Bound on Delta omega/sqrt(S(M/2)-S(M)); below twice the resolution,
        S(M_resolution)-S(M) supplies the variance interval instead.
    mass_grid_size : int, optional
        Number of logarithmic mass nodes used for the split-rate quadrature and
        piecewise-linear probability density. This is a numerical resolution,
        rather than an error tolerance or a physical calibration parameter.
    max_steps : int, optional
        Maximum internal branch steps across one generated realization.
    max_nodes : int, optional
        Maximum stored nodes plus live branches while constructing a tree.

    Notes
    -----
    Smaller probability and barrier controls reduce finite-step effects, while
    increasing mass_grid_size resolves the numerical splitting distribution.
    None of these controls guarantees agreement with the exact EPS conditional
    mass function: binary splitting is itself an approximation. Parameters here
    are implementation choices, rather than the fitted coefficients of the
    Parkinson et al. modification.

    References
    ----------
    Parkinson, Cole & Helly (2008), Section 2.1 and Appendix A,
    doi:10.1111/j.1365-2966.2007.12517.x, arXiv:0708.1382.
    """

    max_split_probability: float = 0.05
    max_accretion_fraction: float = 0.01
    max_barrier_fraction: float = 0.1
    mass_grid_size: int = 257
    max_steps: int = 100_000
    max_nodes: int = 100_000

    def __post_init__(self) -> None:
        """Validate numerical bounds before interpreting any random draw.

        Raises
        ------
        ValueError
            If fractional controls are outside (0, 0.5), the mass grid has fewer
            than 17 nodes, or work budgets are not positive integers.
        """
        for name in (
            "max_split_probability",
            "max_accretion_fraction",
            "max_barrier_fraction",
        ):
            value = _real_array(getattr(self, name), name)
            if value.ndim != 0 or not 0 < float(value) < 0.5:
                raise ValueError(f"{name} must be a scalar in (0, 0.5).")
            object.__setattr__(self, name, float(value))
        for name, minimum in (("mass_grid_size", 17), ("max_steps", 1), ("max_nodes", 1)):
            value = getattr(self, name)
            if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
                raise ValueError(f"{name} must be an integer >= {minimum}.")
            if value < minimum:
                raise ValueError(f"{name} must be an integer >= {minimum}.")
            object.__setattr__(self, name, int(value))


@dataclass(frozen=True, slots=True)
class _SplitRates:
    """Hold an EPS split probability density and unresolved mass rate.

    Parameters
    ----------
    log_mass : numpy.ndarray
        Natural logarithms of progenitor masses in Msun.
    density : numpy.ndarray
        Resolved number rate per d ln(mass) d omega at log_mass.
    cumulative : numpy.ndarray
        Integrated resolved number rate per d omega from the resolution floor.
    smooth_fraction_rate : float
        Fractional unresolved mass per d omega between the explicit minimum
        mass and the resolution floor.
    variance_step : float
        Positive variance interval setting the small-barrier-step criterion.

    Notes
    -----
    Arrays describe a numerical piecewise-linear density in ln(mass). Empty
    arrays denote a parent below twice the resolved mass, which cannot split
    into two resolved progenitors in the infinitesimal-step approximation.
    """

    log_mass: np.ndarray
    density: np.ndarray
    cumulative: np.ndarray
    smooth_fraction_rate: float
    variance_step: float

    @property
    def split_rate(self) -> float:
        """Return the total resolved event rate per barrier increment.

        Returns
        -------
        float
            Nonnegative integral of the numerical split probability density.
        """
        return 0.0 if self.cumulative.size == 0 else float(self.cumulative[-1])

    def draw(self, rng: np.random.Generator) -> float:
        """Invert the integrated piecewise-linear density for one progenitor mass.

        Parameters
        ----------
        rng : numpy.random.Generator
            Caller-owned generator supplying a uniform variate on [0, 1).

        Returns
        -------
        float
            Progenitor mass in Msun between the resolved floor and M_parent/2.

        Raises
        ------
        ValueError
            If there is no positive resolved splitting probability.

        Notes
        -----
        The quadratic integral within each ln(mass) cell is inverted with a
        cancellation-resistant expression. Thus samples follow exactly the
        density used in the trapezoid normalization, up to floating-point error.
        """
        if self.split_rate <= 0:
            raise ValueError("A progenitor draw requires a positive resolved split rate.")
        target = rng.random() * self.split_rate
        index = min(
            int(np.searchsorted(self.cumulative, target, side="right")) - 1, self.log_mass.size - 2
        )
        width = self.log_mass[index + 1] - self.log_mass[index]
        left_density = self.density[index]
        slope = (self.density[index + 1] - left_density) / width
        area = target - self.cumulative[index]
        discriminant = max(0.0, left_density**2 + 2 * slope * area)
        denominator = left_density + math.sqrt(discriminant)
        offset = 0.0 if area == 0 else 2 * area / denominator
        return math.exp(float(self.log_mass[index] + min(width, max(0.0, offset))))


@dataclass(slots=True)
class _RunStatistics:
    """Track work and realized numerical controls for reproducible tree output.

    Parameters
    ----------
    steps : int, optional
        Number of internal backward-time branch steps performed.
    split_events : int, optional
        Number of accepted binary splitting events.
    max_split_probability, max_accretion_fraction : float, optional
        Largest actual per-step probability and removed fraction.

    Notes
    -----
    These are numerical diagnostics. They do not measure agreement with an
    N-body simulation or the convergence of an ensemble progenitor function.
    """

    steps: int = 0
    split_events: int = 0
    max_split_probability: float = 0.0
    max_accretion_fraction: float = 0.0


@dataclass(frozen=True, slots=True)
class EPSMergerTreeGenerator:
    r"""Generate correlated mass-conserving trees with a binary EPS approximation.

    Parameters
    ----------
    eps : ExtendedPressSchechter
        Variance S(M,0) and monotonic barrier omega(z). The first_crossing model
        must be exactly MarkovFirstCrossing, since the implemented small-step
        rates use the constant-barrier Markov formula.
    mass_resolution : float
        Smallest stored halo mass in Msun. Parents and all returned resolved
        progenitors use the explicitly chosen mass_definition.
    minimum_mass : float
        Positive lower mass cutoff, strictly below mass_resolution, for the
        unresolved mass integral. The variance must cover this mass through the
        root mass at z=0. Contributions below minimum_mass are omitted; this
        cutoff is part of the physical/numerical approximation and should be
        varied in convergence studies.
    solver : BinarySplitSolver, optional
        Fixed integration, sampling and work-budget controls.
    mass_definition : str, optional
        Descriptive halo mass convention attached to the generated realization.
        The generator performs no conversion between spherical-overdensity or
        friends-of-friends definitions. Default is "vir".
    cosmology_identifier : str, optional
        Explicit cosmology identity, checked against known variance/barrier
        contexts. When omitted, their common declared identity is inherited.

    Notes
    -----
    Time integration proceeds backward, in increasing collapse barrier omega.
    For m < M/2, the instantaneous number rate is

    .. math::

        \frac{dN}{d\ln m\,d\omega}
        = \frac{M}{m}\frac{|dS/d\ln m|}
          {\sqrt{2\pi}[S(m)-S(M)]^{3/2}}.

    A step uses a Bernoulli split with probability Delta omega times the
    integrated rate. Smooth unresolved mass is removed at the same time. The
    S-variable integral gives its fractional rate as sqrt(2/pi) times
    [(S(M_resolution)-S(M))**(-1/2) -
    (S(minimum_mass)-S(M))**(-1/2)]. The complementary resolved fragment carries
    the remaining parent mass, so each internal event conserves mass.

    This implements the uncalibrated Cole-style algorithm described in
    Parkinson et al. Section 2.1 with direct numerical quadrature, rather than
    their Appendix A rejection sampler or their fitted correction. Binary EPS
    trees do not reproduce every EPS conditional mass function exactly. The
    object supplies hierarchical mass histories, while orbital, density-profile
    and prompt-cusp physics remain separate prescriptions.

    References
    ----------
    Parkinson, Cole & Helly (2008), Eqs. (2)--(5), Section 2.1,
    doi:10.1111/j.1365-2966.2007.12517.x, arXiv:0708.1382.
    Lacey & Cole (1993), Eq. (2.15), doi:10.1093/mnras/262.3.627.
    """

    eps: ExtendedPressSchechter
    mass_resolution: float = field(kw_only=True)
    minimum_mass: float = field(kw_only=True)
    solver: BinarySplitSolver = field(default_factory=BinarySplitSolver, kw_only=True)
    mass_definition: str = field(default="vir", kw_only=True)
    cosmology_identifier: str | None = field(default=None, kw_only=True)

    def __post_init__(self) -> None:
        """Bind the numerical generator to its supported physical EPS prescription.

        Raises
        ------
        TypeError
            If EPS or solver has an unsupported type or first crossing uses
            another physical model.
        ValueError
            If mass cutoffs, mass convention or known cosmologies conflict.

        References
        ----------
        Parkinson, Cole & Helly (2008), Eqs. (2)--(5),
        doi:10.1111/j.1365-2966.2007.12517.x; these rates specifically assume
        the constant-barrier Markov first-crossing model.
        """
        if not isinstance(self.eps, ExtendedPressSchechter):
            raise TypeError("eps must be an ExtendedPressSchechter model.")
        if type(self.eps.first_crossing) is not MarkovFirstCrossing:
            raise TypeError("Binary EPS generation requires the MarkovFirstCrossing model.")
        if not isinstance(self.solver, BinarySplitSolver):
            raise TypeError("solver must be a BinarySplitSolver.")
        for name in ("mass_resolution", "minimum_mass"):
            value = _real_array(getattr(self, name), name)
            if value.ndim != 0 or float(value) <= 0:
                raise ValueError(f"{name} must be a positive scalar mass in Msun.")
            object.__setattr__(self, name, float(value))
        if self.minimum_mass >= self.mass_resolution:
            raise ValueError("minimum_mass must be strictly below mass_resolution.")
        if not isinstance(self.mass_definition, str) or not self.mass_definition.strip():
            raise ValueError("mass_definition must identify a nonempty mass convention.")
        self.eps._check_cosmology()
        identities = {
            _cosmology_identifier(self.eps.variance),
            _cosmology_identifier(self.eps.barrier),
            self.cosmology_identifier,
        }
        identities.discard(None)
        if any(not isinstance(value, str) or not value.strip() for value in identities):
            raise ValueError("cosmology_identifier must be a nonempty string when supplied.")
        if len(identities) > 1:
            raise ValueError("Generator, variance and barrier must share one cosmology.")
        object.__setattr__(self, "cosmology_identifier", next(iter(identities), None))

    def _rates(self, parent_mass: float) -> _SplitRates:
        """Integrate instantaneous resolved and unresolved EPS rates for one parent.

        Parameters
        ----------
        parent_mass : float
            Current parent mass in Msun, strictly above mass_resolution.

        Returns
        -------
        _SplitRates
            Number density per dln(mass) domega, smooth fractional rate and the
            variance interval used to control the infinitesimal-step expansion.

        Raises
        ------
        ValueError
            If variance is negative, increases with mass, has an invalid slope,
            is insufficiently resolved to distinguish parent/progenitor scales,
            or returns nonfinite/incorrectly shaped values.

        Notes
        -----
        The smooth integral is exact in S between the two stated mass cutoffs.
        Resolved rates use a trapezoidal rule in ln(mass). Checks on a logarithmic
        grid and derivative values detect sampled violations of decreasing S;
        they are not a proof of monotonicity between all model evaluations.

        References
        ----------
        Parkinson, Cole & Helly (2008), Eqs. (2)--(5),
        doi:10.1111/j.1365-2966.2007.12517.x. The finite lower cutoff replaces
        the zero-mass lower endpoint of their Eq. (5).
        """
        if not math.isfinite(parent_mass) or parent_mass <= self.mass_resolution:
            raise ValueError("Rate evaluation requires parent_mass > mass_resolution.")
        probe = np.geomspace(self.minimum_mass, parent_mass, self.solver.mass_grid_size)
        probe_s = _aligned(self.eps.variance(probe, 0.0), probe.shape, "variance")
        probe_slope = _aligned(
            self.eps.variance.derivative(probe, 0.0, wrt="ln_mass"),
            probe.shape,
            "variance derivative",
        )
        if np.any(probe_s < 0) or np.any(np.diff(probe_s) > 0) or np.any(probe_slope > 0):
            raise ValueError("Binary EPS requires nonnegative variance decreasing with mass.")
        parent_s = float(probe_s[-1])
        minimum_s = float(probe_s[0])
        resolution_s = float(
            _aligned(self.eps.variance(self.mass_resolution, 0.0), (), "resolution variance")
        )
        resolution_delta = resolution_s - parent_s
        minimum_delta = minimum_s - parent_s
        if resolution_delta <= 0 or minimum_delta < resolution_delta:
            raise ValueError("Variance must distinguish the parent and unresolved mass scales.")
        # Rationalize the reciprocal-root difference for a narrow unresolved interval.
        ratio = math.sqrt(resolution_delta / minimum_delta)
        fractional_difference = (minimum_s - resolution_s) / minimum_delta / (1 + ratio)
        smooth = math.sqrt(2 / math.pi) * fractional_difference / math.sqrt(resolution_delta)
        if parent_mass <= 2 * self.mass_resolution:
            empty = np.empty(0, dtype=float)
            return _SplitRates(empty, empty, empty, smooth, resolution_delta)
        masses = np.geomspace(self.mass_resolution, parent_mass / 2, self.solver.mass_grid_size)
        variance = _aligned(self.eps.variance(masses, 0.0), masses.shape, "progenitor variance")
        derivative = _aligned(
            self.eps.variance.derivative(masses, 0.0, wrt="ln_mass"),
            masses.shape,
            "progenitor variance derivative",
        )
        delta = variance - parent_s
        if np.any(delta <= 0) or np.any(derivative > 0) or np.any(np.diff(variance) > 0):
            raise ValueError("Binary EPS requires variance decreasing across progenitor scales.")
        with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
            density = parent_mass / masses * (-derivative) / (math.sqrt(2 * math.pi) * delta**1.5)
        if np.any(~np.isfinite(density)) or not math.isfinite(smooth):
            raise ValueError("Binary EPS rates exceed finite numerical representation.")
        log_mass = np.log(masses)
        cumulative = cumulative_trapezoid(density, log_mass, initial=0.0)
        if np.any(~np.isfinite(cumulative)):
            raise ValueError("The integrated split rate must remain finite.")
        return _SplitRates(log_mass, density, cumulative, smooth, float(delta[-1]))

    def _advance(
        self,
        parent_mass: float,
        omega_start: float,
        omega_stop: float,
        rng: np.random.Generator,
        statistics: _RunStatistics,
        stored_nodes: int,
    ) -> list[float]:
        """Evolve every resolved fragment of one parent to the next output epoch.

        Parameters
        ----------
        parent_mass : float
            Descendant mass in Msun at omega_start.
        omega_start, omega_stop : float
            Increasing dimensionless collapse barriers, defining backward time.
        rng : numpy.random.Generator
            Shared source of independent uniform variates.
        statistics : _RunStatistics
            Mutable numerical work and step-control counters for this run.
        stored_nodes : int
            Number of already stored graph nodes, used to enforce memory limits.

        Returns
        -------
        list of float
            Resolved progenitor masses at omega_stop, in deterministic traversal
            order. Missing parent mass belongs to the unresolved reservoir.

        Raises
        ------
        RuntimeError
            If a step cannot advance at floating-point precision or an explicit
            node/step budget is exhausted. Partial realizations are never returned.

        Notes
        -----
        A proposed binary event partitions M(1-F) into the sampled fragment and
        its complement. Each fragment below mass_resolution joins the unresolved
        reservoir. Above the limit, both branches evolve independently to the
        same requested earlier epoch; intermediate binary nodes are omitted from
        the returned snapshot graph.

        References
        ----------
        Parkinson, Cole & Helly (2008), Section 2.1,
        doi:10.1111/j.1365-2966.2007.12517.x.
        """
        pending = [(parent_mass, omega_start)]
        resolved: list[float] = []
        while pending:
            mass, omega = pending.pop()
            while mass > self.mass_resolution and omega < omega_stop:
                if statistics.steps >= self.solver.max_steps:
                    raise RuntimeError(
                        "Merger-tree max_steps budget exhausted; increase it explicitly."
                    )
                rates = self._rates(mass)
                step = min(
                    omega_stop - omega,
                    self.solver.max_barrier_fraction * math.sqrt(rates.variance_step),
                )
                if rates.split_rate > 0:
                    step = min(step, self.solver.max_split_probability / rates.split_rate)
                if rates.smooth_fraction_rate > 0:
                    step = min(
                        step, self.solver.max_accretion_fraction / rates.smooth_fraction_rate
                    )
                next_omega = min(omega_stop, omega + step)
                if not math.isfinite(next_omega) or next_omega <= omega:
                    raise RuntimeError(
                        "The required merger-tree barrier step is below numerical precision."
                    )
                probability = rates.split_rate * step
                fraction = rates.smooth_fraction_rate * step
                statistics.steps += 1
                statistics.max_split_probability = max(
                    statistics.max_split_probability, probability
                )
                statistics.max_accretion_fraction = max(statistics.max_accretion_fraction, fraction)
                remainder = mass * (1 - fraction)
                if rng.random() < probability:
                    first = rates.draw(rng)
                    second = remainder - first
                    if second <= 0 or not math.isfinite(second):
                        raise RuntimeError(
                            "Binary splitting failed to conserve a positive parent mass."
                        )
                    if stored_nodes + len(pending) + len(resolved) + 2 > self.solver.max_nodes:
                        raise RuntimeError(
                            "Merger-tree max_nodes budget exhausted; increase it explicitly."
                        )
                    statistics.split_events += 1
                    pending.append((first, next_omega))
                    pending.append((second, next_omega))
                    break
                mass, omega = remainder, next_omega
            else:
                # An exactly resolved floor is a terminal branch when further
                # evolution is requested, and a valid node at the output boundary.
                if omega >= omega_stop and mass >= self.mass_resolution:
                    if stored_nodes + len(pending) + len(resolved) + 1 > self.solver.max_nodes:
                        raise RuntimeError(
                            "Merger-tree max_nodes budget exhausted; increase it explicitly."
                        )
                    resolved.append(mass)
        return resolved

    def generate(self, root_mass: float, redshifts: Any, *, rng: Any) -> MergerTree:
        """Draw a complete resolved realization at explicitly requested snapshots.

        Parameters
        ----------
        root_mass : float
            Final descendant mass in Msun, at least mass_resolution.
        redshifts : array_like, shape (n_snapshots,)
            At least two strictly increasing nonnegative redshifts. The first
            is the root epoch; larger redshifts are generated backward in time.
        rng : int or numpy.random.Generator
            Explicit seed or caller-owned random generator. Reusing an integer
            seed with identical models, settings and NumPy version reproduces
            the realization; a supplied generator advances its state.

        Returns
        -------
        MergerTree
            One temporal tree with unit-count realized halos, integer IDs and
            Msun masses. The column unresolved_accretion_mass is the parent
            mass minus all its resolved immediate progenitor masses at the next
            requested snapshot. It includes smooth accretion and branches that
            cross below resolution. For boundary=True nodes at the final
            requested redshift, that column is zero because no earlier interval
            was requested; their mass budget is deliberately unassigned.

        Raises
        ------
        ValueError
            If masses, epochs, model outputs or cosmology contexts are invalid.
        TypeError
            If rng has an unsupported type.
        RuntimeError
            If numerical precision or an explicit work budget prevents completion.

        Notes
        -----
        IDs are local to this realization. The main_progenitor flag selects the
        most massive resolved progenitor at each requested output, which can
        differ from a historical main-branch prescription in simulation trees.
        Positions, velocities, host containment and density profiles are not
        synthesized. Metadata retains the initial random state, cutoff, model
        identities, requested snapshots and realized numerical controls.

        References
        ----------
        Parkinson, Cole & Helly (2008), Eqs. (2)--(5),
        doi:10.1111/j.1365-2966.2007.12517.x; binary EPS with the explicitly
        documented finite unresolved cutoff and numerical quadrature.
        """
        mass = _real_array(root_mass, "root_mass")
        if mass.ndim != 0 or float(mass) < self.mass_resolution:
            raise ValueError("root_mass must be a scalar >= mass_resolution in Msun.")
        z = _real_array(redshifts, "redshifts")
        if z.ndim != 1 or z.size < 2 or np.any(z < 0) or np.any(np.diff(z) <= 0):
            raise ValueError(
                "redshifts must contain at least two strictly increasing nonnegative epochs."
            )
        self.eps._check_cosmology()
        for component in (self.eps.variance, self.eps.barrier):
            identity = _cosmology_identifier(component)
            if identity is not None and identity != self.cosmology_identifier:
                raise ValueError("Generator and current EPS models must share one cosmology.")
        omega = _aligned(self.eps.barrier(z), z.shape, "collapse barrier")
        if np.any(omega <= 0) or np.any(np.diff(omega) <= 0):
            raise ValueError(
                "The collapse barrier must be positive and strictly increase with redshift."
            )
        if isinstance(rng, (bool, np.bool_)) or not isinstance(
            rng, (int, np.integer, np.random.Generator)
        ):
            raise TypeError("rng must be an explicit integer seed or numpy.random.Generator.")
        generator = np.random.default_rng(rng)
        state_json = json.dumps(
            generator.bit_generator.state, default=_json_numeric, sort_keys=True
        )
        initial_state = json.loads(state_json)
        root = float(mass)
        columns: dict[str, list[Any]] = {
            "halo_id": [0],
            "descendant_id": [-1],
            "scale_factor": [1 / (1 + z[0])],
            "mass": [root],
            "snapshot_index": [0],
            "main_progenitor": [False],
            "unresolved_accretion_mass": [0.0],
            "boundary": [False],
        }
        frontier = [0]
        statistics = _RunStatistics()
        for snapshot in range(1, z.size):
            next_frontier: list[int] = []
            for parent in frontier:
                parent_mass = float(columns["mass"][parent])
                progenitors = self._advance(
                    parent_mass,
                    float(omega[snapshot - 1]),
                    float(omega[snapshot]),
                    generator,
                    statistics,
                    len(columns["halo_id"]),
                )
                unresolved = parent_mass - math.fsum(progenitors)
                if unresolved < -1e-12 * parent_mass or not math.isfinite(unresolved):
                    raise RuntimeError("Resolved progenitors violate the parent's mass budget.")
                columns["unresolved_accretion_mass"][parent] = max(0.0, unresolved)
                largest = int(np.argmax(progenitors)) if progenitors else -1
                for index, progenitor_mass in enumerate(progenitors):
                    node = len(columns["halo_id"])
                    columns["halo_id"].append(node)
                    columns["descendant_id"].append(parent)
                    columns["scale_factor"].append(1 / (1 + z[snapshot]))
                    columns["mass"].append(progenitor_mass)
                    columns["snapshot_index"].append(snapshot)
                    columns["main_progenitor"].append(index == largest)
                    columns["unresolved_accretion_mass"].append(0.0)
                    columns["boundary"].append(snapshot == z.size - 1)
                    next_frontier.append(node)
            frontier = next_frontier
            if not frontier:
                break
        integer_columns = {"halo_id", "descendant_id", "snapshot_index"}
        boolean_columns = {"main_progenitor", "boundary"}
        arrays = {
            name: np.asarray(
                values,
                dtype=np.int64
                if name in integer_columns
                else (bool if name in boolean_columns else float),
            )
            for name, values in columns.items()
        }
        metadata = {
            "generator": "cole-binary-eps-finite-cutoff:v1",
            "reference": "https://doi.org/10.1111/j.1365-2966.2007.12517.x",
            "variance_reference_redshift": 0.0,
            "variance_identifier": _component_identifier(self.eps.variance),
            "barrier_identifier": _component_identifier(self.eps.barrier),
            "first_crossing_identifier": _component_identifier(self.eps.first_crossing),
            "mass_resolution_msun": self.mass_resolution,
            "minimum_mass_msun": self.minimum_mass,
            "unresolved_below_minimum": "omitted",
            "calibration": "uncalibrated binary EPS",
            "main_progenitor_policy": "most massive at each requested snapshot",
            "requested_redshifts": z.tolist(),
            "solver": asdict(self.solver),
            "numerical_diagnostics": asdict(statistics),
            "rng_initial_state": initial_state,
            "rng_state_sha256": sha256(state_json.encode()).hexdigest(),
            "numpy_version": np.__version__,
        }
        return MergerTree(
            arrays,
            mass_definition=self.mass_definition,
            cosmology_identifier=self.cosmology_identifier,
            metadata=metadata,
        )
