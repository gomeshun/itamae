"""Reusable subhalo evolution models with explicit staged numerical work.

The characteristic solver evolves independent halo bound masses in redshift.
Compilation tabulates the mass response for a fixed host, mass law, cosmology,
and set of output epochs. Incoming expected-count weights remain run-time data.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from types import MappingProxyType
from typing import Any, Mapping

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from itamae.compilation import AccuracyReport, AccuracyTarget, dependency_key

from .components import _finite
from .ode import solve_evolution


def _scalar_redshift(value):
    """Validate one nonnegative population snapshot epoch.

    Parameters
    ----------
    value : float
        Dimensionless redshift of the requested population.

    Returns
    -------
    float
        Finite nonnegative scalar redshift.

    Raises
    ------
    ValueError
        If the snapshot epoch is not a finite nonnegative scalar.
    """
    z = _finite(value, "target redshift")
    if z.ndim or z < 0:
        raise ValueError("target redshift must be a nonnegative scalar.")
    return float(z)


@dataclass(frozen=True, slots=True)
class EvolutionDomain:
    """Declare the incoming nodes and output epochs covered by compilation.

    Parameters
    ----------
    mass : tuple[float, float]
        Strictly increasing positive incoming mass bounds in Msun.
    accretion_redshift : tuple[float, float]
        Strictly increasing nonnegative incoming redshift bounds.
    target_redshifts : tuple[float, ...], optional
        Finite set of snapshot epochs. Each must lie at or below the largest
        incoming redshift. A compiled model evaluates precisely these epochs.

    Notes
    -----
    The host must cover each target and the complete applicable accretion
    range. This numerical domain is separate from a physical calibration
    domain. Resolution and refinement controls belong to the solver.
    """

    mass: tuple[float, float]
    accretion_redshift: tuple[float, float]
    target_redshifts: tuple[float, ...] = (0.0,)

    def __post_init__(self):
        """Require finite ordered physical coordinates and distinct snapshots.

        Raises
        ------
        ValueError
            If a bound is invalid or a target lies beyond all accretion.
        """
        for name in ("mass", "accretion_redshift"):
            bounds = _finite(getattr(self, name), name)
            if bounds.shape != (2,) or bounds[0] >= bounds[1]:
                raise ValueError(f"{name} must contain two strictly increasing bounds.")
            if bounds[0] < 0 or (name == "mass" and bounds[0] == 0):
                raise ValueError(f"{name} lower bound is outside its physical range.")
            object.__setattr__(self, name, tuple(map(float, bounds)))
        targets = tuple(_scalar_redshift(z) for z in self.target_redshifts)
        if not targets or len(set(targets)) != len(targets):
            raise ValueError("target_redshifts must be nonempty and distinct.")
        if max(targets) > self.accretion_redshift[1]:
            raise ValueError("target redshifts must not exceed all incoming epochs.")
        object.__setattr__(self, "target_redshifts", targets)

    def state_key(self):
        """Identify physical coverage independently of any source abundance.

        Returns
        -------
        tuple
            Incoming bounds and declared output epochs.
        """
        return self.mass, self.accretion_redshift, self.target_redshifts


@dataclass(frozen=True, slots=True)
class CharacteristicSolver:
    """Integrate independent halo masses and optionally compile their response.

    Parameters
    ----------
    method : str, optional
        Method passed to the existing ``solve_evolution`` ODE controller.
    rtol, atol : float, optional
        Positive local error controls for the integrated log-retention state.
        These are distinct from a compilation comparison target.
    n_mass, n_redshift : int, optional
        Initial table dimensions in log incoming mass and accretion redshift.
    max_refinements : int, optional
        Maximum number of uniform bisections of both table axes when sampled
        interpolation errors exceed the requested ``AccuracyTarget``.

    Notes
    -----
    The mass law returns nonnegative ``d ln(m)/dz``. The solver integrates
    ``ln(m/m_acc)`` from ``z_acc`` down to the target and retains positive mass.
    Each component is independent of incoming population abundance and of
    concentration. Coupled transport or concentration-dependent mass loss
    needs a solver with additional state variables.
    """

    method: str = "DOP853"
    rtol: float = 1e-9
    atol: float = 1e-11
    n_mass: int = 17
    n_redshift: int = 17
    max_refinements: int = 3

    def __post_init__(self):
        """Validate numerical controls before performing any physical integration.

        Raises
        ------
        ValueError
            If a method name is empty, a tolerance is nonpositive, or a table
            dimension/refinement count has an invalid integer value.
        """
        if not isinstance(self.method, str) or not self.method:
            raise ValueError("method must be a nonempty ODE method name.")
        for name in ("rtol", "atol"):
            value = _finite(getattr(self, name), name)
            if value.ndim or value <= 0:
                raise ValueError(f"{name} must be a positive scalar.")
            object.__setattr__(self, name, float(value))
        for name in ("n_mass", "n_redshift", "max_refinements"):
            value = getattr(self, name)
            lower = 0 if name == "max_refinements" else 2
            if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or value < lower:
                raise ValueError(f"{name} must be an integer >= {lower}.")
            object.__setattr__(self, name, int(value))

    def state_key(self):
        """Expose every solver control affecting a precomputed mass response.

        Returns
        -------
        tuple
            Method, local tolerances, initial dimensions and refinement limit.
        """
        return (
            self.method,
            self.rtol,
            self.atol,
            self.n_mass,
            self.n_redshift,
            self.max_refinements,
        )

    @property
    def identifier(self):
        """Identify the numerical representation independently of physical laws.

        Returns
        -------
        str
            Characteristic solver name and hash of numerical controls.
        """
        return "characteristic:" + dependency_key(self)

    def log_retention(self, mass, z_acc, z, *, mass_loss, host_history, cosmology):
        """Integrate incoming nodes directly to a common snapshot redshift.

        Parameters
        ----------
        mass : array_like
            Positive incoming halo mass in Msun.
        z_acc : array_like
            Incoming redshift, broadcastable with mass and at least ``z``.
        z : float
            Nonnegative target redshift.
        mass_loss : callable
            ``mass_loss(current_mass, redshift, host_mass, cosmology)`` returns
            nonnegative ``d ln(m)/dz``, independent of source abundance.
        host_history : HostMassHistory
            Host mass in Msun at any required integration redshift.
        cosmology : object
            Fixed cosmology forwarded to the physical mass law.

        Returns
        -------
        numpy.ndarray
            ``ln(m(z)/m_acc)`` with the broadcast incoming-node shape.

        Raises
        ------
        ValueError
            If the input epochs are reversed or a mass-law evaluation is
            nonfinite, negative, or has an incompatible shape.
        """
        z = _scalar_redshift(z)
        mass, acc = np.broadcast_arrays(
            _finite(mass, "incoming mass"), _finite(z_acc, "accretion redshift")
        )
        if np.any(mass <= 0) or np.any(acc < z):
            raise ValueError("direct evolution requires mass>0 and z_acc>=z.")
        result = np.zeros(mass.shape, dtype=float)
        for start in np.unique(acc):
            selected = acc == start
            if start == z:
                continue
            incoming = mass[selected]

            def rhs(redshift, log_fraction):
                """Evaluate the chosen physical law along independent mass characteristics.

                Parameters
                ----------
                redshift : float
                    Current dimensionless integration coordinate.
                log_fraction : numpy.ndarray
                    Logarithmic retained mass for nodes sharing an incoming epoch.

                Returns
                -------
                numpy.ndarray
                    Nonnegative logarithmic mass derivative per redshift.
                """
                current = incoming * np.exp(log_fraction)
                if np.any(~np.isfinite(current)) or np.any(current <= 0):
                    raise ValueError(
                        "mass evolution exceeded the positive representable mass range."
                    )
                rate = _finite(
                    mass_loss(current, redshift, host_history(redshift), cosmology),
                    "mass-loss rate",
                )
                try:
                    rate = np.broadcast_to(rate, incoming.shape)
                except ValueError as error:
                    raise ValueError(
                        "mass-loss rate must align with independent halo masses."
                    ) from error
                if np.any(rate < 0):
                    raise ValueError("mass-loss rate dln(m)/dz must be nonnegative.")
                return rate

            history = solve_evolution(
                rhs,
                np.zeros(incoming.shape),
                [float(start), z],
                method=self.method,
                rtol=self.rtol,
                atol=self.atol,
            )
            result[selected] = history[-1]
        if np.any(result > 16 * np.finfo(float).eps):
            raise ValueError("the mass-loss integration produced mass gain.")
        return np.minimum(result, 0.0)

    def compile(self, *, mass_loss, host_history, cosmology, domain, accuracy):
        """Precompute mass responses and assess interpolation on withheld points.

        Parameters
        ----------
        mass_loss : callable
            Physical log-mass law with ``state_key()`` covering its parameters.
        host_history : HostMassHistory
            Immutable host history, fixed for all reuse of the compiled object.
        cosmology : object
            Fixed cosmology with a stable physical identity.
        domain : EvolutionDomain
            Incoming mass/redshift range and finite output-epoch set.
        accuracy : AccuracyTarget
            Mixed absolute and relative comparison target for retained mass
            fraction. Absolute tolerance is dimensionless.

        Returns
        -------
        _CompiledCharacteristics
            Reusable interpolation tables and an empirical comparison report.

        Raises
        ------
        ValueError
            If the requested range exceeds the host coverage or the law omits
            a dependency key.
        RuntimeError
            If refinement exhausts its budget before the sampled target passes.

        Notes
        -----
        Interpolation uses log retention; independent direct integration at
        cell centers and edge midpoints compares retained mass fractions.
        A passing report describes those finite checks and is not a rigorous
        error bound throughout the domain or a physical-model calibration.
        """
        if not isinstance(domain, EvolutionDomain) or not isinstance(accuracy, AccuracyTarget):
            raise TypeError("compile requires EvolutionDomain and AccuracyTarget instances.")
        if not callable(getattr(mass_loss, "state_key", None)):
            raise ValueError(
                "compiled mass laws must expose state_key() for every physical dependency."
            )
        host_history(np.array([min(domain.target_redshifts), domain.accretion_redshift[1]]))
        keys = _response_keys(mass_loss, host_history, cosmology, self)
        tables = {}
        maximum, samples = 0.0, 0
        for target in domain.target_redshifts:
            n_mass, n_z = self.n_mass, self.n_redshift
            lower = max(target, domain.accretion_redshift[0])
            for refinement in range(self.max_refinements + 1):
                log_mass = np.linspace(np.log(domain.mass[0]), np.log(domain.mass[1]), n_mass)
                epochs = (
                    np.linspace(lower, domain.accretion_redshift[1], n_z)
                    if lower < domain.accretion_redshift[1]
                    else np.array([lower])
                )
                masses, acc = np.meshgrid(np.exp(log_mass), epochs, indexing="ij")
                values = self.log_retention(
                    masses,
                    acc,
                    target,
                    mass_loss=mass_loss,
                    host_history=host_history,
                    cosmology=cosmology,
                )
                table = _RetentionTable(log_mass, epochs, values)
                mass_mid = (log_mass[:-1] + log_mass[1:]) / 2
                z_mid = (epochs[:-1] + epochs[1:]) / 2 if len(epochs) > 1 else epochs
                # Cell centers plus both edge-midpoint families check mass and
                # epoch interpolation separately as well as jointly.
                coordinates = []
                for mx, zx in ((mass_mid, z_mid), (log_mass, z_mid), (mass_mid, epochs)):
                    mm, zz = np.meshgrid(mx, zx, indexing="ij")
                    coordinates.append(np.column_stack((mm.ravel(), zz.ravel())))
                check = np.unique(np.concatenate(coordinates), axis=0)
                direct = self.log_retention(
                    np.exp(check[:, 0]),
                    check[:, 1],
                    target,
                    mass_loss=mass_loss,
                    host_history=host_history,
                    cosmology=cosmology,
                )
                estimate = table(np.exp(check[:, 0]), check[:, 1])
                scaled = accuracy.scaled_error(np.exp(estimate), np.exp(direct))
                error = float(np.max(scaled, initial=0.0))
                if np.all(accuracy.accepts(np.exp(estimate), np.exp(direct))):
                    tables[target] = table
                    maximum = max(maximum, error)
                    samples += len(check)
                    break
                n_mass, n_z = 2 * n_mass - 1, 2 * n_z - 1
            else:
                raise RuntimeError(
                    f"evolution compilation exceeded the refinement budget at z={target}: "
                    f"maximum sampled scaled error={error:.6g}. Increase solver resolution "
                    "or max_refinements, or choose a supported accuracy target."
                )
        report = AccuracyReport(
            target=accuracy,
            max_scaled_error=maximum,
            sample_count=samples,
            method="direct ODE comparison at cell centers and edge midpoints",
        )
        if keys != _response_keys(mass_loss, host_history, cosmology, self):
            raise ValueError("physical or numerical dependencies changed during compilation.")
        return _CompiledCharacteristics(domain, MappingProxyType(tables), report, keys)


@dataclass(frozen=True, slots=True)
class _RetentionTable:
    """Store one output epoch's log-retention response without source weights.

    Parameters
    ----------
    log_mass, redshift : numpy.ndarray
        Increasing log-Msun and incoming-redshift coordinates.
    values : numpy.ndarray
        Logarithmic retained fraction with shape ``(n_mass, n_redshift)``.

    Notes
    -----
    Linear interpolation is a convex combination of nonpositive log-retention
    values. Coverage checks in the compiled response prevent extrapolation.
    """

    log_mass: np.ndarray
    redshift: np.ndarray
    values: np.ndarray
    _interpolator: Any = field(init=False, repr=False)

    def __post_init__(self):
        """Own readonly response arrays and construct a bounded interpolator.

        Notes
        -----
        Copying the arrays isolates the numerical response from caller edits.
        """
        for name in ("log_mass", "redshift", "values"):
            value = np.array(getattr(self, name), dtype=float, copy=True)
            value.setflags(write=False)
            object.__setattr__(self, name, value)
        interpolator = RegularGridInterpolator(
            (self.log_mass, self.redshift), self.values, bounds_error=True
        )
        object.__setattr__(self, "_interpolator", interpolator)

    def __call__(self, mass, redshift):
        """Evaluate a bounded response on broadcast incoming coordinates.

        Parameters
        ----------
        mass : array_like
            Incoming mass in Msun inside the precomputed range.
        redshift : array_like
            Incoming redshift inside the precomputed range.

        Returns
        -------
        numpy.ndarray
            Interpolated log retained mass fraction.
        """
        mass, redshift = np.broadcast_arrays(mass, redshift)
        points = np.column_stack((np.log(mass).ravel(), redshift.ravel()))
        return self._interpolator(points).reshape(mass.shape)


def _response_keys(mass_loss, host_history, cosmology, solver):
    """Identify every dependency of a source-independent mass response.

    Parameters
    ----------
    mass_loss, host_history, cosmology, solver : object
        Physical and numerical objects with stable dependency identities.

    Returns
    -------
    tuple[str, ...]
        Content identities compared before each compiled evaluation.
    """
    return tuple(dependency_key(item) for item in (mass_loss, host_history, cosmology, solver))


@dataclass(frozen=True, slots=True)
class _CompiledCharacteristics:
    """Bind a set of bounded mass-response tables to their physical conditions.

    Parameters
    ----------
    domain : EvolutionDomain
        Incoming coverage and finite target-redshift set.
    tables : Mapping[float, _RetentionTable]
        Source-independent response at each declared output epoch.
    report : AccuracyReport
        Empirical accuracy assessment relative to direct integration.
    keys : tuple[str, ...]
        Mass-law, host, cosmology and numerical dependency identities.
    """

    domain: EvolutionDomain
    tables: Mapping[float, _RetentionTable]
    report: AccuracyReport
    keys: tuple[str, ...]

    def log_retention(self, mass, z_acc, z, *, mass_loss, host_history, cosmology, solver):
        """Reuse a response only for its fixed conditions and declared coverage.

        Parameters
        ----------
        mass, z_acc : array_like
            Incoming mass in Msun and nonnegative redshift.
        z : float
            One of the precomputed output redshifts.
        mass_loss, host_history, cosmology, solver : object
            Current model dependencies, checked against the compilation keys.

        Returns
        -------
        numpy.ndarray
            Logarithmic retained mass fraction, preserving input shape.

        Raises
        ------
        ValueError
            If a dependency changed, a target epoch is absent, or an incoming
            coordinate lies outside the declared domain.
        """
        if self.keys != _response_keys(mass_loss, host_history, cosmology, solver):
            raise ValueError(
                "compiled evolution conditions changed; compile for the current model and host."
            )
        if z not in self.tables:
            raise ValueError(f"target redshift {z} is outside the compiled output epochs.")
        mass, z_acc = np.broadcast_arrays(mass, z_acc)
        if (
            np.any(mass < self.domain.mass[0])
            or np.any(mass > self.domain.mass[1])
            or np.any(z_acc < self.domain.accretion_redshift[0])
            or np.any(z_acc > self.domain.accretion_redshift[1])
        ):
            raise ValueError("incoming nodes lie outside the compiled evolution domain.")
        return self.tables[z](mass, z_acc)


def _physical_fields(values, shape, stage):
    """Validate aligned structural output before assembling a population.

    Parameters
    ----------
    values : Mapping[str, array_like]
        Model-owned finite physical fields.
    shape : tuple[int, ...]
        Incoming population axis.
    stage : str
        Scientific stage named in an invalid-output error.

    Returns
    -------
    dict[str, numpy.ndarray]
        Validated structural arrays preserving exact node alignment.
    """
    if not isinstance(values, Mapping):
        raise TypeError(f"{stage} must return a mapping of physical fields.")
    result = {}
    reserved = {"m_bound", "m_acc", "z_acc", "c_acc", "alive"}
    for name, values in values.items():
        if not isinstance(name, str) or not name or name in reserved or name.startswith("weight_"):
            raise ValueError(f"{stage} supplied an invalid or reserved field name: {name!r}.")
        array = _finite(values, f"{stage}.{name}")
        if array.shape != shape:
            raise ValueError(f"{stage}.{name} must have shape {shape}.")
        result[name] = array
    return result


@dataclass(frozen=True, slots=True)
class SubhaloEvolutionModel:
    """Apply a fixed physical model and solver to many accretion distributions.

    Parameters
    ----------
    cosmology : Cosmology
        Fixed cosmology with canonical Msun/Mpc/km/s/Gyr units.
    mass_loss : callable
        ``(mass, z, host_mass, cosmology) -> dln(m)/dz``. This solver's law
        is independent of concentration and of the incoming count measure.
    initial_structure : callable
        ``(mass, z_acc, concentration, cosmology) -> mapping`` of incoming
        structural arrays. An explicit ``NFWInitialStructure()`` is available.
    profile_evolution : callable
        ``(initial_fields, retained_mass_fraction) -> mapping`` of evolved
        structural arrays. This reduced interface describes endpoint tracks.
    concentration : callable, optional
        ``(mass, z_acc, cosmology) -> concentration``. Supply this or incoming
        history concentration values; concentration scatter belongs in source
        quadrature and its weights exactly once.
    disruption : callable, optional
        ``(mass, incoming_mass, initial_fields, evolved_fields) -> bool mask``.
        Omission retains all evolved nodes.
    solver : CharacteristicSolver or compatible object, optional
        Numerical method and controls, fixed at construction. Providers expose
        ``log_retention()``, ``compile()``, and a stable ``state_key()`` or
        ``identifier``. Population provenance retains a supplied identifier or
        uses the dependency key derived from the declared state.

    Notes
    -----
    ``evolve(history, z=...)`` evaluates the model directly. ``compile``
    returns a new instance with precomputed host-conditioned mass response;
    the original model remains directly usable. Both instances have the same
    evaluation API. Sources differing in abundance or in incoming coordinates
    within the domain reuse the response. Orbital evolution, coupled subhalo
    feedback and path-dependent SIDM structure require additional solvers and
    structural state beyond this mass-only implementation.
    """

    cosmology: Any
    mass_loss: Any
    initial_structure: Any
    profile_evolution: Any
    concentration: Any = None
    disruption: Any = None
    solver: CharacteristicSolver = field(default_factory=CharacteristicSolver)
    _compiled: _CompiledCharacteristics | None = field(
        default=None, init=False, repr=False, compare=False
    )

    def __post_init__(self):
        """Check that all selected physics can be evaluated by this solver.

        Raises
        ------
        TypeError
            If a physical component is not callable or a solver lacks the
            direct and compilation interfaces, or a component omits a stable
            ``identifier`` or ``state_key()`` for calculation provenance.
        """
        for name in ("mass_loss", "initial_structure", "profile_evolution"):
            if not callable(getattr(self, name)):
                raise TypeError(f"{name} must be a callable physical prescription.")
        for name in ("concentration", "disruption"):
            value = getattr(self, name)
            if value is not None and not callable(value):
                raise TypeError(f"{name} must be a callable physical prescription or None.")
        for name in ("log_retention", "compile"):
            if not callable(getattr(self.solver, name, None)):
                raise TypeError(f"solver must provide {name}().")
        # Every selected provider must declare a reproducible scientific
        # identity, even for direct calculations recorded in a catalogue.
        for name in (
            "cosmology",
            "mass_loss",
            "initial_structure",
            "profile_evolution",
            "concentration",
            "disruption",
            "solver",
        ):
            value = getattr(self, name)
            if value is not None:
                dependency_key(value)

    def state_key(self):
        """Describe the fixed physical composition, independently of its solver.

        Returns
        -------
        dict[str, str or None]
            Content identities of the cosmology and physical prescriptions.
            The numerical solver and compiled coverage have separate provenance.
        """
        return {
            name: (None if getattr(self, name) is None else dependency_key(getattr(self, name)))
            for name in (
                "cosmology",
                "mass_loss",
                "initial_structure",
                "profile_evolution",
                "concentration",
                "disruption",
            )
        }

    @property
    def identifier(self):
        """Identify the physical evolution model separately from numerical work.

        Returns
        -------
        str
            Composition identity, unchanged by compilation or source reweighting.
        """
        return "subhalo-evolution:" + dependency_key(self)

    @property
    def compiled(self):
        """Indicate whether this instance owns precomputed numerical work.

        Returns
        -------
        bool
            True after a successful explicit compilation.
        """
        return self._compiled is not None

    @property
    def accuracy_report(self):
        """Expose the empirical comparison for the compiled mass response.

        Returns
        -------
        AccuracyReport or None
            Finite sampled validation results, or None for direct execution.
        """
        return None if self._compiled is None else self._compiled.report

    @property
    def domain(self):
        """Expose the incoming coverage and output epochs of compiled work.

        Returns
        -------
        EvolutionDomain or None
            Declared precomputation coverage, or None for direct execution.
        """
        return None if self._compiled is None else self._compiled.domain

    def _check_host(self, host_history):
        """Verify that incoming masses and the evolution cosmology agree.

        Parameters
        ----------
        host_history : HostMassHistory
            Host attached to the source or selected at compilation time.

        Raises
        ------
        ValueError
            If the host uses a different cosmology or mass convention.
        """
        if host_history.cosmology_identifier != self.cosmology.identifier:
            raise ValueError("host history and evolution model must use the same cosmology.")
        if host_history.mass_definition != "200c":
            raise ValueError(
                "the current evolution interface requires explicit 200c incoming and host masses."
            )

    def compile(self, *, domain, accuracy=None, host_history):
        """Prepare a new reusable model for a fixed host and numerical domain.

        Parameters
        ----------
        domain : EvolutionDomain
            Incoming coverage and the desired output epochs.
        accuracy : AccuracyTarget, optional
            Desired comparison accuracy of retained mass fraction; defaults
            to ``AccuracyTarget()``. This is not a proof of global accuracy.
        host_history : HostMassHistory
            Fixed host evolution, independent of incoming subhalo abundance.

        Returns
        -------
        SubhaloEvolutionModel
            New compiled instance; this instance remains unchanged.
        """
        self._check_host(host_history)
        accuracy = AccuracyTarget() if accuracy is None else accuracy
        compiled = self.solver.compile(
            mass_loss=self.mass_loss,
            host_history=host_history,
            cosmology=self.cosmology,
            domain=domain,
            accuracy=accuracy,
        )
        result = replace(self)
        object.__setattr__(result, "_compiled", compiled)
        return result

    def evolve(self, accretion_history, *, z):
        """Transport the accumulated incoming number measure to one epoch.

        Parameters
        ----------
        accretion_history : SubhaloAccretionHistory
            Incoming ``M200c`` nodes in Msun, redshifts, expected counts,
            optional concentration quadrature, and the host mass history.
        z : float
            Nonnegative snapshot redshift. Only nodes with ``z_acc >= z``
            have joined the host by this epoch and enter the result.

        Returns
        -------
        SubhaloPopulation
            Expected-count measure over evolved properties. Disrupted rows
            remain represented with zero final count weight.

        Raises
        ------
        ValueError
            If cosmologies, host conditions, concentration ownership or
            compiled coverage are incompatible.
        """
        from itamae.population import SubhaloPopulation

        z = _scalar_redshift(z)
        host = accretion_history.host_history
        self._check_host(host)
        host(z)
        selected = accretion_history.redshift >= z
        mass = accretion_history.mass[selected]
        epochs = accretion_history.redshift[selected]
        weights = accretion_history.weights[selected]
        incoming_concentration = accretion_history.concentration
        if incoming_concentration is not None:
            if self.concentration is not None:
                raise ValueError("assign concentration either in the source or in the model, once.")
            concentration = incoming_concentration[selected]
        elif self.concentration is not None:
            concentration = _finite(
                self.concentration(mass, epochs, self.cosmology), "concentration"
            )
            concentration = np.broadcast_to(concentration, mass.shape)
        else:
            raise ValueError("supply concentration values in the history or a concentration model.")
        if np.any(concentration <= 0):
            raise ValueError("incoming concentrations must be positive.")
        if self._compiled is None:
            retained = self.solver.log_retention(
                mass,
                epochs,
                z,
                mass_loss=self.mass_loss,
                host_history=host,
                cosmology=self.cosmology,
            )
        else:
            retained = self._compiled.log_retention(
                mass,
                epochs,
                z,
                mass_loss=self.mass_loss,
                host_history=host,
                cosmology=self.cosmology,
                solver=self.solver,
            )
        fraction = np.exp(retained)
        bound_mass = mass * fraction
        if np.any(~np.isfinite(bound_mass)) or np.any(bound_mass <= 0):
            raise ValueError("evolved bound mass lies outside the positive representable range.")
        initial = _physical_fields(
            self.initial_structure(mass, epochs, concentration, self.cosmology),
            mass.shape,
            "initial structure",
        )
        evolved = _physical_fields(
            self.profile_evolution(initial, fraction), mass.shape, "profile evolution"
        )
        if self.disruption is None:
            alive = np.ones(mass.shape, dtype=bool)
        else:
            alive = np.asarray(self.disruption(bound_mass, mass, initial, evolved))
            if alive.shape != mass.shape or alive.dtype.kind != "b":
                raise ValueError("disruption must return a boolean mask aligned with source nodes.")
        columns = {
            "m_acc": mass,
            "z_acc": epochs,
            "c_acc": concentration,
            "m_bound": bound_mass,
            "alive": alive,
            **evolved,
        }
        metadata = {
            "model_identifier": self.identifier,
            "backend_identifier": self.cosmology.identifier,
            "evolution": self.state_key(),
            "cosmology_identifier": self.cosmology.identifier,
            "host_identifier": host.identifier,
            "source_identifier": accretion_history.identifier,
            "solver_identifier": getattr(self.solver, "identifier", None)
            or dependency_key(self.solver),
            "compiled": self.compiled,
            "mass_definition_at_accretion": "200c",
        }
        if self._compiled is not None:
            metadata["accuracy_report"] = self._compiled.report.as_dict()
            metadata["compiled_domain"] = {
                "mass": list(self.domain.mass),
                "accretion_redshift": list(self.domain.accretion_redshift),
                "target_redshifts": list(self.domain.target_redshifts),
            }
            metadata["compiled_grid_shapes"] = {
                format(epoch, ".17g"): list(table.values.shape)
                for epoch, table in self._compiled.tables.items()
            }
        return SubhaloPopulation(
            columns,
            {"weight_base": weights, "weight_survival": alive},
            redshift=z,
            metadata=metadata,
        )
