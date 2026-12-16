"""Explicit minimal assembly realizations of a weighted accretion measure."""

from __future__ import annotations

from dataclasses import dataclass
from hashlib import sha256
import json
import math
from typing import Any

import numpy as np

from itamae.accretion import SubhaloAccretionHistory

from .core import MergerTree


def _state_numeric(value: Any) -> Any:
    """Encode all bits of a NumPy RNG state for reproducible event sampling.

    Parameters
    ----------
    value : object
        NumPy array or scalar encountered by the JSON encoder.

    Returns
    -------
    object
        A corresponding JSON list or exact Python scalar.

    Raises
    ------
    TypeError
        If a random generator exposes unsupported state objects.
    """
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(f"Unsupported random-state value: {type(value).__name__}.")


def _realized_counts(
    history: SubhaloAccretionHistory, sampling: str, rng: Any, max_nodes: int
) -> tuple[np.ndarray, dict[str, Any]]:
    """Realize source multiplicities under an explicitly selected count model.

    Parameters
    ----------
    history : SubhaloAccretionHistory
        Weighted incoming number measure with nonnegative finite weights.
    sampling : {"counts", "poisson"}
        Interpret integral weights as exact counts, or sample independent
        Poisson multiplicities with those means.
    rng : int, numpy.random.Generator or None
        Required random source for Poisson sampling; None for exact counts.
    max_nodes : int
        Hard upper bound on graph nodes, including the supplied host grid.

    Returns
    -------
    counts : numpy.ndarray, shape (n_source,)
        Nonnegative exact int64 event multiplicities.
    provenance : dict
        Sampling prescription and, for Poisson draws, the complete initial
        random state and NumPy version.

    Raises
    ------
    ValueError
        If counts are fractional, the RNG is supplied in deterministic mode,
        or Poisson means exceed NumPy's representable count range.
    TypeError
        If Poisson mode lacks an explicit integer seed or Generator.
    RuntimeError
        If one realized draw exceeds the declared node budget.

    Notes
    -----
    Each Poisson cohort is sampled once. A failed mass or node budget is a
    failed realization, with no retry, truncation or renormalization. Thus
    accepting only successful strict-budget draws would condition the ensemble;
    the caller must choose an appropriate joint model when that matters.
    """
    provenance: dict[str, Any] = {"sampling": sampling, "numpy_version": np.__version__}
    if sampling == "counts":
        if rng is not None:
            raise ValueError("rng is used by sampling='poisson'; exact counts require rng=None.")
        if np.any(history.weights != np.floor(history.weights)):
            raise ValueError(
                "sampling='counts' requires exactly integer weights, without rounding."
            )
        values = [int(weight) for weight in history.weights]
    else:
        if isinstance(rng, (bool, np.bool_)) or not isinstance(
            rng, (int, np.integer, np.random.Generator)
        ):
            raise TypeError("Poisson sampling requires an explicit integer seed or Generator.")
        generator = np.random.default_rng(rng)
        state_json = json.dumps(
            generator.bit_generator.state, default=_state_numeric, sort_keys=True
        )
        provenance["rng_initial_state"] = json.loads(state_json)
        provenance["rng_state_sha256"] = sha256(state_json.encode()).hexdigest()
        try:
            values = [int(value) for value in generator.poisson(history.weights)]
        except ValueError as exc:
            raise ValueError(
                "Poisson means exceed the supported finite integer count range."
            ) from exc
    if sum(values) + len(history.host_history.mass) > max_nodes:
        raise RuntimeError("Accretion-tree max_nodes budget exceeded by the realized counts.")
    return np.asarray(values, dtype=np.int64), provenance


def _untracked_changes(
    host_mass: np.ndarray,
    event_mass: np.ndarray,
    event_parent: np.ndarray,
    redshift: np.ndarray,
    mode: str,
) -> np.ndarray:
    """Close each supplied host interval with a signed untracked mass change.

    Parameters
    ----------
    host_mass : numpy.ndarray, shape (n_host,)
        Positive host masses in Msun, ordered from late to early epochs.
    event_mass : numpy.ndarray, shape (n_events,)
        Realized incoming event masses in Msun.
    event_parent : numpy.ndarray, shape (n_events,)
        Index of the immediately later host receiving each event leaf.
    redshift : numpy.ndarray, shape (n_host,)
        Increasing redshifts of the complete host grid.
    mode : {"strict", "record_exchange"}
        Require nonnegative changes to roundoff, or retain signed residuals.

    Returns
    -------
    numpy.ndarray, shape (n_host,)
        M_desc - M_main_progenitor - sum(M_incoming), in Msun. The earliest
        boundary node has zero because its earlier history is unspecified.

    Raises
    ------
    ValueError
        If arithmetic overflows or strict mode encounters a negative residual
        beyond 64 float64 eps times the local sum of positive mass terms.

    Notes
    -----
    The tolerance accounts only for floating-point representation/interpolation
    and summation; it is not an adjustable physical mass allowance. Residuals
    within it remain signed. Halo mass definitions can include pseudo-evolution,
    overlapping boundaries and stripping, so an algebraically closed budget
    alone is not a proof of physical mass conservation.
    """
    incoming: dict[int, list[float]] = {}
    for parent, mass in zip(event_parent, event_mass, strict=True):
        incoming.setdefault(int(parent), []).append(float(mass))
    residual = np.zeros(host_mass.shape, dtype=float)
    rounding = 64 * np.finfo(np.float64).eps
    for parent in range(len(host_mass) - 1):
        descendant = float(host_mass[parent])
        progenitor = float(host_mass[parent + 1])
        try:
            total = math.fsum(incoming.get(parent, ()))
            change = math.fsum((descendant, -progenitor, -total))
        except OverflowError as exc:
            raise ValueError("The accretion-tree mass budget must remain finite.") from exc
        if not math.isfinite(change):
            raise ValueError("The accretion-tree mass budget must remain finite.")
        tolerance = rounding * descendant + rounding * progenitor + rounding * total
        if mode == "strict" and change < -tolerance:
            raise ValueError(
                f"Strict mass budget fails for host interval z={redshift[parent]:.16g} "
                f"to {redshift[parent + 1]:.16g}: untracked change {change:.16g} Msun. "
                "Use consistent source/host masses or explicitly select mass_budget='record_exchange'."
            )
        residual[parent] = change
    return residual


@dataclass(frozen=True, slots=True, kw_only=True)
class AccretionTreeGenerator:
    """Construct a declared minimal assembly tree from incoming subhalo counts.

    Parameters
    ----------
    sampling : {"counts", "poisson"}
        Required interpretation of the history's weights. Counts mode requires
        exact nonnegative integers. Poisson mode independently samples each
        cohort with its weight as the expected count.
    mass_budget : {"strict", "record_exchange"}, optional
        Strict mode requires nonnegative untracked host mass changes to
        numerical roundoff. Record_exchange retains all finite signed changes
        as net unresolved, stripping or mass-definition contributions.
    max_nodes : int, optional
        Hard limit on host nodes plus realized event leaves, default 100000.

    Notes
    -----
    A weighted accretion history carries a one-point incoming measure, rather
    than joint merger genealogy. This generator makes the missing construction
    choices explicit: every realized event is a leaf at its supplied redshift;
    its descendant is the immediately later node of the supplied host trajectory.
    Host output epochs are the union of the original host grid and realized
    event epochs. Each host predecessor is explicitly marked main_progenitor.

    Incoming pre-accretion ancestry and surviving post-infall subhalo tracks
    remain unspecified. The result is therefore a minimal assembly realization,
    with a declared branch-merger event convention. It does not recover an
    original simulation tree or a unique hierarchical joint distribution.
    """

    sampling: str
    mass_budget: str = "strict"
    max_nodes: int = 100_000

    def __post_init__(self) -> None:
        """Require explicit probability interpretation and a finite graph budget.

        Raises
        ------
        ValueError
            If sampling/mass_budget is unknown or max_nodes is outside the
            positive signed-int64 integer range.
        """
        if self.sampling not in ("counts", "poisson"):
            raise ValueError("sampling must explicitly select 'counts' or 'poisson'.")
        if self.mass_budget not in ("strict", "record_exchange"):
            raise ValueError("mass_budget must select 'strict' or 'record_exchange'.")
        if (
            isinstance(self.max_nodes, (bool, np.bool_))
            or not isinstance(self.max_nodes, (int, np.integer))
            or not 1 <= self.max_nodes <= np.iinfo(np.int64).max
        ):
            raise ValueError("max_nodes must be a positive integer within signed int64 range.")
        object.__setattr__(self, "max_nodes", int(self.max_nodes))

    def generate(self, history: SubhaloAccretionHistory, *, rng: Any = None) -> MergerTree:
        """Attach realized incoming leaves to an explicit supplied host main branch.

        Parameters
        ----------
        history : SubhaloAccretionHistory
            Incoming masses in Msun, nonnegative redshifts and count weights,
            with a fixed HostMassHistory and optional source concentrations.
        rng : int or numpy.random.Generator, optional
            Required for Poisson sampling. Omit in deterministic counts mode.
            Passing a Generator advances it by exactly one cohort-count draw.

        Returns
        -------
        MergerTree
            Host nodes plus individual event leaves. source_event_index maps
            event rows to source cohorts and uses -1 for hosts. host_main_branch
            distinguishes the imposed host. untracked_mass_change records the
            signed parent residual. boundary flags every incoming leaf and the
            earliest host, whose earlier ancestry was not supplied. Optional
            source_concentration retains event concentrations and NaN for hosts.

        Raises
        ------
        TypeError
            If history has the wrong type, its descriptive metadata cannot be
            represented by a MergerTree, or Poisson mode lacks an explicit RNG.
        ValueError
            If counts are fractional, an active cohort lies at the latest host
            epoch, epochs collapse to the same floating-point scale factor, or
            the chosen strict mass budget is incompatible with the input.
        RuntimeError
            If realized counts or the combined epoch grid exceed max_nodes.

        Notes
        -----
        Positive expected counts at the latest host epoch are rejected before
        drawing, because no later host exists for their descendant. Introducing
        an artificial time shift or accepting only a zero Poisson draw would
        change the specified source model. The source's original host grid and
        identity remain in metadata. Densifying that log-mass interpolation
        gives the same physical trajectory to roundoff, with a different grid
        identity whenever new event epochs are inserted.

        To extract the realized incoming measure, use the tree's
        subhalo_accretion_history with definition='branch_merger',
        selection='main_progenitor', event_epoch='progenitor', and explicitly
        select concentration_column='source_concentration' when present.
        The resulting unit-weight event rows represent the same realized
        measure; source cohorts with repeated counts expand into several rows.
        """
        if not isinstance(history, SubhaloAccretionHistory):
            raise TypeError("history must be a SubhaloAccretionHistory.")
        host = history.host_history
        if np.any((history.weights > 0) & (history.redshift == host.redshift[0])):
            raise ValueError(
                "Positive-weight events at the latest host epoch require a later descendant; "
                "supply a host history extending to a lower redshift."
            )
        counts, sampling_provenance = _realized_counts(history, self.sampling, rng, self.max_nodes)
        active = counts > 0
        redshift = np.union1d(host.redshift, history.redshift[active])
        event_count = sum(int(count) for count in counts)
        host_count = len(redshift)
        if host_count + event_count > self.max_nodes:
            raise RuntimeError(
                "Accretion-tree max_nodes budget exceeded by the combined epoch grid."
            )
        scale = 1 / (1 + redshift)
        if np.any(np.diff(scale) >= 0):
            raise ValueError(
                "Distinct event epochs must remain distinct as float64 scale_factor values."
            )
        host_mass = np.asarray(host(redshift), dtype=float)
        host_mass[np.searchsorted(redshift, host.redshift)] = host.mass
        event_indices = np.repeat(np.arange(len(counts), dtype=np.int64), counts)
        event_mass = history.mass[event_indices]
        event_grid = np.searchsorted(redshift, history.redshift[event_indices])
        event_parent = event_grid - 1
        changes = _untracked_changes(
            host_mass, event_mass, event_parent, redshift, self.mass_budget
        )
        host_ids = np.arange(host_count, dtype=np.int64)
        columns = {
            "halo_id": np.arange(host_count + event_count, dtype=np.int64),
            "descendant_id": np.concatenate((host_ids - 1, event_parent)),
            "scale_factor": np.concatenate((scale, scale[event_grid])),
            "mass": np.concatenate((host_mass, event_mass)),
            "main_progenitor": np.concatenate((host_ids > 0, np.zeros(event_count, dtype=bool))),
            "host_main_branch": np.concatenate(
                (np.ones(host_count, dtype=bool), np.zeros(event_count, dtype=bool))
            ),
            "source_event_index": np.concatenate(
                (np.full(host_count, -1, dtype=np.int64), event_indices)
            ),
            "snapshot_index": np.concatenate((host_ids, event_grid)),
            "boundary": np.concatenate(
                (host_ids == host_count - 1, np.ones(event_count, dtype=bool))
            ),
            "untracked_mass_change": np.concatenate((changes, np.zeros(event_count))),
        }
        if history.concentration is not None:
            columns["source_concentration"] = np.concatenate(
                (np.full(host_count, np.nan), history.concentration[event_indices])
            )
        metadata = {
            "generator": "minimal-accretion-assembly:v1",
            "source_history_identifier": history.identifier,
            "source_host_identifier": host.identifier,
            "source_history_metadata": dict(history.metadata),
            "source_weights": history.weights,
            "source_weight_interpretation": "exact counts"
            if self.sampling == "counts"
            else "independent Poisson means",
            "realized_cohort_counts": counts,
            "original_host_redshifts": host.redshift,
            "original_host_masses": host.mass,
            "host_interpolation": "linear log(mass) in redshift",
            "event_attachment": "source-epoch leaf to immediately later host node",
            "event_definition": "branch_merger",
            "event_epoch": "progenitor",
            "main_progenitor_policy": "supplied host history",
            "pre_accretion_ancestry": "unprovided",
            "post_infall_tracks": "unprovided",
            "mass_budget": self.mass_budget,
            "mass_budget_roundoff_factor": 64,
            "untracked_mass_change_interpretation": "signed net unresolved mass, stripping or halo-definition change",
            "column_units": {
                "mass": "Msun",
                "untracked_mass_change": "Msun",
                "source_concentration": "dimensionless",
            },
            **sampling_provenance,
        }
        return MergerTree(
            columns,
            mass_definition=host.mass_definition,
            cosmology_identifier=host.cosmology_identifier,
            metadata=metadata,
        )
