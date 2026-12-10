"""Immutable halo genealogies with distinct temporal and host-containment links."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from hashlib import sha256
import json
from os import PathLike
from types import MappingProxyType
from typing import Any, Self, cast

import numpy as np

from itamae.accretion import HostMassHistory, SubhaloAccretionHistory


def _immutable_column(value: Any, name: str) -> np.ndarray:
    """Copy an aligned halo property without losing integer catalogue identifiers.

    Parameters
    ----------
    value : array_like, shape (n,)
        One-dimensional numerical, Boolean or fixed-width string values.
    name : str
        Column name used to diagnose unsupported catalogue representations.

    Returns
    -------
    numpy.ndarray
        Copied array whose immutable byte buffer prevents write-enabling.

    Raises
    ------
    ValueError
        If the property is multidimensional or has an object/unsupported dtype.

    Notes
    -----
    Unknown source columns retain their dtype and any missing-value markers.
    Physical validity is checked separately for canonical coordinates.
    """
    array = np.asarray(value)
    if array.ndim != 1 or array.dtype.kind not in "biufSU":
        raise ValueError(f"{name} must be a one-dimensional numerical or string column.")
    return np.frombuffer(array.tobytes(), dtype=array.dtype)


def _identifier_column(value: Any, name: str, *, sentinel: bool) -> np.ndarray:
    """Preserve exact signed 64-bit halo links, including the absent-link sentinel.

    Parameters
    ----------
    value : array_like, shape (n,)
        Integer identifiers; floating-point inputs are rejected even when their
        displayed values appear integral.
    name : str
        Halo or link coordinate being validated.
    sentinel : bool
        Allow -1 to indicate an absent descendant or host.

    Returns
    -------
    numpy.ndarray
        Immutable int64 identifiers, with nonnegative valid IDs.

    Raises
    ------
    ValueError
        If input precision, range, dimensionality or sentinel values are invalid.

    Notes
    -----
    Simulation IDs can exceed 2**53, where float64 cannot distinguish adjacent
    integers. Converting an already rounded float would silently reconnect trees.
    """
    array = np.asarray(value)
    if array.ndim != 1 or (array.size and array.dtype.kind not in "iu"):
        raise ValueError(f"{name} must contain exact integer identifiers.")
    lower = -1 if sentinel else 0
    if array.size and (np.any(array < lower) or np.any(array > np.iinfo(np.int64).max)):
        raise ValueError(f"{name} must lie between {lower} and the int64 maximum.")
    return _immutable_column(np.asarray(array, dtype=np.int64), name)


def _physical_column(value: Any, name: str) -> np.ndarray:
    """Require finite real coordinates before attaching epochs or masses to a graph.

    Parameters
    ----------
    value : array_like, shape (n,)
        Scalar physical coordinate at each halo.
    name : str
        Quantity name, whose canonical units are specified by MergerForest.

    Returns
    -------
    numpy.ndarray
        Immutable finite float64 coordinate.

    Raises
    ------
    ValueError
        If the coordinate is nonnumeric, complex, multidimensional or nonfinite.
    """
    array = np.asarray(value)
    if array.ndim != 1 or array.dtype.kind not in "iuf" or not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must contain finite real coordinates.")
    return _immutable_column(np.asarray(array, dtype=np.float64), name)


def _freeze_metadata(value: Any) -> Any:
    """Freeze nested provenance so a recorded catalogue convention stays reproducible.

    Parameters
    ----------
    value : object
        JSON-like metadata, with optional NumPy scalar and array values.

    Returns
    -------
    object
        Immutable mappings, tuples, copied arrays or scalar values.

    Raises
    ------
    TypeError
        If mapping keys are not strings or an unsupported mutable object occurs.

    Notes
    -----
    Metadata records source units and cosmology; it is descriptive provenance.
    Physical graph identity is computed from columns and explicit conventions.
    """
    if isinstance(value, Mapping):
        if any(not isinstance(key, str) for key in value):
            raise TypeError("Merger-tree metadata keys must be strings.")
        return MappingProxyType({key: _freeze_metadata(item) for key, item in value.items()})
    if isinstance(value, (tuple, list)):
        return tuple(_freeze_metadata(item) for item in value)
    if isinstance(value, np.ndarray):
        if value.dtype.kind not in "biufSU":
            raise TypeError("Merger-tree metadata arrays must have scalar numerical/string dtypes.")
        return np.frombuffer(value.tobytes(), dtype=value.dtype).reshape(value.shape)
    if isinstance(value, np.generic):
        return _freeze_metadata(value.item())
    if value is None or isinstance(value, (str, bytes, int, float, bool)):
        return value
    raise TypeError(
        "Merger-tree metadata must contain scalar values, arrays, mappings or sequences."
    )


def _check_host_links(
    columns: Mapping[str, np.ndarray], indices: Mapping[int, int], name: str
) -> None:
    """Check in-forest containment while preserving hosts outside a selected tree.

    Parameters
    ----------
    columns : mapping of numpy.ndarray
        Validated canonical coordinates and the named host link column.
    indices : mapping of int to int
        Exact halo identifier to row mapping.
    name : str
        Either ``host_id`` for immediate or ``top_host_id`` for ultimate hosts.

    Raises
    ------
    ValueError
        If a known host lies at another epoch, a halo hosts itself, or known
        links form a containment cycle.

    Notes
    -----
    Descendant trees may share a same-snapshot host. Such external host IDs
    remain identifiers rather than being rewritten to the absent-host sentinel.
    """
    ids = columns["halo_id"]
    links = columns[name]
    scale = columns["scale_factor"]
    parents = np.full(len(ids), -1, dtype=np.int64)
    for row, target in enumerate(links):
        if target == ids[row]:
            raise ValueError(f"{name} cannot make a halo its own host.")
        target_row = indices.get(int(target))
        if target_row is not None:
            if scale[row] != scale[target_row]:
                raise ValueError(f"{name} must connect halos at the same scale factor.")
            parents[row] = target_row
    state = np.zeros(len(ids), dtype=np.uint8)
    for start in range(len(ids)):
        current = start
        trail: list[int] = []
        while current != -1 and state[current] == 0:
            state[current] = 1
            trail.append(current)
            current = int(parents[current])
        if current != -1 and state[current] == 1:
            raise ValueError(f"{name} contains a host-containment cycle.")
        for row in trail:
            state[row] = 2


@dataclass(frozen=True, slots=True, eq=False)
class MergerForest:
    """Store halo ancestry and simultaneous host membership as separate relations.

    Parameters
    ----------
    columns : mapping of str to array_like, shape (n,)
        Required columns are ``halo_id`` (nonnegative exact int64),
        ``descendant_id`` (-1 for a terminal root), ``scale_factor`` (0 < a <= 1)
        and ``mass`` (positive Msun in ``mass_definition``). A descendant must
        be present and have a strictly larger scale factor. Optional ``host_id``
        and ``top_host_id`` encode the immediate and ultimate same-epoch hosts,
        with -1 for a distinct halo. ``main_progenitor`` is the source's Boolean
        designation for the main progenitor of each descendant. Other aligned
        scalar columns, including ``source_*`` properties, retain their dtypes.
    mass_definition : str, optional
        Mass convention, for example ``"vir"`` or ``"200c"``. Conversion from
        catalogue Msun/h to Msun belongs to the reader, before construction.
    cosmology_identifier : str or None, optional
        Identity shared with a Cosmology and any extracted HostMassHistory.
        Unknown identities remain explicit until the history is requested.
    metadata : mapping, optional
        Nested provenance, source units and simulation settings. Arrays and
        mappings are copied into immutable storage.

    Notes
    -----
    A forest can contain several terminal descendant trees linked by host
    membership. Temporal links form a directed acyclic graph because a strictly
    increases along each edge. Host links are independent; references outside
    the current table are preserved, and known hosts are checked for same-epoch
    membership and cycles. Halo IDs are identifiers, never row offsets.

    Canonical optional structure columns ``radius`` and ``scale_radius`` use
    physical Mpc. ``position_x``, ``position_y`` and ``position_z`` use comoving
    Mpc; ``velocity_x``, ``velocity_y`` and ``velocity_z`` use peculiar km/s.
    Original catalogue properties should be retained under ``source_*`` names
    with their original units recorded in metadata.

    The container preserves N-body halo masses without enforcing mass
    conservation between snapshots: finder boundaries, subhalo membership and
    mass loss can affect that relation. Generated trees may impose a stronger
    budget in their own generation algorithm.
    """

    columns: Mapping[str, np.ndarray]
    mass_definition: str = field(default="vir", kw_only=True)
    cosmology_identifier: str | None = field(default=None, kw_only=True)
    metadata: Mapping[str, Any] = field(default_factory=dict, kw_only=True)
    identifier: str = field(init=False)
    _indices: Mapping[int, int] = field(init=False, repr=False)
    _progenitors: Mapping[int, tuple[int, ...]] = field(init=False, repr=False)
    _root_ids: np.ndarray = field(init=False, repr=False)

    def __post_init__(self) -> None:
        """Validate graph direction, exact identities and physical column conventions.

        Raises
        ------
        TypeError
            If columns or provenance are not mappings.
        ValueError
            If required columns, aligned lengths, epochs, masses or graph links
            are inconsistent, or main-progenitor flags are ambiguous.
        """
        if not isinstance(self.columns, Mapping) or not isinstance(self.metadata, Mapping):
            raise TypeError("MergerForest columns and metadata must be mappings.")
        required = {"halo_id", "descendant_id", "scale_factor", "mass"}
        missing = required.difference(self.columns)
        if missing:
            raise ValueError(f"MergerForest is missing required columns: {sorted(missing)}.")
        if any(not isinstance(name, str) or not name for name in self.columns):
            raise ValueError("Column names must be nonempty strings.")
        columns = {name: _immutable_column(values, name) for name, values in self.columns.items()}
        for name in ("halo_id", "descendant_id", "host_id", "top_host_id"):
            if name in columns:
                columns[name] = _identifier_column(columns[name], name, sentinel=name != "halo_id")
        for name in ("scale_factor", "mass"):
            columns[name] = _physical_column(columns[name], name)
        n = len(columns["halo_id"])
        if any(len(values) != n for values in columns.values()):
            raise ValueError("All merger-tree columns must have the same length.")
        if np.any(columns["scale_factor"] <= 0) or np.any(columns["scale_factor"] > 1):
            raise ValueError("scale_factor must satisfy 0 < a <= 1.")
        if np.any(columns["mass"] <= 0):
            raise ValueError("mass must contain positive masses in Msun.")
        if not isinstance(self.mass_definition, str) or not self.mass_definition.strip():
            raise ValueError("mass_definition must be a nonempty string.")
        if self.cosmology_identifier is not None and (
            not isinstance(self.cosmology_identifier, str) or not self.cosmology_identifier.strip()
        ):
            raise ValueError("cosmology_identifier must be None or a nonempty string.")
        ids = columns["halo_id"]
        indices = {int(halo_id): row for row, halo_id in enumerate(ids)}
        if len(indices) != n:
            raise ValueError("halo_id must be unique within a forest.")
        progenitors: dict[int, list[int]] = {}
        for row, target in enumerate(columns["descendant_id"]):
            if target == -1:
                continue
            target_row = indices.get(int(target))
            if target_row is None:
                raise ValueError(f"Descendant {int(target)} is absent from the forest.")
            if columns["scale_factor"][target_row] <= columns["scale_factor"][row]:
                raise ValueError("Every descendant must have a strictly later scale factor.")
            progenitors.setdefault(int(target), []).append(int(ids[row]))
        for name in ("host_id", "top_host_id"):
            if name in columns:
                _check_host_links(columns, indices, name)
        if "main_progenitor" in columns:
            flags = columns["main_progenitor"]
            if flags.dtype.kind not in "biu" or np.any((flags != 0) & (flags != 1)):
                raise ValueError("main_progenitor must contain Boolean flags or integers 0 and 1.")
            columns["main_progenitor"] = _immutable_column(flags.astype(bool), "main_progenitor")
            for children in progenitors.values():
                if sum(bool(flags[indices[halo_id]]) for halo_id in children) > 1:
                    raise ValueError(
                        "Each descendant can have at most one designated main progenitor."
                    )
        roots = _identifier_column(
            np.sort(ids[columns["descendant_id"] == -1]), "root_ids", sentinel=False
        )
        digest = sha256(json.dumps([self.mass_definition, self.cosmology_identifier]).encode())
        for name, values in sorted(columns.items()):
            digest.update(json.dumps([name, values.dtype.str, values.shape]).encode())
            digest.update(values.tobytes())
        object.__setattr__(self, "columns", MappingProxyType(columns))
        object.__setattr__(self, "metadata", _freeze_metadata(self.metadata))
        object.__setattr__(self, "identifier", f"merger-forest:v1:{digest.hexdigest()}")
        object.__setattr__(self, "_indices", MappingProxyType(indices))
        object.__setattr__(
            self,
            "_progenitors",
            MappingProxyType({key: tuple(sorted(values)) for key, values in progenitors.items()}),
        )
        object.__setattr__(self, "_root_ids", roots)

    def __len__(self) -> int:
        """Return the number of resolved halo records across all snapshots.

        Returns
        -------
        int
            Table row count, including multiple records on one physical branch.
        """
        return len(self.columns["halo_id"])

    @property
    def halo_ids(self) -> np.ndarray:
        """Return exact halo identifiers in the retained catalogue row order.

        Returns
        -------
        numpy.ndarray, shape (n,)
            Immutable int64 IDs; row order carries no temporal ordering promise.
        """
        return self.columns["halo_id"]

    @property
    def root_ids(self) -> np.ndarray:
        """Return terminal roots whose descendant identifier is absent.

        Returns
        -------
        numpy.ndarray
            Immutable int64 root IDs sorted by identifier. Roots may occur at
            different terminal epochs in a truncated simulation catalogue.
        """
        return self._root_ids

    @property
    def leaf_ids(self) -> np.ndarray:
        """Return resolved branch starts with no listed progenitor records.

        Returns
        -------
        numpy.ndarray
            Sorted immutable int64 IDs. These are resolution-limited first
            detections, rather than identified physical first-collapse epochs.
        """
        return _identifier_column(
            sorted(set(self._indices).difference(self._progenitors)), "leaf_ids", sentinel=False
        )

    @property
    def external_host_ids(self) -> np.ndarray:
        """Identify retained host references outside the selected forest or tree.

        Returns
        -------
        numpy.ndarray
            Sorted immutable IDs from host_id/top_host_id that are neither -1
            nor present halo records. An empty result means all listed hosts are
            represented; it does not establish catalogue completeness.
        """
        external: set[int] = set()
        for name in ("host_id", "top_host_id"):
            if name in self.columns:
                external.update(
                    int(value)
                    for value in self.columns[name]
                    if value != -1 and int(value) not in self._indices
                )
        return _identifier_column(sorted(external), "external_host_ids", sentinel=False)

    def index(self, halo_id: int) -> int:
        """Locate a halo by its exact identifier rather than treating it as an offset.

        Parameters
        ----------
        halo_id : int
            Identifier present in this graph.

        Returns
        -------
        int
            Zero-based row index into each retained column.

        Raises
        ------
        TypeError
            If the ID is not an integer, including a floating-point value.
        KeyError
            If the ID is absent from this graph.
        """
        if isinstance(halo_id, (bool, np.bool_)) or not isinstance(halo_id, (int, np.integer)):
            raise TypeError("halo_id queries must use exact integers.")
        return self._indices[int(halo_id)]

    def row(self, halo_id: int) -> Mapping[str, Any]:
        """Return the retained physical and source properties of one identified halo.

        Parameters
        ----------
        halo_id : int
            Exact halo identifier present in the graph.

        Returns
        -------
        mapping
            Immutable mapping from column names to scalar row values, with
            canonical units inherited from the column conventions.
        """
        index = self.index(halo_id)
        return MappingProxyType({name: values[index] for name, values in self.columns.items()})

    def descendant(self, halo_id: int) -> int | None:
        """Follow the unique temporal successor of one halo.

        Parameters
        ----------
        halo_id : int
            Exact identifier of the earlier halo.

        Returns
        -------
        int or None
            Later halo ID, or None for a terminal root. Skipped snapshot links
            are retained as provided by the source catalogue.
        """
        value = int(self.columns["descendant_id"][self.index(halo_id)])
        return None if value == -1 else value

    def progenitors(self, halo_id: int) -> np.ndarray:
        """Return all directly linked earlier halos of a descendant.

        Parameters
        ----------
        halo_id : int
            Exact descendant identifier present in this graph.

        Returns
        -------
        numpy.ndarray
            Immutable int64 IDs sorted by identifier. These are temporal
            progenitors, independently of simultaneous host membership.
        """
        self.index(halo_id)
        return _identifier_column(
            self._progenitors.get(int(halo_id), ()), "progenitors", sentinel=False
        )

    def main_branch(
        self, root_id: int | None = None, *, selection: str = "most_massive"
    ) -> np.ndarray:
        """Trace a specified main-progenitor convention backwards through cosmic time.

        Parameters
        ----------
        root_id : int or None, optional
            Starting halo ID, which can be an interior descendant. Omit only
            when the forest contains exactly one terminal root.
        selection : {"most_massive", "main_progenitor"}, optional
            Choose the largest immediate progenitor mass at each step, breaking
            exact mass ties by the smaller ID, or follow source-provided flags.
            The latter requires exactly one flagged progenitor at each nonleaf.

        Returns
        -------
        numpy.ndarray
            Immutable int64 IDs in order from the starting late halo to the
            earliest resolved main-branch record, including both endpoints.

        Raises
        ------
        ValueError
            If the root is ambiguous, the selection is unknown, or source flags
            are absent/incomplete along the selected branch.

        Notes
        -----
        Instantaneously most massive and source-designated main branches can
        differ. The selection is explicit because formation-history statistics
        depend on that choice. Leaves mark the catalogue's resolution boundary.
        """
        if selection not in ("most_massive", "main_progenitor"):
            raise ValueError("selection must be 'most_massive' or 'main_progenitor'.")
        if selection == "main_progenitor" and "main_progenitor" not in self.columns:
            raise ValueError("Source main_progenitor flags are required for this selection.")
        if root_id is None:
            if len(self.root_ids) != 1:
                raise ValueError("Specify root_id for a forest with zero or multiple roots.")
            root_id = int(self.root_ids[0])
        self.index(root_id)
        current = int(root_id)
        branch = [current]
        while current in self._progenitors:
            candidates = self._progenitors[current]
            if selection == "main_progenitor":
                marked = [
                    candidate
                    for candidate in candidates
                    if self.columns["main_progenitor"][self._indices[candidate]]
                ]
                if len(marked) != 1:
                    raise ValueError(f"Halo {current} requires one designated main progenitor.")
                current = marked[0]
            else:
                masses = np.asarray(
                    [self.columns["mass"][self._indices[candidate]] for candidate in candidates]
                )
                current = candidates[int(np.argmax(masses))]
            branch.append(current)
        return _identifier_column(branch, "main_branch", sentinel=False)

    def tree(self, root_id: int) -> MergerTree:
        """Extract one complete descendant tree while retaining its external hosts.

        Parameters
        ----------
        root_id : int
            Terminal root ID from ``root_ids``.

        Returns
        -------
        MergerTree
            All temporal progenitors of the root, preserving source row order,
            metadata, physical conventions and host identifiers.

        Raises
        ------
        ValueError
            If the chosen halo has a descendant and hence is not a terminal root.
        """
        if self.descendant(root_id) is not None:
            raise ValueError("tree(root_id) requires a terminal descendant root.")
        selected = {int(root_id)}
        pending = [int(root_id)]
        while pending:
            children = self._progenitors.get(pending.pop(), ())
            selected.update(children)
            pending.extend(children)
        mask = np.asarray([int(value) in selected for value in self.halo_ids])
        return MergerTree(
            {name: values[mask] for name, values in self.columns.items()},
            mass_definition=self.mass_definition,
            cosmology_identifier=self.cosmology_identifier,
            metadata=self.metadata,
        )

    def host_mass_history(
        self,
        root_id: int | None = None,
        *,
        selection: str = "most_massive",
        cosmology_identifier: str | None = None,
    ) -> HostMassHistory:
        """Export one resolved main branch as a fixed host growth trajectory.

        Parameters
        ----------
        root_id : int or None, optional
            Starting halo, inferred for a single-root tree.
        selection : {"most_massive", "main_progenitor"}, optional
            Main-branch convention passed to ``main_branch``.
        cosmology_identifier : str or None, optional
            Explicit context when the source has no known identity. A known
            source identity must match any supplied value.

        Returns
        -------
        HostMassHistory
            Positive Msun masses at increasing redshift z=1/a-1, retaining this
            tree's mass definition and log-mass interpolation convention.

        Raises
        ------
        ValueError
            If fewer than two main-branch records are resolved, cosmology is
            unspecified, or a supplied identity conflicts with the source.

        Notes
        -----
        Conversion from virial to another mass definition requires an explicit
        physical model before constructing the tree or host history. This
        method carries the declared convention through unchanged. Snapshot
        interpolation supplies a resolved host input; it does not reconstruct
        earlier unresolved collapse or subhalo infall events.
        """
        identity = self.cosmology_identifier
        if cosmology_identifier is not None:
            if identity is not None and cosmology_identifier != identity:
                raise ValueError("Requested cosmology_identifier conflicts with the tree context.")
            identity = cosmology_identifier
        if identity is None:
            raise ValueError("Provide a cosmology_identifier before extracting a host history.")
        branch = self.main_branch(root_id, selection=selection)
        if len(branch) < 2:
            raise ValueError(
                "A host mass history requires at least two resolved main-branch epochs."
            )
        rows = np.asarray([self._indices[int(value)] for value in branch], dtype=np.int64)
        return HostMassHistory(
            1 / self.columns["scale_factor"][rows] - 1,
            self.columns["mass"][rows],
            cosmology_identifier=identity,
            mass_definition=self.mass_definition,
        )

    def subhalo_accretion_history(
        self,
        root_id: int | None = None,
        *,
        definition: str,
        selection: str = "most_massive",
        cosmology_identifier: str | None = None,
        concentration_column: str | None = None,
        event_epoch: str | None = None,
        include_phantoms: bool = False,
        include_left_censored: bool = False,
    ) -> SubhaloAccretionHistory:
        """Extract incoming events under an explicit membership or merger convention.

        Parameters
        ----------
        root_id : int or None, optional
            Host starting halo, inferred only for a single terminal root.
        definition : {"first_infall", "branch_merger"}
            First observed direct-host membership, or non-main progenitors
            joining the host branch interpreted as an accretion approximation.
        selection : {"most_massive", "main_progenitor"}, optional
            Main-branch convention for the host and tracked satellite lineages.
        cosmology_identifier : str or None, optional
            Context to provide when unknown, or to check against the source.
        concentration_column : str or None, optional
            Dimensionless positive concentration at each selected mass record.
        event_epoch : str or None, optional
            first_inside for first_infall; progenitor (default) or descendant
            for branch_merger. Branch-merger masses always use the progenitor.
        include_phantoms : bool, optional
            Include events touching declared phantom records. Default excludes
            those events, retaining the chosen host's full mass history.
        include_left_censored : bool, optional
            Include first recorded direct memberships without an observed
            earlier outside state. Default excludes them and later reentries.

        Returns
        -------
        SubhaloAccretionHistory
            Realized counting measure with unit weights and the host's mass
            definition and cosmology. Metadata records event IDs and exclusions.

        Notes
        -----
        Use a complete forest to include satellites with separate terminal
        trees. first_infall uses immediate host membership, which differs from
        geometric virial-radius crossing or membership in an ultimate host.
        The projection retains event statistics while full lineage stays in
        this graph. See extract_subhalo_accretion_history for policy details.
        """
        from itamae.trees.accretion import extract_subhalo_accretion_history

        return extract_subhalo_accretion_history(
            self,
            root_id,
            definition=definition,
            selection=selection,
            cosmology_identifier=cosmology_identifier,
            concentration_column=concentration_column,
            event_epoch=event_epoch,
            include_phantoms=include_phantoms,
            include_left_censored=include_left_censored,
        )

    def to_npz(self, path: str | PathLike[str]) -> None:
        """Persist the graph and its conventions in ITAMAE's native NPZ format.

        Parameters
        ----------
        path : str or path-like
            Destination archive, containing exact IDs, physical columns and
            serializable provenance without Python pickle objects.

        Notes
        -----
        The native archive supports a reproducible round trip after generation
        or simulation import. It is distinct from Uchuu's publisher HDF5 format.
        """
        from itamae.trees.serialization import save_merger_tree

        save_merger_tree(self, path)

    @classmethod
    def from_npz(cls, path: str | PathLike[str]) -> Self:
        """Restore and validate a native tree archive with its recorded graph type.

        Parameters
        ----------
        path : str or path-like
            Existing ITAMAE merger-tree NPZ archive.

        Returns
        -------
        MergerForest or MergerTree
            Validated immutable graph. Calling MergerTree.from_npz requires a
            file saved as a MergerTree; the forest class accepts either type.

        Raises
        ------
        ValueError
            If the archive's recorded type conflicts with the requested class.
        """
        from itamae.trees.serialization import load_merger_tree

        result = load_merger_tree(path)
        if not isinstance(result, cls):
            raise ValueError(f"The archive does not contain a {cls.__name__}.")
        return cast(Self, result)


@dataclass(frozen=True, slots=True, eq=False)
class MergerTree(MergerForest):
    """Represent the complete resolved ancestry of one terminal descendant halo.

    Parameters
    ----------
    columns : mapping of str to array_like
        Canonical and source columns with the same conventions as MergerForest.
        Exactly one halo must have descendant_id=-1, and every other halo must
        connect to it through strictly later descendant epochs.
    mass_definition : str, optional
        Halo mass convention, with all canonical masses measured in Msun.
    cosmology_identifier : str or None, optional
        Explicit cosmological context for subsequent host-history extraction.
    metadata : mapping, optional
        Immutable source provenance and physical conventions.

    Notes
    -----
    A tree retains cross-tree host IDs. Use a MergerForest to resolve such
    simultaneous containment when several descendant trees share a host.
    """

    def __post_init__(self) -> None:
        """Require a single terminal descendant after validating the forest graph.

        Raises
        ------
        ValueError
            If the graph has zero or several terminal roots.
        """
        MergerForest.__post_init__(self)
        if len(self.root_ids) != 1:
            raise ValueError("MergerTree requires exactly one terminal descendant root.")

    @property
    def root_id(self) -> int:
        """Return the unique terminal descendant identifier of this realization.

        Returns
        -------
        int
            Exact int64-compatible halo identifier, independent of row order.
        """
        return int(self.root_ids[0])
