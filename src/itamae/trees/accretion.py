"""Project resolved halo genealogies onto explicitly defined accretion events."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from itamae.accretion import SubhaloAccretionHistory

from .core import MergerForest


@dataclass(frozen=True, slots=True)
class _Event:
    """Keep the source records defining one resolved accretion event together.

    Parameters
    ----------
    node_id : int
        Halo record supplying the accreted mass and optional concentration.
    host_id : int
        Selected host record receiving the event at its later endpoint.
    start_id : int or None
        Earlier temporal record bracketing the membership change or merger.
        None denotes a left-censored first recorded membership.
    end_id : int
        Later temporal endpoint: satellite for infall, host for branch merger.
    epoch_id : int
        Record supplying the chosen event redshift.
    censored : bool, optional
        Whether available records leave the earlier membership unobserved.

    Notes
    -----
    IDs remain Python integers. A mass record and an event epoch can differ
    when an explicit descendant-epoch branch-merger convention is selected.
    """

    node_id: int
    host_id: int
    start_id: int | None
    end_id: int
    epoch_id: int
    censored: bool = False


def _predecessor(forest: MergerForest, halo_id: int, selection: str) -> int | None:
    """Select one immediate predecessor under the same convention as the host branch.

    Parameters
    ----------
    forest : MergerForest
        Validated temporal genealogy.
    halo_id : int
        Descendant whose earlier main record is required.
    selection : {"most_massive", "main_progenitor"}
        Instantaneous mass ordering or explicitly recorded source flags.

    Returns
    -------
    int or None
        Exact predecessor ID, or None at a resolved branch start.

    Raises
    ------
    ValueError
        If the selected source convention has no unique marked progenitor.

    Notes
    -----
    ID sorting inherited from progenitors breaks exact mass ties reproducibly.
    Tracking one convention through the satellite branch defines reentry
    suppression without attributing every merged ancestor to the same object.
    """
    candidates = forest.progenitors(halo_id)
    if len(candidates) == 0:
        return None
    rows = np.asarray([forest.index(int(value)) for value in candidates], dtype=np.int64)
    if selection == "main_progenitor":
        if "main_progenitor" not in forest.columns:
            raise ValueError("Source main_progenitor flags are required for event tracking.")
        selected = candidates[forest.columns["main_progenitor"][rows]]
        if len(selected) != 1:
            raise ValueError(f"Halo {halo_id} requires one designated main progenitor.")
        return int(selected[0])
    return int(candidates[int(np.argmax(forest.columns["mass"][rows]))])


def _phantoms(forest: MergerForest) -> tuple[np.ndarray, str | None]:
    """Identify source-declared interpolated halos before selecting events.

    Parameters
    ----------
    forest : MergerForest
        Graph optionally retaining ``phantom`` or ``source_phantom`` columns.
        Case differences are accepted; positive values mark interpolated rows.

    Returns
    -------
    mask : numpy.ndarray, shape (n,)
        Boolean phantom status, false where the catalogue supplies no field.
    field : str or None
        Source column name, or None when phantom status is unavailable.

    Raises
    ------
    ValueError
        If available fields disagree or contain invalid discrete values.

    Notes
    -----
    An absent flag does not establish that all nodes are directly measured.
    Availability is recorded in the resulting history's provenance.
    """
    names = [name for name in forest.columns if name.lower() in ("phantom", "source_phantom")]
    if not names:
        return np.zeros(len(forest), dtype=bool), None
    masks = []
    for name in names:
        values = forest.columns[name]
        if (
            values.dtype.kind not in "biuf"
            or np.any(~np.isfinite(values))
            or np.any(values < 0)
            or np.any(values != np.floor(values))
        ):
            raise ValueError(f"{name} must contain nonnegative integer phantom flags.")
        masks.append(values > 0)
    if any(not np.array_equal(masks[0], mask) for mask in masks[1:]):
        raise ValueError("Source phantom fields disagree.")
    return masks[0], names[0]


def _infall_events(
    forest: MergerForest, branch: np.ndarray, selection: str
) -> tuple[list[_Event], list[int]]:
    """Find first observed direct-host entries while carrying censored lineage state.

    Parameters
    ----------
    forest : MergerForest
        Snapshot genealogy with an immediate ``host_id`` column.
    branch : numpy.ndarray
        Selected host branch IDs ordered from late to early cosmic time.
    selection : str
        Main-predecessor convention used to track each satellite through time.

    Returns
    -------
    events : list of _Event
        First membership entries, including explicitly marked censored entries.
    reentries : list of int
        Later outside-to-inside transitions of already encountered lineages.

    Raises
    ------
    ValueError
        If immediate-host membership is unavailable or tracking flags are incomplete.

    Notes
    -----
    Membership means host_id equals a resolved record on the selected host
    branch. Sub-subhalos enter this direct population only when their immediate
    parent becomes that branch; this differs from a geometric radius crossing
    or first membership in the ultimate host. A left-censored entry still marks
    its lineage as encountered, so escape and reentry cannot create a new first
    entry. Missing target-host epochs make earlier non-distinct membership
    uncertain; an explicitly distinct predecessor (host_id=-1) is observed
    outside regardless of whether the host is resolved at that earlier epoch.
    """
    if "host_id" not in forest.columns:
        raise ValueError("first_infall requires an immediate host_id membership column.")
    branch_ids = {int(value) for value in branch}
    host_scales = {
        float(forest.columns["scale_factor"][forest.index(value)]) for value in branch_ids
    }
    scale = forest.columns["scale_factor"]
    host_ids = forest.columns["host_id"]
    inside = np.asarray([int(value) in branch_ids for value in host_ids])
    seen = np.zeros(len(forest), dtype=bool)
    events: list[_Event] = []
    reentries: list[int] = []
    for row in np.argsort(scale, kind="stable"):
        node_id = int(forest.halo_ids[row])
        if node_id in branch_ids:
            continue
        previous = _predecessor(forest, node_id, selection)
        previous_row = None if previous is None else forest.index(previous)
        had_entry = previous_row is not None and bool(seen[previous_row])
        was_inside = previous_row is not None and bool(inside[previous_row])
        seen[row] = had_entry or bool(inside[row])
        if not inside[row] or was_inside:
            continue
        if had_entry:
            reentries.append(node_id)
            continue
        censored = previous_row is None or (
            float(scale[previous_row]) not in host_scales and host_ids[previous_row] != -1
        )
        events.append(
            _Event(
                node_id=node_id,
                host_id=int(host_ids[row]),
                start_id=previous,
                end_id=node_id,
                epoch_id=node_id,
                censored=censored,
            )
        )
    return events, reentries


def _merger_events(forest: MergerForest, branch: np.ndarray, event_epoch: str) -> list[_Event]:
    """Map side progenitors joining the host branch into a stated accretion approximation.

    Parameters
    ----------
    forest : MergerForest
        Temporal genealogy, including an EPS realization without host membership.
    branch : numpy.ndarray
        Chosen host main branch ordered from late to early time.
    event_epoch : {"progenitor", "descendant"}
        Record supplying the event redshift. Mass always comes from the side
        progenitor before its temporal merger.

    Returns
    -------
    list of _Event
        One event per non-main immediate progenitor of a selected host record.

    Notes
    -----
    A temporal merger and entry into a host are separate physical events.
    Treating these mergers as an accretion source is an explicit approximation,
    useful for EPS mass genealogies. Surviving separate satellite trees produce
    no event under this convention until they merge into the selected branch.
    """
    events = []
    for index, host in enumerate(branch[:-1]):
        host_id = int(host)
        main_id = int(branch[index + 1])
        for progenitor in forest.progenitors(host_id):
            node_id = int(progenitor)
            if node_id == main_id:
                continue
            events.append(
                _Event(
                    node_id=node_id,
                    host_id=host_id,
                    start_id=node_id,
                    end_id=host_id,
                    epoch_id=node_id if event_epoch == "progenitor" else host_id,
                )
            )
    return events


def extract_subhalo_accretion_history(
    forest: MergerForest,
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
    """Project a resolved genealogy into a unit-count incoming subhalo measure.

    Parameters
    ----------
    forest : MergerForest or MergerTree
        Validated table with canonical Msun masses and dimensionless epochs.
        A forest retains surviving satellites whose terminal roots differ from
        the target host's root.
    root_id : int or None, optional
        Target host's starting halo, inferred only for a single terminal root.
    definition : {"first_infall", "branch_merger"}
        Required physical convention. first_infall finds first observed direct
        host membership; branch_merger treats non-main progenitors joining the
        host branch as an accretion source approximation.
    selection : {"most_massive", "main_progenitor"}, optional
        Main-branch convention for the host and satellite lineage tracking.
    cosmology_identifier : str or None, optional
        Context supplied when absent from the graph. An existing identity must
        match, as required by HostMassHistory extraction.
    concentration_column : str or None, optional
        Dimensionless concentration column evaluated at each event's mass
        record. Values must be positive, finite and aligned at selected events.
    event_epoch : str or None, optional
        first_infall uses first_inside exclusively. branch_merger defaults to
        progenitor and also accepts descendant; the latter assigns the later
        host epoch while retaining the measured earlier progenitor mass.
    include_phantoms : bool, optional
        Include events touching source-declared phantom mass, temporal-bracket
        or receiving-host records. Default excludes those events. This setting
        affects event selection; the host history retains its complete chosen
        branch, including any phantom host records.
    include_left_censored : bool, optional
        For first_infall, include first recorded direct memberships whose
        previous outside state is unobserved. Their recorded first_inside
        epoch is an explicit approximation. Default excludes them while
        remembering the lineage, which also suppresses later reentry.

    Returns
    -------
    SubhaloAccretionHistory
        Selected event masses in Msun, redshifts within the resolved host
        domain, weights exactly one and optional concentrations. Metadata
        preserves exact source IDs, bracketing snapshots, exclusions and the
        chosen physical convention. Events are sorted by increasing redshift
        and then exact halo ID.

    Raises
    ------
    TypeError
        If input is not a validated forest or policy flags are not Boolean.
    ValueError
        If definitions, epochs, required source columns or cosmology are
        inconsistent; if the chosen branch has fewer than two epochs; or if
        an event lies outside its host history's resolved redshift domain.

    Notes
    -----
    The output is a realized counting measure, with one per identified event.
    It contains the event marginal, not the full joint branching topology.
    Reading only a host's descendant tree omits satellites surviving in other
    trees; use the complete forest for their first-infall events. Direct-host
    membership does not count an object merely because its ultimate host is
    the target. Reentry is suppressed along the selected satellite main branch.
    """
    if not isinstance(forest, MergerForest):
        raise TypeError("forest must be a MergerForest or MergerTree.")
    if definition not in ("first_infall", "branch_merger"):
        raise ValueError("definition must be 'first_infall' or 'branch_merger'.")
    if not isinstance(include_phantoms, (bool, np.bool_)) or not isinstance(
        include_left_censored, (bool, np.bool_)
    ):
        raise TypeError("Event inclusion policies must be Boolean.")
    if definition == "first_infall":
        epoch = "first_inside" if event_epoch is None else event_epoch
        if epoch != "first_inside":
            raise ValueError("first_infall uses event_epoch='first_inside'.")
    else:
        epoch = "progenitor" if event_epoch is None else event_epoch
        if epoch not in ("progenitor", "descendant"):
            raise ValueError("branch_merger event_epoch must be 'progenitor' or 'descendant'.")
        if include_left_censored:
            raise ValueError("include_left_censored applies to first_infall events.")
    if concentration_column is not None and concentration_column not in forest.columns:
        raise ValueError(f"Missing concentration column: {concentration_column!r}.")
    branch = forest.main_branch(root_id, selection=selection)
    host = forest.host_mass_history(
        int(branch[0]), selection=selection, cosmology_identifier=cosmology_identifier
    )
    phantoms, phantom_field = _phantoms(forest)
    if definition == "first_infall":
        candidates, reentries = _infall_events(forest, branch, selection)
    else:
        candidates, reentries = _merger_events(forest, branch, epoch), []
    excluded_censored: list[int] = []
    excluded_phantoms: list[int] = []
    events: list[_Event] = []
    for event in candidates:
        touched = {event.node_id, event.host_id, event.end_id}
        if event.start_id is not None:
            touched.add(event.start_id)
        censored_exclusion = event.censored and not include_left_censored
        phantom_exclusion = not include_phantoms and any(
            phantoms[forest.index(value)] for value in touched
        )
        if censored_exclusion:
            excluded_censored.append(event.node_id)
        if phantom_exclusion:
            excluded_phantoms.append(event.node_id)
        if not censored_exclusion and not phantom_exclusion:
            events.append(event)
    redshift_all = 1 / forest.columns["scale_factor"] - 1
    events = [
        item[2]
        for item in sorted(
            (float(redshift_all[forest.index(event.epoch_id)]), event.node_id, event)
            for event in events
        )
    ]
    rows = np.asarray([forest.index(event.node_id) for event in events], dtype=np.int64)
    epoch_rows = np.asarray([forest.index(event.epoch_id) for event in events], dtype=np.int64)
    redshift = redshift_all[epoch_rows]
    if np.any(redshift < host.domain[0]) or np.any(redshift > host.domain[1]):
        raise ValueError(
            "An accretion event lies outside the selected host history's resolved domain."
        )
    concentration = (
        None if concentration_column is None else forest.columns[concentration_column][rows]
    )
    metadata: dict[str, Any] = {
        "source": "resolved-merger-genealogy",
        "representation": "realized-count-measure",
        "source_forest_identifier": forest.identifier,
        "root_id": int(branch[0]),
        "definition": definition,
        "main_branch_selection": selection,
        "event_epoch": epoch,
        "mass_epoch": "first_inside" if definition == "first_infall" else "progenitor",
        "membership": "direct-host" if definition == "first_infall" else "temporal-branch-merger",
        "reentry_policy": (
            "suppress-along-selected-main-progenitor-chain"
            if definition == "first_infall"
            else "not-applicable"
        ),
        "phantom_field": phantom_field,
        "phantom_status": "available" if phantom_field is not None else "unavailable",
        "phantom_policy": "include" if include_phantoms else "exclude-touching-events",
        "host_phantom_policy": "retain-selected-main-branch",
        "left_censored_policy": "include-first-recorded-membership"
        if include_left_censored
        else "exclude",
        "concentration_column": concentration_column,
        "selected_host_node_ids": [int(value) for value in branch],
        "event_node_ids": [event.node_id for event in events],
        "event_host_ids": [event.host_id for event in events],
        "event_epoch_node_ids": [event.epoch_id for event in events],
        "interval_start_node_ids": [event.start_id for event in events],
        "interval_end_node_ids": [event.end_id for event in events],
        "interval_redshifts": [
            [
                None
                if event.start_id is None
                else float(redshift_all[forest.index(event.start_id)]),
                float(redshift_all[forest.index(event.end_id)]),
            ]
            for event in events
        ],
        "left_censored_event_ids": [event.node_id for event in events if event.censored],
        "excluded_left_censored_node_ids": sorted(excluded_censored),
        "excluded_phantom_node_ids": sorted(excluded_phantoms),
        "suppressed_reentry_node_ids": sorted(reentries),
    }
    return SubhaloAccretionHistory(
        forest.columns["mass"][rows],
        redshift,
        np.ones(len(events)),
        host_history=host,
        concentration=concentration,
        metadata=metadata,
    )
