"""Check explicit projection from resolved genealogy to an incoming count measure."""

import numpy as np
import pytest

from itamae.trees import MergerForest, MergerTree


_BASE = 2**53 + 100


def _forest():
    """Create a controlled host with mergers, survivors, reentries and censored data.

    Returns
    -------
    MergerForest
        Six host epochs at z=0,...,5. Satellite offsets relative to _BASE are
        100 (survivor), 200 (infall before temporal merger), 300 (merger without
        observed membership), 400 (nested in satellite 100), 500 (reentry),
        600 (left-censored then reentry) and 700 (phantom entry then reentry).
        A node's final digit is its redshift. All canonical masses are Msun.

    Notes
    -----
    Exact graph rules supply independent event expectations. The values are
    synthetic, with no adopted cosmology, mass function or infall calibration.
    """
    rows = []
    for redshift in range(6):
        rows.append(
            (
                _BASE + redshift,
                -1 if redshift == 0 else _BASE + redshift - 1,
                redshift,
                1e12 * (1 - 0.1 * redshift),
                -1,
                True,
                0,
                10.0,
            )
        )
    tracks = [
        (100, range(6), {0, 1, 2, 3}, None),
        (200, range(2, 5), {2, 3}, _BASE + 1),
        (300, range(3, 5), set(), _BASE + 2),
        (400, range(6), set(), None),
        (500, range(6), {0, 1, 2, 4}, None),
        (600, range(6), {0, 1, 2, 3, 5}, None),
        (700, range(6), {0, 1, 3, 4}, None),
    ]
    for offset, epochs, inside, terminal in tracks:
        for redshift in epochs:
            descendant = _BASE + offset + redshift - 1
            if redshift == epochs.start:
                descendant = -1 if terminal is None else terminal
            host = _BASE + redshift if redshift in inside else -1
            if offset == 400:
                host = _BASE + 100 + redshift
            rows.append(
                (
                    _BASE + offset + redshift,
                    descendant,
                    redshift,
                    offset * 1e7 * (1 + redshift / 10),
                    host,
                    not (terminal is not None and redshift == epochs.start),
                    int(offset == 700 and redshift == 4),
                    10 + redshift + offset / 1000,
                )
            )
    columns = {
        "halo_id": np.asarray([row[0] for row in rows], dtype=np.int64),
        "descendant_id": np.asarray([row[1] for row in rows], dtype=np.int64),
        "scale_factor": 1 / (1 + np.asarray([row[2] for row in rows])),
        "mass": [row[3] for row in rows],
        "host_id": np.asarray([row[4] for row in rows], dtype=np.int64),
        "main_progenitor": np.asarray([row[5] for row in rows], dtype=bool),
        "source_phantom": np.asarray([row[6] for row in rows], dtype=np.int64),
        "source_concentration": [row[7] for row in rows],
    }
    return MergerForest(columns, mass_definition="vir", cosmology_identifier="test-cosmology")


def _binary_tree(*, cosmology_identifier="test-cosmology"):
    """Represent a mass-conserving EPS-style tree with two side progenitors.

    Parameters
    ----------
    cosmology_identifier : str or None, optional
        Known or deliberately unknown context for conversion checks.

    Returns
    -------
    MergerTree
        Host masses [100,70,50] Msun at z=[0,1,2], with side progenitors of
        20 and 10 Msun at the respective earlier epochs. There is no membership
        information, as is appropriate for a pure mass genealogy.

    Notes
    -----
    This graph controls conversion semantics, rather than testing EPS rates
    already covered by the generator's scientific tests.
    """
    return MergerTree(
        {
            "halo_id": [0, 1, 2, 3, 4],
            "descendant_id": [-1, 0, 0, 1, 1],
            "scale_factor": [1.0, 0.5, 0.5, 1 / 3, 1 / 3],
            "mass": [100.0, 70.0, 20.0, 50.0, 10.0],
            "main_progenitor": [True, True, False, True, False],
        },
        mass_definition="200c",
        cosmology_identifier=cosmology_identifier,
    )


def test_observed_infall_and_temporal_merger_are_distinct_event_projections():
    """Include a surviving satellite while separating infall from later coalescence.

    Notes
    -----
    The controlled forest has three accepted direct-entry events (survivor 103,
    later-merger 203 and reentry lineage's first record 504) and two branch
    mergers (202 and 303). The nested satellite 400 contributes neither direct
    host entry nor a host-branch merger. Exact ID/mass comparisons establish
    graph semantics; this does not calibrate physical infall or merger times.
    """
    forest = _forest()
    infall = forest.subhalo_accretion_history(
        _BASE, definition="first_infall", selection="main_progenitor"
    )
    merger = forest.subhalo_accretion_history(
        _BASE, definition="branch_merger", selection="main_progenitor"
    )
    assert infall.metadata["event_node_ids"] == [_BASE + 103, _BASE + 203, _BASE + 504]
    assert merger.metadata["event_node_ids"] == [_BASE + 202, _BASE + 303]
    np.testing.assert_array_equal(infall.redshift, [3.0, 3.0, 4.0])
    np.testing.assert_array_equal(merger.redshift, [2.0, 3.0])
    assert infall.total_number == 3.0
    assert merger.total_number == 2.0
    assert infall.host_history.mass_definition == "vir"
    assert infall.host_history.cosmology_identifier == "test-cosmology"
    assert infall.metadata["representation"] == "realized-count-measure"
    assert infall.metadata["membership"] == "direct-host"
    assert all(isinstance(value, int) for value in infall.metadata["event_node_ids"])
    host_tree = forest.tree(_BASE)
    restricted = host_tree.subhalo_accretion_history(definition="first_infall")
    assert restricted.metadata["event_node_ids"] == [_BASE + 203]


def test_reentry_suppression_remembers_censored_and_phantom_first_entries():
    """Keep each tracked branch's first-entry status even when its event is excluded.

    Notes
    -----
    Lineage 600 is first seen inside, then escapes and returns; lineage 700 has
    a phantom first entry, then a real inside record, escape and reentry. Their
    later entries must not be promoted into observed first infall. Explicit
    inclusion adds only the original censored/phantom event. Exact IDs and
    counts test the convention; uncertain events retain their provenance.
    """
    forest = _forest()
    history = forest.subhalo_accretion_history(_BASE, definition="first_infall")
    assert history.metadata["excluded_left_censored_node_ids"] == [_BASE + 605]
    assert history.metadata["excluded_phantom_node_ids"] == [_BASE + 704]
    assert history.metadata["suppressed_reentry_node_ids"] == [
        _BASE + 502,
        _BASE + 603,
        _BASE + 701,
    ]
    included = forest.subhalo_accretion_history(
        _BASE,
        definition="first_infall",
        include_phantoms=True,
        include_left_censored=True,
    )
    assert included.total_number == 5.0
    assert included.metadata["left_censored_event_ids"] == [_BASE + 605]
    assert _BASE + 704 in included.metadata["event_node_ids"]
    assert included.metadata["excluded_left_censored_node_ids"] == []
    assert included.metadata["excluded_phantom_node_ids"] == []
    censored_index = included.metadata["event_node_ids"].index(_BASE + 605)
    assert included.metadata["interval_start_node_ids"][censored_index] is None


def test_phantom_policy_applies_to_brackets_and_hosts_without_editing_host_growth():
    """Exclude events anchored to phantom records while retaining the resolved host table.

    Notes
    -----
    Marking the receiving host at z=3 as phantom excludes the two z=3 infall
    events. The remaining z=4 event and all six host epochs must be retained.
    This tests the stated event policy independently from host interpolation;
    it supplies no claim that a phantom host mass is directly measured.
    """
    original = _forest()
    columns = {name: value.copy() for name, value in original.columns.items()}
    columns["source_phantom"][original.index(_BASE + 3)] = 1
    forest = MergerForest(columns, cosmology_identifier="test-cosmology")
    history = forest.subhalo_accretion_history(_BASE, definition="first_infall")
    assert history.metadata["event_node_ids"] == [_BASE + 504]
    assert history.metadata["excluded_phantom_node_ids"] == [_BASE + 103, _BASE + 203, _BASE + 704]
    assert len(history.host_history.mass) == 6
    assert history.metadata["host_phantom_policy"] == "retain-selected-main-branch"


def test_explicit_concentrations_and_source_brackets_preserve_event_coordinates():
    """Carry event structure and temporal brackets from their identified source rows.

    Notes
    -----
    Hand-assigned concentration c=10+z+offset/1000 must be copied at the first
    inside mass record, with a positive unit count. The earlier outside record
    and receiving-host IDs must identify the same transition. Equalities test
    provenance and serialization-level precision rather than a c(M,z) model.
    """
    forest = _forest()
    history = forest.subhalo_accretion_history(
        _BASE, definition="first_infall", concentration_column="source_concentration"
    )
    np.testing.assert_array_equal(history.concentration, [13.1, 13.2, 14.5])
    np.testing.assert_array_equal(history.weights, [1.0, 1.0, 1.0])
    assert history.metadata["interval_start_node_ids"] == [_BASE + 104, _BASE + 204, _BASE + 505]
    assert history.metadata["interval_end_node_ids"] == [_BASE + 103, _BASE + 203, _BASE + 504]
    assert history.metadata["event_host_ids"] == [_BASE + 3, _BASE + 3, _BASE + 4]
    np.testing.assert_allclose(
        history.metadata["interval_redshifts"], [[4, 3], [4, 3], [5, 4]], rtol=0, atol=1e-15
    )
    with pytest.raises(ValueError, match="concentration column"):
        forest.subhalo_accretion_history(
            _BASE, definition="first_infall", concentration_column="missing"
        )


def test_mass_genealogy_supports_explicit_branch_merger_epoch_conventions():
    """Connect an EPS-style mass genealogy without inventing snapshot host membership.

    Notes
    -----
    Two side progenitors have known masses and pre-merger epochs. The default
    event marginal reproduces them; choosing descendant epochs changes only
    redshifts. First-infall extraction must require actual membership. These
    exact checks establish a projection, not an equivalence between merging
    and infall or agreement with an EPS conditional mass function.
    """
    tree = _binary_tree()
    history = tree.subhalo_accretion_history(
        definition="branch_merger", selection="main_progenitor"
    )
    np.testing.assert_array_equal(history.mass, [20.0, 10.0])
    np.testing.assert_array_equal(history.redshift, [1.0, 2.0])
    np.testing.assert_array_equal(history.weights, [1.0, 1.0])
    assert history.metadata["event_node_ids"] == [2, 4]
    assert history.metadata["phantom_status"] == "unavailable"
    later = tree.subhalo_accretion_history(definition="branch_merger", event_epoch="descendant")
    np.testing.assert_array_equal(later.mass, history.mass)
    np.testing.assert_array_equal(later.redshift, [0.0, 1.0])
    assert later.metadata["mass_epoch"] == "progenitor"
    with pytest.raises(ValueError, match="host_id"):
        tree.subhalo_accretion_history(definition="first_infall")


def test_zero_events_produce_an_empty_count_measure_with_the_selected_host():
    """Preserve a valid host input when a resolved genealogy contains no side events.

    Notes
    -----
    A two-record main branch with distinct-halo membership yields zero infall
    and merger events. Mass, epoch and weights must be empty while the host
    remains usable; requested empty concentrations stay distinguishable from
    omitted concentration. This is a controlled zero-source boundary case.
    """
    tree = MergerTree(
        {
            "halo_id": [0, 1],
            "descendant_id": [-1, 0],
            "scale_factor": [1.0, 0.5],
            "mass": [100, 70],
            "host_id": [-1, -1],
            "source_concentration": [np.nan, np.nan],
        },
        cosmology_identifier="test-cosmology",
    )
    for definition in ("first_infall", "branch_merger"):
        history = tree.subhalo_accretion_history(
            definition=definition, concentration_column="source_concentration"
        )
        assert history.total_number == 0.0
        assert history.mass.shape == history.redshift.shape == history.weights.shape == (0,)
        assert history.concentration is not None and history.concentration.shape == (0,)
        np.testing.assert_array_equal(history.host_history.mass, [100, 70])


def test_cosmology_context_is_required_and_matched_before_event_projection():
    """Bind the incoming source to a scientifically compatible host cosmology.

    Notes
    -----
    Unknown source context requires an explicit identity. An identified tree
    must reject a conflicting context even though the graph coordinates are
    unchanged. These are provenance constraints, with no cosmological fit or
    numerical tolerance involved.
    """
    tree = _binary_tree(cosmology_identifier=None)
    with pytest.raises(ValueError, match="cosmology_identifier"):
        tree.subhalo_accretion_history(definition="branch_merger")
    history = tree.subhalo_accretion_history(
        definition="branch_merger", cosmology_identifier="specified"
    )
    assert history.host_history.cosmology_identifier == "specified"
    with pytest.raises(ValueError, match="conflicts"):
        _binary_tree().subhalo_accretion_history(
            definition="branch_merger", cosmology_identifier="different"
        )


def test_progenitor_epoch_outside_host_domain_requires_a_different_explicit_convention():
    """Keep an unresolved host interval visible when a side branch skips snapshots.

    Notes
    -----
    The main branch ends at z=1, while a side record at z=2 links directly to
    the root. Its progenitor-epoch event lies outside the host input and must
    raise. Explicit descendant-epoch interpretation is permitted at z=0 with
    the same earlier mass. This tests domain semantics, not interpolation of
    an unobserved early host.
    """
    tree = MergerTree(
        {
            "halo_id": [0, 1, 2],
            "descendant_id": [-1, 0, 0],
            "scale_factor": [1.0, 0.5, 1 / 3],
            "mass": [100, 70, 20],
        },
        cosmology_identifier="test-cosmology",
    )
    with pytest.raises(ValueError, match="outside.*host history"):
        tree.subhalo_accretion_history(definition="branch_merger")
    history = tree.subhalo_accretion_history(definition="branch_merger", event_epoch="descendant")
    np.testing.assert_array_equal(history.mass, [20.0])
    np.testing.assert_array_equal(history.redshift, [0.0])


def test_missing_host_epoch_marks_an_unobserved_membership_transition_as_censored():
    """Distinguish known outside state from an unresolved earlier host association.

    Notes
    -----
    The target host skips z=3, where the satellite's predecessor names an
    external host. That earlier membership cannot be assigned to a resolved
    target record and defaults to a censored entry. Declaring that predecessor
    distinct (host_id=-1) gives a directly observed outside state and one entry.
    This guards a gap in catalogue coverage rather than estimating its dynamics.
    """
    columns = {
        "halo_id": [0, 2, 4, 12, 13],
        "descendant_id": [-1, 0, 2, -1, 12],
        "scale_factor": [1, 1 / 3, 1 / 5, 1 / 3, 1 / 4],
        "mass": [100, 80, 60, 10, 12],
        "host_id": [-1, -1, -1, 2, 99],
    }
    forest = MergerForest(columns, cosmology_identifier="test-cosmology")
    history = forest.subhalo_accretion_history(0, definition="first_infall")
    assert history.total_number == 0
    assert history.metadata["excluded_left_censored_node_ids"] == [12]
    included = forest.subhalo_accretion_history(
        0, definition="first_infall", include_left_censored=True
    )
    assert included.total_number == 1
    assert included.metadata["interval_start_node_ids"] == [13]
    columns["host_id"][-1] = -1
    known = MergerForest(columns, cosmology_identifier="test-cosmology")
    assert known.subhalo_accretion_history(0, definition="first_infall").total_number == 1


@pytest.mark.parametrize(
    "options",
    [
        {"definition": "unspecified"},
        {"definition": "first_infall", "event_epoch": "progenitor"},
        {"definition": "branch_merger", "event_epoch": "first_inside"},
        {"definition": "branch_merger", "include_left_censored": True},
    ],
)
def test_event_definition_and_epoch_policies_are_explicit(options):
    """Reject ambiguous combinations before interpreting temporal edges as accretion.

    Parameters
    ----------
    options : dict
        Unsupported definition, epoch or censoring policy combination.

    Notes
    -----
    Each combination must raise ValueError. This protects the physical meaning
    of a source; it neither selects a universally correct convention nor tests
    any particular simulation's halo classification.
    """
    with pytest.raises(ValueError):
        _forest().subhalo_accretion_history(_BASE, **options)


def test_satellite_tracking_requires_its_selected_source_main_flags():
    """Apply the requested branch convention consistently to host and satellite tracks.

    Notes
    -----
    The host branch has complete source flags, while one satellite predecessor
    loses its designation. Source-flag infall extraction must raise instead of
    switching that satellite to mass-based tracking. Explicit mass selection
    remains valid. This checks a declared convention, without judging which
    branch definition is physically preferable.
    """
    original = _forest()
    columns = {name: value.copy() for name, value in original.columns.items()}
    columns["main_progenitor"][original.index(_BASE + 104)] = False
    forest = MergerForest(columns, cosmology_identifier="test-cosmology")
    with pytest.raises(ValueError, match="one designated"):
        forest.subhalo_accretion_history(
            _BASE, definition="first_infall", selection="main_progenitor"
        )
    assert forest.subhalo_accretion_history(_BASE, definition="first_infall").total_number == 3
