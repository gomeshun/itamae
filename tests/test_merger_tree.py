"""Exercise exact halo genealogy, host hierarchy and resolved growth conventions."""

from dataclasses import FrozenInstanceError

import numpy as np
import pytest

from itamae.trees.core import MergerForest, MergerTree


def _columns():
    """Construct two descendant trees sharing hosts at two resolved epochs.

    Returns
    -------
    dict
        Seven halos with IDs above 2**53. The main final host has two immediate
        progenitors; its less massive one is deliberately source-designated as
        main to expose the choice of branch convention. Masses are in Msun.

    Notes
    -----
    This algebraic graph has controlled ancestry rather than a cosmological
    distribution; its cross-tree host links mimic the reason forests are needed.
    """
    base = 2**53 + 10
    return {
        "halo_id": np.array([base + i for i in range(7)], dtype=np.int64),
        "descendant_id": np.array([-1, -1, base, base, base + 1, base + 2, base + 3]),
        "scale_factor": np.array([1.0, 1.0, 0.5, 0.5, 0.5, 0.25, 0.25]),
        "mass": np.array([1e12, 1e10, 6e11, 3e11, 8e9, 5e11, 2e11]),
        "host_id": np.array([-1, base, -1, -1, base + 2, -1, -1]),
        "top_host_id": np.array([-1, base, -1, -1, base + 2, -1, -1]),
        "main_progenitor": np.array([True, True, False, True, True, True, True]),
        "source_phantom": np.array([0, 0, 0, 0, 1, 0, 0], dtype=np.int64),
    }


def _forest():
    """Attach an explicit cosmology and virial convention to a controlled forest.

    Returns
    -------
    MergerForest
        The seven-halo graph from _columns with immutable nested provenance.

    Notes
    -----
    The synthetic identity avoids implying any calibration to Uchuu or a
    particular cosmology. Source fields exercise lossless metadata retention.
    """
    return MergerForest(
        _columns(),
        mass_definition="vir",
        cosmology_identifier="test-cosmology",
        metadata={"source": {"units": ["Msun", "dimensionless"]}},
    )


def test_exact_identifiers_temporal_links_and_cross_tree_hosts():
    """Keep ancestry and simultaneous containment distinct across a forest split.

    Notes
    -----
    Expected ID lists are read independently from the controlled graph above.
    Exact equality protects adjacent IDs above float64's exact integer range.
    The extracted satellite tree must retain its external hosts, and every
    descendant must stay inside the selected temporal tree. This tests graph
    semantics, not the correctness of a simulation halo-finding algorithm.
    """
    forest = _forest()
    base = 2**53 + 10
    np.testing.assert_array_equal(forest.root_ids, [base, base + 1])
    np.testing.assert_array_equal(forest.progenitors(base), [base + 2, base + 3])
    assert forest.descendant(base) is None
    assert forest.descendant(base + 3) == base
    assert forest.index(base + 1) == 1
    assert forest.row(base + 4)["source_phantom"] == 1
    np.testing.assert_array_equal(forest.leaf_ids, [base + 4, base + 5, base + 6])
    assert len(forest.external_host_ids) == 0
    satellite = forest.tree(base + 1)
    assert isinstance(satellite, MergerTree)
    assert satellite.root_id == base + 1
    np.testing.assert_array_equal(satellite.halo_ids, [base + 1, base + 4])
    np.testing.assert_array_equal(satellite.external_host_ids, [base, base + 2])
    assert satellite.columns["host_id"][1] == base + 2
    assert satellite.metadata["source"]["units"] == ("Msun", "dimensionless")
    with pytest.raises(ValueError, match="terminal"):
        forest.tree(base + 3)
    with pytest.raises(ValueError, match="root_id"):
        forest.main_branch()


def test_main_branch_choice_and_host_history_conventions():
    """Expose the scientific choice between instantaneous mass and source main flags.

    Notes
    -----
    A hand-selected less massive main flag makes the two legitimate branches
    differ. Their exact ID sequences and masses must match the construction.
    z=1/a-1 gives [0,1,3] exactly here; Msun and the virial definition pass through
    unchanged. This checks a resolved host input, not an unresolved formation law.
    """
    forest = _forest()
    base = 2**53 + 10
    tree = forest.tree(base)
    np.testing.assert_array_equal(tree.main_branch(), [base, base + 2, base + 5])
    np.testing.assert_array_equal(
        tree.main_branch(selection="main_progenitor"), [base, base + 3, base + 6]
    )
    history = tree.host_mass_history(selection="main_progenitor")
    np.testing.assert_array_equal(history.redshift, [0.0, 1.0, 3.0])
    np.testing.assert_array_equal(history.mass, [1e12, 3e11, 2e11])
    assert history.mass_definition == "vir"
    assert history.cosmology_identifier == "test-cosmology"
    with pytest.raises(ValueError, match="conflicts"):
        tree.host_mass_history(cosmology_identifier="other-cosmology")


def test_equal_mass_main_branch_is_independent_of_row_order():
    """Resolve tied progenitor masses reproducibly using exact halo identifiers.

    Notes
    -----
    A reordered three-node merger has equal progenitor masses. Both row orders
    must select the smaller ID exactly. This is a deterministic convention,
    independent of any physical argument for a unique main progenitor.
    """
    columns = {
        "halo_id": [8, 7, 9],
        "descendant_id": [9, 9, -1],
        "scale_factor": [0.5, 0.5, 1.0],
        "mass": [1e9, 1e9, 2e9],
    }
    first = MergerTree(columns)
    second = MergerTree({name: np.asarray(value)[::-1] for name, value in columns.items()})
    np.testing.assert_array_equal(first.main_branch(), [9, 7])
    np.testing.assert_array_equal(second.main_branch(), first.main_branch())


def test_copied_arrays_and_nested_metadata_are_immutable():
    """Protect genealogical provenance against mutations after a graph is constructed.

    Notes
    -----
    Caller-owned coordinates and nested metadata are mutated after construction.
    Stored values and the physical identifier must remain fixed, while attempts
    to enable array writes or change state must raise. Exact identity is a
    reproducibility property and supplies no physical accuracy claim.
    """
    columns = _columns()
    metadata = {"nested": {"values": [1, 2], "array": np.array([3, 4])}}
    forest = MergerForest(columns, metadata=metadata)
    identity = forest.identifier
    columns["mass"][0] = 9e15
    metadata["nested"]["values"][0] = 100
    metadata["nested"]["array"][0] = 100
    assert forest.columns["mass"][0] == 1e12
    assert forest.metadata["nested"]["values"] == (1, 2)
    np.testing.assert_array_equal(forest.metadata["nested"]["array"], [3, 4])
    assert forest.identifier == identity
    with pytest.raises(ValueError):
        forest.halo_ids.flags.writeable = True
    with pytest.raises(ValueError):
        forest.metadata["nested"]["array"].flags.writeable = True
    with pytest.raises(TypeError):
        forest.metadata["nested"]["new"] = 3
    with pytest.raises(FrozenInstanceError):
        forest.mass_definition = "200c"
    other = MergerForest(_columns(), mass_definition="200c")
    assert other.identifier != forest.identifier


@pytest.mark.parametrize(
    ("column", "values", "message"),
    [
        ("halo_id", [0.0, 1.0], "integer"),
        ("halo_id", [0, 0], "unique"),
        ("halo_id", np.array([0, 2**63], dtype=np.uint64), "int64"),
        ("halo_id", [-1, 1], "between"),
        ("descendant_id", [-1, 100], "absent"),
        ("descendant_id", [-1, -2], "between"),
        ("descendant_id", [1, 0], "later"),
        ("scale_factor", [0.5, 0.5], "later"),
        ("scale_factor", [1.0, 0.0], "0 < a"),
        ("scale_factor", [1.5, 0.5], "0 < a"),
        ("mass", [1e12, np.nan], "finite"),
        ("mass", [1e12, 0], "positive"),
        ("mass", [1e12], "same length"),
    ],
)
def test_invalid_identifiers_coordinates_and_edges_fail(column, values, message):
    """Reject graphs whose recorded identities or time direction are ambiguous.

    Parameters
    ----------
    column : str
        Required coordinate replaced in a valid two-epoch branch.
    values : array_like
        A malformed ID, broken descendant, invalid physical value or wrong shape.
    message : str
        Diagnostic fragment indicating the rejected convention.

    Notes
    -----
    Each injected error must fail before a usable tree exists. These checks
    protect temporal ordering and exact graph identity rather than validating
    a cosmological merger rate or a source catalogue's completeness.
    """
    columns = {
        "halo_id": [0, 1],
        "descendant_id": [-1, 0],
        "scale_factor": [1.0, 0.5],
        "mass": [1e12, 8e11],
    }
    columns[column] = values
    with pytest.raises(ValueError, match=message):
        MergerTree(columns)


@pytest.mark.parametrize("host_column", ["host_id", "top_host_id"])
def test_host_cycles_and_wrong_epochs_are_rejected(host_column):
    """Check containment within snapshots without treating it as a merger edge.

    Parameters
    ----------
    host_column : str
        Immediate-host or ultimate-host column to validate independently.

    Notes
    -----
    Two same-snapshot terminal halos may have an acyclic host relation. A cycle,
    self-host, or cross-time host must raise, while an external host remains
    intact. These are catalogue integrity constraints rather than a simulation
    classification or disruption model.
    """
    columns = {
        "halo_id": [0, 1],
        "descendant_id": [-1, -1],
        "scale_factor": [1.0, 1.0],
        "mass": [1e12, 1e10],
        host_column: [-1, 0],
    }
    forest = MergerForest(columns)
    assert len(forest) == 2
    columns[host_column] = [1, 0]
    with pytest.raises(ValueError, match="cycle"):
        MergerForest(columns)
    columns[host_column] = [0, -1]
    with pytest.raises(ValueError, match="own host"):
        MergerForest(columns)
    columns[host_column] = [-1, 0]
    columns["scale_factor"] = [1.0, 0.5]
    with pytest.raises(ValueError, match="same scale"):
        MergerForest(columns)
    columns[host_column] = [-1, 100]
    np.testing.assert_array_equal(MergerForest(columns).external_host_ids, [100])


def test_source_main_flags_require_unambiguous_designation():
    """Keep missing main-branch definitions visible rather than inventing a fallback.

    Notes
    -----
    Multiple designated progenitors invalidate a source graph; a missing flag
    makes the requested source branch undefined and must fail on navigation.
    The mass-selected branch remains available. This establishes API semantics
    without prescribing which scientific main-branch definition is preferable.
    """
    columns = _columns()
    columns["main_progenitor"][2] = True
    with pytest.raises(ValueError, match="at most one"):
        MergerForest(columns)
    columns["main_progenitor"][2:4] = False
    forest = MergerForest(columns)
    with pytest.raises(ValueError, match="one designated"):
        forest.main_branch(int(forest.root_ids[0]), selection="main_progenitor")
    columns.pop("main_progenitor")
    forest = MergerForest(columns)
    with pytest.raises(ValueError, match="flags are required"):
        forest.main_branch(int(forest.root_ids[0]), selection="main_progenitor")


def test_empty_forest_single_tree_and_unknown_cosmology_boundaries():
    """Represent empty selections while requiring resolved input for host evolution.

    Notes
    -----
    An empty forest has zero roots/leaves, whereas a tree requires one root.
    Two-time host extraction must receive a known cosmology, and one-time data
    cannot define the interpolation domain. These exact boundary checks avoid
    inventing missing growth history; they do not assess mass resolution.
    """
    columns = {"halo_id": [], "descendant_id": [], "scale_factor": [], "mass": []}
    forest = MergerForest(columns)
    assert len(forest) == len(forest.root_ids) == len(forest.leaf_ids) == 0
    with pytest.raises(ValueError, match="exactly one"):
        MergerTree(columns)
    with pytest.raises(ValueError, match="exactly one"):
        MergerTree(_columns())
    tree = MergerForest(_columns()).tree(2**53 + 10)
    with pytest.raises(ValueError, match="cosmology_identifier"):
        tree.host_mass_history()
    history = tree.host_mass_history(cosmology_identifier="specified-cosmology")
    assert history.cosmology_identifier == "specified-cosmology"
    single = MergerTree(
        {"halo_id": [7], "descendant_id": [-1], "scale_factor": [1.0], "mass": [1e12]},
        cosmology_identifier="test-cosmology",
    )
    with pytest.raises(ValueError, match="at least two"):
        single.host_mass_history()
    with pytest.raises(TypeError, match="integers"):
        single.row(7.0)
    with pytest.raises(KeyError):
        single.row(8)
