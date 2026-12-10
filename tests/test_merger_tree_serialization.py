"""Check preservation of discrete ancestry and physical context in native archives."""

import json

import numpy as np
import pytest

from itamae.trees.core import MergerForest, MergerTree
from itamae.trees.serialization import load_merger_tree, save_merger_tree


@pytest.mark.parametrize("kind", [MergerTree, MergerForest])
def test_native_archive_preserves_large_ids_and_physical_context(tmp_path, kind):
    """Restore ancestry without rounding IDs or changing a mass convention.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Isolated archive destination supplied by pytest.
    kind : type
        Single-tree or forest container whose type must survive storage.

    Notes
    -----
    The two-node controlled genealogy uses odd IDs above 2**53, a virial mass
    convention, and an explicitly identified cosmology. Every field must retain
    its dtype and values exactly after round trip; metadata and type must match.
    Exact equality tests serialization identity, rather than scientific accuracy
    of the supplied mass assembly history or a publisher-format importer.
    """
    root = 2**53 + 1
    columns = {
        "halo_id": np.asarray([root, root + 2], dtype=np.int64),
        "descendant_id": np.asarray([-1, root], dtype=np.int64),
        "scale_factor": [1.0, 0.5],
        "mass": [1e12, 5e11],
        "source_Mvir": np.asarray([6.7e11, 3.35e11], dtype=np.float32),
    }
    original = kind(
        columns,
        mass_definition="vir",
        cosmology_identifier="controlled-cosmology",
        metadata={"h": 0.67, "source": {"fields": ["Mvir", "id"]}},
    )
    path = tmp_path / "tree.npz"
    save_merger_tree(original, path)
    restored = load_merger_tree(path)
    assert type(restored) is kind
    assert restored.mass_definition == "vir"
    assert restored.cosmology_identifier == "controlled-cosmology"
    assert restored.metadata == original.metadata
    for name in original.columns:
        np.testing.assert_array_equal(restored.columns[name], original.columns[name])
        assert restored.columns[name].dtype == original.columns[name].dtype
        assert not restored.columns[name].flags.writeable


def test_native_archive_rejects_ambiguous_column_manifest(tmp_path):
    """Require a one-to-one mapping between saved columns and scientific names.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Isolated archive destination supplied by pytest.

    Notes
    -----
    A deliberately duplicated halo_id name could otherwise discard one ID
    array when constructing a mapping. Reading must raise ValueError before
    constructing the graph. This is a storage-integrity test, with no numerical
    tolerance and no assertion about a merger-tree generation prescription.
    """
    manifest = {
        "archive_schema": "itamae-merger-tree-npz:1.0",
        "kind": "tree",
        "columns": ["halo_id", "halo_id"],
        "mass_definition": "vir",
        "cosmology_identifier": None,
        "metadata": {},
    }
    path = tmp_path / "ambiguous.npz"
    np.savez(path, manifest_json=np.asarray(json.dumps(manifest)), column_0=[1], column_1=[2])
    with pytest.raises(ValueError, match="manifest fields"):
        load_merger_tree(path)


def test_native_archive_rejects_object_payload(tmp_path):
    """Keep genealogy loading restricted to directly encoded array values.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Isolated archive destination supplied by pytest.

    Notes
    -----
    An object array cannot represent an exact integer halo-ID column under the
    native storage contract. Loading the crafted archive must raise ValueError
    with pickle disabled. The test establishes the input boundary; it does not
    validate scientific source provenance or calibrate any halo model.
    """
    manifest = {
        "archive_schema": "itamae-merger-tree-npz:1.0",
        "kind": "tree",
        "columns": ["halo_id"],
        "mass_definition": "vir",
        "cosmology_identifier": None,
        "metadata": {},
    }
    path = tmp_path / "object.npz"
    np.savez(
        path,
        manifest_json=np.asarray(json.dumps(manifest)),
        column_0=np.asarray([{"halo_id": 1}], dtype=object),
    )
    with pytest.raises(ValueError, match="Object arrays"):
        load_merger_tree(path)
