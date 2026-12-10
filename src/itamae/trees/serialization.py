"""Persist merger genealogies with exact IDs and explicit physical conventions."""

from __future__ import annotations

from collections.abc import Mapping
import json
import os
from pathlib import Path
import tempfile
from typing import Any

import numpy as np

from .core import MergerForest, MergerTree


def _json_value(value: Any) -> Any:
    """Convert frozen provenance containers to finite JSON-compatible values.

    Parameters
    ----------
    value : object
        Metadata containing mappings, sequences, NumPy scalar values or arrays.

    Returns
    -------
    object
        Plain containers accepted by the JSON encoder. Unsupported objects
        remain unchanged so serialization raises an explicit validation error.

    Notes
    -----
    Halo coordinates are serialized separately as typed arrays. In particular,
    large integer halo IDs never pass through a floating-point conversion.
    """
    if isinstance(value, Mapping):
        if not all(isinstance(key, str) for key in value):
            raise ValueError("Merger tree metadata keys must be strings.")
        return {key: _json_value(item) for key, item in value.items()}
    if isinstance(value, (tuple, list)):
        return [_json_value(item) for item in value]
    if isinstance(value, np.ndarray):
        return _json_value(value.tolist())
    if isinstance(value, np.generic):
        return _json_value(value.item())
    return value


def save_merger_tree(tree: MergerForest, path: str | os.PathLike[str]) -> None:
    """Save a tree or forest without losing its cosmology, units or integer IDs.

    Parameters
    ----------
    tree : MergerForest or MergerTree
        Validated genealogy with canonical Msun masses and dimensionless scale
        factors. Optional source columns retain their own dtypes and documented
        source units. Metadata must be finite JSON-compatible data.
    path : str or pathlib.Path
        Destination archive path. An existing file is atomically replaced only
        after the complete new archive has been written successfully.

    Raises
    ------
    TypeError
        If the input is not a validated merger forest or tree.
    ValueError
        If metadata cannot be represented as finite JSON data.

    Notes
    -----
    This versioned ITAMAE NPZ format stores numeric/string arrays and a JSON
    manifest. It is distinct from the Uchuu publisher's HDF5/ASCII formats.
    Names are mapped to numbered archive fields. Reading never enables pickle.
    Saving a Monte Carlo realization preserves its generator provenance; it
    adds no physical calibration to the source tree.
    """
    if not isinstance(tree, MergerForest):
        raise TypeError("tree must be a MergerForest or MergerTree.")
    manifest = {
        "archive_schema": "itamae-merger-tree-npz:1.0",
        "kind": "tree" if isinstance(tree, MergerTree) else "forest",
        "columns": list(tree.columns),
        "mass_definition": tree.mass_definition,
        "cosmology_identifier": tree.cosmology_identifier,
        "metadata": _json_value(tree.metadata),
    }
    try:
        encoded = json.dumps(manifest, sort_keys=True, separators=(",", ":"), allow_nan=False)
    except (TypeError, ValueError) as exc:
        raise ValueError("Merger tree metadata must be finite JSON-compatible data.") from exc
    payload = {"manifest_json": np.asarray(encoded)}
    payload.update({f"column_{i}": array for i, array in enumerate(tree.columns.values())})
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary_name: str | None = None
    try:
        with tempfile.NamedTemporaryFile(
            dir=destination.parent, prefix=f".{destination.name}.", suffix=".npz", delete=False
        ) as temporary:
            temporary_name = temporary.name
            np.savez_compressed(temporary, **payload)  # type: ignore[arg-type]
        os.replace(temporary_name, destination)
    finally:
        if temporary_name is not None and os.path.exists(temporary_name):
            os.unlink(temporary_name)


def load_merger_tree(path: str | os.PathLike[str]) -> MergerForest:
    """Restore a saved genealogy and revalidate all temporal and host links.

    Parameters
    ----------
    path : str or pathlib.Path
        ITAMAE NPZ archive produced by :func:`save_merger_tree`.

    Returns
    -------
    MergerForest or MergerTree
        Immutable table of the same kind with exact array dtypes, mass
        convention and cosmology identity. Array ordering is preserved.

    Raises
    ------
    ValueError
        If the schema, manifest, field set, dtypes or genealogy are invalid.

    Notes
    -----
    IDs remain signed 64-bit integers, including values above 2**53. All arrays
    are read with ``allow_pickle=False``. Graph validation on load rejects
    broken ancestry links and inconsistent temporal ordering in an archive.
    """
    with np.load(Path(path), allow_pickle=False) as archive:
        try:
            encoded = archive["manifest_json"]
            if encoded.shape != () or encoded.dtype.kind != "U":
                raise ValueError("Manifest must be one Unicode JSON string.")
            manifest = json.loads(str(encoded))
        except (KeyError, TypeError, json.JSONDecodeError) as exc:
            raise ValueError("Merger tree archive has an invalid manifest.") from exc
        if not isinstance(manifest, dict):
            raise ValueError("Merger tree manifest must be an object.")
        if manifest.get("archive_schema") != "itamae-merger-tree-npz:1.0":
            raise ValueError("Unsupported merger tree archive schema.")
        if manifest.get("kind") not in ("tree", "forest"):
            raise ValueError("Merger tree archive kind must be tree or forest.")
        names = manifest.get("columns")
        if (
            not isinstance(names, list)
            or not all(isinstance(name, str) and name for name in names)
            or len(set(names)) != len(names)
            or not isinstance(manifest.get("metadata"), dict)
            or not isinstance(manifest.get("mass_definition"), str)
            or "cosmology_identifier" not in manifest
        ):
            raise ValueError("Merger tree manifest fields are invalid.")
        expected = {"manifest_json", *(f"column_{i}" for i in range(len(names)))}
        if len(archive.files) != len(expected) or set(archive.files) != expected:
            raise ValueError("Merger tree archive field set differs from its manifest.")
        try:
            json.dumps(manifest["metadata"], allow_nan=False)
        except (TypeError, ValueError) as exc:
            raise ValueError("Merger tree metadata must be finite JSON data.") from exc
        columns = {name: archive[f"column_{i}"] for i, name in enumerate(names)}
    cls = MergerTree if manifest["kind"] == "tree" else MergerForest
    return cls(
        columns,
        mass_definition=manifest["mass_definition"],
        cosmology_identifier=manifest["cosmology_identifier"],
        metadata=manifest["metadata"],
    )
