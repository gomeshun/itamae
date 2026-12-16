"""Check exact genealogy and unit preservation against published CT/Uchuu schemas."""

from pathlib import Path

import numpy as np
import pytest

from itamae.trees.io import ConsistentTreesReader, UchuuHDF5Reader


_BIG = 2**53 + 17
_NAMES = (
    "scale",
    "id",
    "desc_scale",
    "desc_id",
    "num_prog",
    "pid",
    "upid",
    "phantom",
    "Mvir",
    "Rvir",
    "rs",
    "mmp",
    "x",
    "y",
    "z",
    "vx",
    "vy",
    "vz",
    "vmax",
    "Snap_idx",
    "Tree_root_ID",
)


def _records() -> dict[str, np.ndarray]:
    """Construct two interacting terminal trees with an independent preceding forest.

    Returns
    -------
    dict
        Six aligned source arrays using Msun/h, comoving kpc/h, comoving
        Mpc/h and km/s. Halo IDs exceed float64's exact integer range.

    Notes
    -----
    Forest zero contains one halo. Forest one has a three-node main tree and
    a two-node satellite tree whose hosts belong to the main tree. The known
    nonzero forest offset separates file-global slicing from local pointers.
    Values are synthetic algebraic controls, rather than a physical simulation.
    """
    values = [
        [
            1.0,
            _BIG + 100,
            0.0,
            -1,
            0,
            -1,
            -1,
            0,
            1e10,
            40.0,
            4.0,
            1,
            1.0,
            2.0,
            3.0,
            4.0,
            5.0,
            6.0,
            7.0,
            2,
            _BIG + 100,
        ],
        [
            1.0,
            _BIG + 1,
            0.0,
            -1,
            2,
            -1,
            -1,
            0,
            1e12,
            200.0,
            20.0,
            1,
            2.0,
            3.0,
            4.0,
            5.0,
            6.0,
            7.0,
            200.0,
            2,
            _BIG + 1,
        ],
        [
            0.5,
            _BIG + 2,
            1.0,
            _BIG + 1,
            0,
            -1,
            -1,
            0,
            6e11,
            180.0,
            18.0,
            1,
            3.0,
            4.0,
            5.0,
            6.0,
            7.0,
            8.0,
            150.0,
            1,
            _BIG + 1,
        ],
        [
            0.5,
            _BIG + 3,
            1.0,
            _BIG + 1,
            0,
            -1,
            -1,
            1,
            3e11,
            120.0,
            12.0,
            0,
            4.0,
            5.0,
            6.0,
            7.0,
            8.0,
            9.0,
            100.0,
            1,
            _BIG + 1,
        ],
        [
            1.0,
            _BIG + 4,
            0.0,
            -1,
            1,
            _BIG + 1,
            _BIG + 1,
            0,
            2e11,
            100.0,
            10.0,
            1,
            5.0,
            6.0,
            7.0,
            8.0,
            9.0,
            10.0,
            80.0,
            2,
            _BIG + 4,
        ],
        [
            0.5,
            _BIG + 5,
            1.0,
            _BIG + 4,
            0,
            _BIG + 2,
            _BIG + 2,
            0,
            1e11,
            80.0,
            8.0,
            1,
            6.0,
            7.0,
            8.0,
            9.0,
            10.0,
            11.0,
            60.0,
            1,
            _BIG + 4,
        ],
    ]
    integer = {
        "id",
        "desc_id",
        "num_prog",
        "pid",
        "upid",
        "phantom",
        "mmp",
        "Snap_idx",
        "Tree_root_ID",
    }
    return {
        name: np.asarray([row[i] for row in values], dtype=np.int64 if name in integer else float)
        for i, name in enumerate(_NAMES)
    }


def _ascii(
    path: Path, roots: list[int], indices: list[list[int]], *, h: float | None = 0.5
) -> list[tuple[int, int]]:
    """Write original synthetic CT records and return independently known byte offsets.

    Parameters
    ----------
    path : pathlib.Path
        Destination for an uncompressed ASCII test catalogue.
    roots : list of int
        Exact terminal IDs in file order.
    indices : list of list of int
        Source-row selections for each block.
    h : float or None
        Header Hubble parameter; None exercises an omitted cosmology attribute.

    Returns
    -------
    list of tuple
        Exact root IDs and offsets of their first data rows.

    Notes
    -----
    The numbered header and ``#tree`` markers follow the official converter
    schema. Binary writes make byte positions an independent offset reference;
    this does not test performance on survey-scale files.
    """
    raw = _records()
    header = (
        "#"
        + " ".join(f"{name if name != 'mmp' else 'mmp?'}({i})" for i, name in enumerate(_NAMES))
        + "\n"
    )
    if h is not None:
        header += f"#Omega_M = 0.3; Omega_L = 0.7; h0 = {h}\n"
    header += "#Full box size = 100.0 Mpc/h\n#Consistent Trees Version 1.01\n"
    header += f"#Source filename = {path.name}\n"
    offsets = []
    with path.open("wb") as stream:
        stream.write(header.encode("ascii"))
        stream.write(f"{len(roots)}\n".encode("ascii"))
        for root, selection in zip(roots, indices, strict=True):
            stream.write(f"#tree {root}\n".encode("ascii"))
            offsets.append((root, stream.tell()))
            for index in selection:
                stream.write(
                    (" ".join(str(raw[name][index]) for name in _NAMES) + "\n").encode("ascii")
                )
    return offsets


def _hdf(path: Path, *, compound: bool = False) -> Path:
    """Write the two published Uchuu storage layouts from known synthetic records.

    Parameters
    ----------
    path : pathlib.Path
        Destination HDF5 shard.
    compound : bool, optional
        Select ``Forests/halos`` AoS instead of ``Forests/<field>`` SoA.

    Returns
    -------
    pathlib.Path
        Written data file.

    Notes
    -----
    ForestInfo and TreeInfo are file-global; walk pointers restart at zero for
    the second forest. This independent fixture tests storage semantics and
    unit conversion without redistributing original simulation data.

    References
    ----------
    .. [1] https://github.com/UchuuProject/uchuutools/blob/8b8726deb12fb4c4f60caf4c50034b1d211a06d7/docs/source/user/data_formats.rst
    """
    h5py = pytest.importorskip("h5py")
    raw = _records()
    raw.update(
        Descendant=np.array([-1, -1, 0, 0, -1, 3], dtype=np.int64),
        FirstProgenitor=np.array([-1, 1, -1, -1, 4, -1], dtype=np.int64),
        FirstHaloInFOFgroup=np.array([0, 0, 1, 2, 0, 1], dtype=np.int64),
        FofID=np.array(
            [_BIG + 100, _BIG + 1, _BIG + 2, _BIG + 3, _BIG + 1, _BIG + 2], dtype=np.int64
        ),
        CustomID=np.arange(6, dtype=np.int64) + _BIG + 1000,
    )
    with h5py.File(path, "w") as handle:
        handle.attrs.update(Nforests=2, Ntrees=3, Nhalos=6)
        handle.attrs["Consistent Trees_metadata"] = np.array(
            [b"Masses in Msun/h", b"Radii comoving kpc/h"]
        )
        params = handle.create_group("simulation_params")
        params.attrs.update(Omega_M=0.3, Omega_L=0.7, hubble=0.5, Boxsize=100.0)
        forests = handle.create_group("Forests")
        if compound:
            array = np.empty(6, dtype=[(key, value.dtype) for key, value in raw.items()])
            for key, value in raw.items():
                array[key] = value
            forests.create_dataset("halos", data=array)
        else:
            for key, value in raw.items():
                forests.create_dataset(key, data=value)
        handle.create_dataset(
            "ForestInfo",
            data=np.array(
                [(9, 0, 1, 1), (10, 1, 5, 2)],
                dtype=[
                    (name, "i8")
                    for name in ("ForestID", "ForestHalosOffset", "ForestNhalos", "ForestNtrees")
                ],
            ),
        )
        handle.create_dataset(
            "TreeInfo",
            data=np.array(
                [(9, _BIG + 100, 0, 1), (10, _BIG + 1, 1, 3), (10, _BIG + 4, 4, 2)],
                dtype=[
                    (name, "i8")
                    for name in ("ForestID", "TreeRootID", "TreeHalosOffset", "TreeNhalos")
                ],
            ),
        )
    return path


def test_ascii_exact_ids_units_and_external_hosts(tmp_path):
    """Preserve integer genealogy and the distinction between physical and comoving length.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Isolated test storage.

    Notes
    -----
    IDs exceed 2**53; a half-scale-factor satellite has an external host.
    Exact arrays check identity and algebraic h/a conversion at h=0.5.
    This proves serialization semantics, not the physical accuracy of CT halos.
    """
    path = tmp_path / "sample.tree"
    _ascii(path, [_BIG + 1, _BIG + 4], [[1, 2, 3], [4, 5]])
    reader = ConsistentTreesReader(path)
    trees = list(reader.iter_trees())
    assert len(trees) == 2
    satellite = trees[1]
    np.testing.assert_array_equal(satellite.halo_ids, [_BIG + 4, _BIG + 5])
    np.testing.assert_array_equal(satellite.columns["host_id"], [_BIG + 1, _BIG + 2])
    np.testing.assert_array_equal(satellite.columns["mass"], [4e11, 2e11])
    np.testing.assert_allclose(satellite.columns["radius"], [0.2, 0.08], rtol=0, atol=1e-15)
    np.testing.assert_array_equal(satellite.columns["position_x"], [10.0, 12.0])
    np.testing.assert_array_equal(satellite.columns["velocity_x"], [8.0, 9.0])
    np.testing.assert_array_equal(satellite.columns["source_id"], satellite.halo_ids)
    assert satellite.mass_definition == "vir"
    assert satellite.metadata["simulation_params"]["hubble"] == 0.5
    assert reader.read_tree(_BIG + 1).root_ids[0] == _BIG + 1
    with pytest.raises(ValueError, match="exact integer"):
        reader.read_tree(float(_BIG + 1))


@pytest.mark.parametrize("parallel", [True, False])
def test_ascii_indexed_complete_forest_across_roots(tmp_path, parallel):
    """Use published sidecars to recover host links between separate terminal trees.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Isolated test storage.
    parallel : bool
        Parallel Shin-Uchuu one-shard naming, or standard multi-shard CT naming.

    Notes
    -----
    Independently recorded byte offsets select two roots sharing a forest.
    Exact expected hosts and root sets must survive both naming conventions.
    The test covers file boundaries and membership, rather than full simulation
    completeness or the runtime cost of very large membership tables.
    """
    if parallel:
        paths = [tmp_path / "00000000.tree"]
        entries = [(paths[0], _ascii(paths[0], [_BIG + 1, _BIG + 4], [[1, 2, 3], [4, 5]]))]
        location, forest = paths[0].with_suffix(".loc"), paths[0].with_suffix(".forest")
    else:
        paths = [tmp_path / "tree_0_0_0.dat", tmp_path / "tree_0_0_1.dat"]
        entries = [
            (path, _ascii(path, [root], [selection]))
            for path, root, selection in zip(
                paths, [_BIG + 1, _BIG + 4], [[1, 2, 3], [4, 5]], strict=True
            )
        ]
        location, forest = tmp_path / "locations.dat", tmp_path / "forests.list"
    location.write_text(
        "#TreeRootID FileID Offset Filename\n"
        + "".join(
            f"{root} {i} {offset} {path.name}\n"
            for i, (path, offsets) in enumerate(entries)
            for root, offset in offsets
        ),
        encoding="ascii",
    )
    forest.write_text(f"#TreeRootID ForestID\n{_BIG + 1} 10\n{_BIG + 4} 10\n", encoding="ascii")
    reader = ConsistentTreesReader(location)
    result = reader.read_forest(10)
    np.testing.assert_array_equal(result.root_ids, [_BIG + 1, _BIG + 4])
    assert result.index(int(result.columns["host_id"][-1])) == 1
    assert len(result) == 5
    assert len(list(reader.iter_forests())) == 1
    assert len(list(reader.iter_trees())) == 2
    if not parallel:
        scoped = ConsistentTreesReader(paths[0])
        assert len(list(scoped.iter_trees())) == 1
        assert len(scoped.read_forest(10)) == 5
        assert (
            f"#Source filename = {paths[1].name}"
            in reader.read_tree(_BIG + 4).metadata["source_header"]
        )
        assert (
            f"#Source filename = {paths[1].name}"
            in result.metadata["source_headers"][str(paths[1])]
        )


def test_ascii_compression_and_missing_hubble(tmp_path):
    """Require a stated h and preserve direct integer parsing through gzip streams.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Isolated catalogue storage.

    Notes
    -----
    A source with no h declaration must request explicit h; a contradictory
    override must fail. Gzip contains the same bytes and must yield identical
    IDs and unit conversion. This is a representation test, not a cosmology fit.
    """
    import gzip

    path = tmp_path / "sample.tree"
    _ascii(path, [_BIG + 1], [[1, 2, 3]], h=None)
    compressed = path.with_suffix(".tree.gz")
    compressed.write_bytes(gzip.compress(path.read_bytes()))
    with pytest.raises(ValueError, match="Supply h"):
        ConsistentTreesReader(compressed)
    result = next(ConsistentTreesReader(compressed, h=0.5).iter_trees())
    assert result.halo_ids[0] == _BIG + 1
    _ascii(path, [_BIG + 1], [[1, 2, 3]], h=0.5)
    with pytest.raises(ValueError, match="conflicts"):
        ConsistentTreesReader(path, h=0.7)


def test_ascii_rejects_inconsistent_count_and_membership(tmp_path):
    """Reject corrupted block counts and overlapping forest membership.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Isolated catalogue storage.

    Notes
    -----
    One declared block is changed to two while preserving every halo row.
    Duplicate membership would assign one tree to two interaction forests.
    Both cases must fail; this does not cover every possible ASCII corruption.
    """
    path = tmp_path / "sample.tree"
    _ascii(path, [_BIG + 1], [[1, 2, 3]])
    path.write_text(path.read_text().replace("\n1\n#tree", "\n2\n#tree"), encoding="ascii")
    with pytest.raises(ValueError, match="count"):
        list(ConsistentTreesReader(path).iter_trees())
    path.with_suffix(".forest").write_text(
        f"#TreeRootID ForestID\n{_BIG + 1} 10\n{_BIG + 1} 11\n", encoding="ascii"
    )
    with pytest.raises(ValueError, match="exactly one forest"):
        ConsistentTreesReader(path)


@pytest.mark.parametrize("compound", [False, True])
def test_hdf_layouts_nonzero_offsets_and_exact_units(tmp_path, compound):
    """Read both official layouts without confusing local pointers and global offsets.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Isolated storage.
    compound : bool
        AoS or SoA storage choice.

    Notes
    -----
    The selected forest begins at global row one, but its descendant pointer
    zero refers to its own root. IDs and fields must match independently known
    arrays exactly; lengths use algebraic tolerance 1e-15 Mpc. Synthetic data
    establishes schema compatibility rather than coverage of every DR1 shard.
    """
    reader = UchuuHDF5Reader(_hdf(tmp_path / "forest_0.h5", compound=compound))
    forest = reader.read_forest(10)
    np.testing.assert_array_equal(forest.halo_ids, _records()["id"][1:])
    np.testing.assert_array_equal(forest.columns["descendant_id"], _records()["desc_id"][1:])
    np.testing.assert_allclose(
        forest.columns["radius"], [0.4, 0.18, 0.12, 0.2, 0.08], rtol=0, atol=1e-15
    )
    np.testing.assert_array_equal(forest.columns["source_CustomID"], np.arange(1, 6) + _BIG + 1000)
    np.testing.assert_array_equal(forest.columns["source_Descendant"], [-1, 0, 0, -1, 3])
    assert forest.metadata["source_halo_offset"] == 1
    satellite = reader.read_tree(_BIG + 4)
    np.testing.assert_array_equal(satellite.columns["host_id"], [_BIG + 1, _BIG + 2])
    assert len(list(reader.iter_forests())) == 2
    selected = reader.read_forest(10, fields=[])
    assert "source_CustomID" not in selected.columns
    assert "source_mmp" in selected.columns


def test_hdf_external_container_and_ambiguous_ids(tmp_path):
    """Follow official FileN links and require explicit storage selection for duplicate IDs.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Isolated container and shard files.

    Notes
    -----
    Two synthetic shards deliberately repeat the same IDs. Container iteration
    must yield four forests, while an unqualified lookup must reject ambiguity.
    FileN selection recovers exactly one forest. This does not test remote HDF5.
    """
    h5py = pytest.importorskip("h5py")
    files = [_hdf(tmp_path / f"forest_{i}.h5") for i in range(2)]
    container = tmp_path / "forest.h5"
    with h5py.File(container, "w") as handle:
        handle.attrs["Nfiles"] = 2
        for i, path in enumerate(files):
            handle[f"File{i}"] = h5py.ExternalLink(path.name, "/")
    reader = UchuuHDF5Reader(container)
    assert len(list(reader.iter_forests())) == 4
    with pytest.raises(ValueError, match="Ambiguous"):
        reader.read_forest(10)
    assert len(reader.read_forest(10, file_index=1)) == 5
    with pytest.raises(ValueError, match="existing"):
        reader.read_forest(10, file_index=3)


@pytest.mark.parametrize(
    "corruption",
    ["offset", "descendant", "first_progenitor", "float_ids", "fractional_snapshot", "tree_count"],
)
def test_hdf_rejects_scientifically_ambiguous_records(tmp_path, corruption):
    """Detect corrupt pointer scopes, rounded IDs and inconsistent forest topology.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Isolated catalogue storage.
    corruption : str
        One independently introduced schema or genealogy error.

    Notes
    -----
    Each mutation changes one exact contract while leaving all other fixture
    values fixed. Every selected error must raise ValueError. These are
    defensive serialization checks rather than simulation calibration tests.
    """
    h5py = pytest.importorskip("h5py")
    path = _hdf(tmp_path / "forest_0.h5")
    with h5py.File(path, "r+") as handle:
        if corruption == "offset":
            row = handle["ForestInfo"][1]
            row["ForestHalosOffset"] = 100
            handle["ForestInfo"][1] = row
        elif corruption == "descendant":
            handle["Forests/Descendant"][2] = 1
        elif corruption == "first_progenitor":
            handle["Forests/FirstProgenitor"][1] = 4
        elif corruption == "float_ids":
            values = handle["Forests/id"][:].astype(float)
            del handle["Forests/id"]
            handle["Forests"].create_dataset("id", data=values)
        elif corruption == "fractional_snapshot":
            values = handle["Forests/Snap_idx"][:].astype(float)
            values[2] += 0.5
            del handle["Forests/Snap_idx"]
            handle["Forests"].create_dataset("Snap_idx", data=values)
        else:
            row = handle["ForestInfo"][1]
            row["ForestNtrees"] = 4
            handle["ForestInfo"][1] = row
    with pytest.raises(ValueError):
        UchuuHDF5Reader(path).read_forest(10)


def test_hdf_preserves_ct_main_branch_distinct_from_first_pointer(tmp_path):
    """Retain CT's historical main-progenitor flag separately from Mvir sorting.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Isolated catalogue storage.

    Notes
    -----
    CT mmp is assigned to the lighter immediate progenitor while the converter
    pointer selects the heavier one. Explicit policies must produce different,
    known branches. The synthetic disagreement demonstrates semantics without
    deciding which policy is scientifically preferable for a particular study.
    """
    h5py = pytest.importorskip("h5py")
    path = _hdf(tmp_path / "forest_0.h5")
    with h5py.File(path, "r+") as handle:
        handle["Forests/mmp"][2] = 0
        handle["Forests/mmp"][3] = 1
    tree = UchuuHDF5Reader(path).read_tree(_BIG + 1)
    np.testing.assert_array_equal(
        tree.main_branch(selection="main_progenitor"), [_BIG + 1, _BIG + 3]
    )
    np.testing.assert_array_equal(tree.main_branch(selection="most_massive"), [_BIG + 1, _BIG + 2])


@pytest.mark.parametrize("corruption", ["offset", "forest_id", "count"])
def test_hdf_tree_index_requires_exact_ids_and_matching_slice(tmp_path, corruption):
    """Validate TreeInfo's integer fields and its advertised file-global halo range.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Isolated HDF5 storage.
    corruption : str
        Incorrect tree offset or a discrete field changed to floating storage.

    Notes
    -----
    The known three-row tree is unchanged. Its index alone is corrupted, and
    reading must fail rather than silently ignoring an offset or rounding a
    forest identifier. This checks metadata agreement, not halo-finder quality.
    """
    h5py = pytest.importorskip("h5py")
    path = _hdf(tmp_path / "forest_0.h5")
    with h5py.File(path, "r+") as handle:
        rows = handle["TreeInfo"][:]
        if corruption == "offset":
            rows[1]["TreeHalosOffset"] = 2
        else:
            field = "ForestID" if corruption == "forest_id" else "TreeNhalos"
            converted = np.empty(
                rows.shape,
                dtype=[(name, "f8" if name == field else "i8") for name in rows.dtype.names],
            )
            for name in rows.dtype.names:
                converted[name] = rows[name]
            rows = converted
        del handle["TreeInfo"]
        handle.create_dataset("TreeInfo", data=rows)
    with pytest.raises(ValueError):
        UchuuHDF5Reader(path).read_tree(_BIG + 1)


def test_hdf_older_header_cosmology_and_nested_byte_attributes(tmp_path):
    """Recover cosmology from original metadata in converter files predating simulation_params.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Isolated HDF5 storage.

    Notes
    -----
    The original header supplies the known h=0.5 after its redundant group is
    removed. Byte-valued scalar and multidimensional attributes must serialize
    through the canonical tree archive. Agreement is exact metadata identity;
    this does not infer unrecorded power-spectrum parameters.
    """
    h5py = pytest.importorskip("h5py")
    path = _hdf(tmp_path / "forest_0.h5")
    with h5py.File(path, "r+") as handle:
        del handle["simulation_params"]
        handle.attrs["Consistent Trees_metadata"] = np.array(
            [b"#Omega_M = .3; Omega_L = .7; h0 = .5", b"#Full box size = 100 Mpc/h"]
        )
        handle.attrs["scalar"] = np.array(b"source")
        handle.attrs["matrix"] = np.array([[b"first", b"second"]])
        snapshots = handle["Forests/Snap_idx"][:].astype(float)
        del handle["Forests/Snap_idx"]
        handle["Forests"].create_dataset("Snap_idx", data=snapshots)
    result = UchuuHDF5Reader(path).read_forest(10)
    assert result.metadata["h"] == 0.5
    assert result.metadata["simulation_params"]["Omega_M"] == 0.3
    assert result.metadata["source_attributes"]["scalar"] == "source"
    assert result.metadata["source_attributes"]["matrix"] == (("first", "second"),)
    assert result.columns["source_Snap_idx"].dtype.kind == "f"
    np.testing.assert_array_equal(result.columns["snapshot_index"], [2, 1, 1, 2, 1])
    result.to_npz(tmp_path / "forest.npz")
