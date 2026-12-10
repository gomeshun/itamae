"""Read Consistent Trees and Uchuu forests with explicit scientific units.

The readers retain every selected original column as ``source_<name>``.
Canonical masses use Msun, radii physical Mpc, positions comoving Mpc and
velocities km/s. Original identifiers remain exact signed 64-bit integers.
"""

from __future__ import annotations

import bz2
from collections.abc import Iterator, Mapping, Sequence
from contextlib import contextmanager
import gzip
import lzma
from pathlib import Path
import re
from typing import Any, TextIO

import numpy as np

from .core import MergerForest, MergerTree


_FORMAT_URL = "https://skiesanduniverses.org/Simulations/Uchuu/MergerTrees/"
_UNITS_URL = "https://skiesanduniverses.org/Simulations/Uchuu/HaloCatalogues/"
_CONVERTER_URL = (
    "https://github.com/UchuuProject/uchuutools/blob/"
    "8b8726deb12fb4c4f60caf4c50034b1d211a06d7/docs/source/user/data_formats.rst"
)
_WALK_FIELDS = (
    "FirstHaloInFOFgroup",
    "NextHaloInFOFgroup",
    "PrevHaloInFOFgroup",
    "FirstProgenitor",
    "NextProgenitor",
    "PrevProgenitor",
    "Descendant",
)


def _normalized(name: str) -> str:
    """Identify a catalogue quantity independently of punctuation and case.

    Parameters
    ----------
    name : str
        Original catalogue column, for example ``mmp?`` or ``Mvir``.

    Returns
    -------
    str
        Alphanumeric lowercase spelling used only for field lookup.
    """
    return re.sub(r"[^a-z0-9]", "", name.lower())


def _header_names(line: str) -> tuple[str, ...]:
    """Read numbered ASCII columns using the Uchuu converter's naming rule.

    Parameters
    ----------
    line : str
        Consistent Trees header such as ``#scale(0) id(1) ...``.

    Returns
    -------
    tuple of str
        Column names with numeric position suffixes removed and punctuation
        represented by underscores, matching the published HDF5 convention.

    Raises
    ------
    ValueError
        If sanitization would merge distinct original quantities.

    References
    ----------
    .. [1] Uchuu converter format documentation,
       https://github.com/UchuuProject/uchuutools/blob/8b8726deb12fb4c4f60caf4c50034b1d211a06d7/docs/source/user/data_formats.rst
    """
    names = tuple(
        re.sub(r"_+", "_", re.sub(r"[^a-zA-Z0-9.]", "_", re.sub(r"\(\d+\)$", "", x))).rstrip("_")
        for x in line.lstrip("# ").split()
    )
    if len({_normalized(name) for name in names}) != len(names):
        raise ValueError("Catalogue header contains ambiguous column names.")
    return names


@contextmanager
def _ascii_file(path: Path) -> Iterator[TextIO]:
    """Open one plain or compressed tree catalogue without persistent handles.

    Parameters
    ----------
    path : pathlib.Path
        ASCII catalogue; gzip, bzip2 and xz suffixes are recognized.

    Yields
    ------
    text file
        ASCII stream whose seek positions refer to uncompressed bytes, as do
        the offsets in Consistent Trees location tables.
    """
    opener: Any = {".gz": gzip.open, ".bz2": bz2.open, ".xz": lzma.open}.get(path.suffix, open)
    with opener(path, "rt", encoding="ascii", newline="") as stream:
        yield stream


def _metadata(path: Path) -> tuple[tuple[str, ...], dict[str, float], tuple[str, ...]]:
    """Extract column and cosmology declarations before reading halo records.

    Parameters
    ----------
    path : pathlib.Path
        Original Consistent Trees catalogue.

    Returns
    -------
    names : tuple of str
        Sanitized column names in storage order.
    parameters : dict
        Available ``Omega_M``, ``Omega_L``, ``hubble`` and ``Boxsize`` values;
        box size retains its source comoving Mpc/h convention.
    header : tuple of str
        Original comment lines, retained as provenance.

    Raises
    ------
    ValueError
        If the input lacks a recognizable scale and halo-ID header.
    """
    header: list[str] = []
    with _ascii_file(path) as stream:
        for line in stream:
            if not line.strip():
                continue
            if not line.startswith("#"):
                break
            header.append(line.rstrip("\r\n"))
    if not header:
        raise ValueError(f"Missing Consistent Trees header in {path}.")
    names = _header_names(header[0])
    if not {"scale", "id", "descid"}.issubset({_normalized(name) for name in names}):
        raise ValueError(f"Expected a Consistent Trees halo header in {path}.")
    return names, _header_parameters(header), tuple(header)


def _header_parameters(header: Sequence[str]) -> dict[str, float]:
    """Recover source cosmology from retained ASCII comment metadata.

    Parameters
    ----------
    header : sequence of str
        Original CT header comments, including those stored in older HDF5
        files that predate the ``simulation_params`` group.

    Returns
    -------
    dict
        Declared dimensionless cosmological parameters and comoving Mpc/h
        box size, without introducing a cosmology preset.
    """
    parameters = {}
    patterns = {
        "Omega_M": r"(?:Omega_M|Om)\s*=\s*([\d.eE+\-]+)",
        "Omega_L": r"(?:Omega_L|Ol)\s*=\s*([\d.eE+\-]+)",
        "hubble": r"(?:hubble|h0|h)\s*=\s*([\d.eE+\-]+)",
        "Boxsize": r"(?:Full box size|Box size)\s*=\s*([\d.eE+\-]+)",
    }
    for key, pattern in patterns.items():
        match = re.search(pattern, "\n".join(header), flags=re.IGNORECASE)
        if match:
            parameters[key] = float(match.group(1))
    return parameters


def _hubble(parameters: Mapping[str, Any], supplied: float | None) -> float:
    """Resolve the dimensionless Hubble parameter before removing h factors.

    Parameters
    ----------
    parameters : mapping
        Source cosmology attributes, with optional ``hubble``.
    supplied : float or None
        Explicit value for catalogues that omit the parameter.

    Returns
    -------
    float
        Positive finite h in H0 = 100 h km/s/Mpc.

    Raises
    ------
    ValueError
        If h is unavailable, invalid, or conflicts with the source declaration.
        The comparison tolerance is a floating-point serialization tolerance.
    """
    recorded = parameters.get("hubble")
    value = recorded if supplied is None else supplied
    if value is None or isinstance(value, (bool, np.bool_)):
        raise ValueError("Supply h when the catalogue omits its Hubble parameter.")
    value = float(value)
    if not np.isfinite(value) or value <= 0:
        raise ValueError("h must be finite and positive.")
    if recorded is not None and not np.isclose(value, float(recorded), rtol=1e-10, atol=0):
        raise ValueError("Supplied h conflicts with the catalogue cosmology.")
    return value


def _mass_definition(field: str, supplied: str | None) -> str:
    """Attach a physical mass convention to the selected catalogue column.

    Parameters
    ----------
    field : str
        Source mass column, such as Mvir or M200c.
    supplied : str or None
        Explicit convention required for other mass quantities.

    Returns
    -------
    str
        Halo mass convention; original ``Mvir`` is labelled ``vir``.

    Raises
    ------
    ValueError
        If a nonstandard quantity lacks a declared mass convention or the
        declaration contradicts a recognized spherical-overdensity field.
    """
    inferred = {
        "mvir": "vir",
        "m200c": "200c",
        "m200b": "200m",
        "m500c": "500c",
        "m2500c": "2500c",
    }.get(_normalized(field))
    if supplied is not None and (not isinstance(supplied, str) or not supplied.strip()):
        raise ValueError("mass_definition must be a nonempty string.")
    if inferred and supplied and inferred != supplied:
        raise ValueError(f"{field} requires mass_definition={inferred!r}.")
    if not supplied and not inferred:
        raise ValueError("Supply mass_definition for this source mass field.")
    return supplied or str(inferred)


def _integer_field(name: str) -> bool:
    """Classify identifiers and discrete CT fields before parsing any floats.

    Parameters
    ----------
    name : str
        Sanitized Consistent Trees column name.

    Returns
    -------
    bool
        True for IDs, counts, snapshot numbers and boolean flags, protecting
        identifiers above 2**53 from floating-point rounding.
    """
    key = _normalized(name)
    return (
        key.endswith("id")
        or key.startswith("num")
        or key.endswith("num")
        or key in {"phantom", "mmp", "snapidx"}
    )


def _parse_rows(names: tuple[str, ...], rows: list[list[str]]) -> dict[str, np.ndarray]:
    """Parse one tree with exact integer identities and columnwise real values.

    Parameters
    ----------
    names : tuple of str
        Header names aligned with each row.
    rows : list of list of str
        Whitespace-tokenized records from one tree.

    Returns
    -------
    dict of numpy.ndarray
        Arrays of shape (n_halos,), with int64 discrete fields and float64
        continuous source quantities in their original units.

    Raises
    ------
    ValueError
        If records are empty, have the wrong width, contain invalid numerical
        tokens or exceed signed 64-bit identifier storage.
    """
    if not rows or any(len(row) != len(names) for row in rows):
        raise ValueError("A tree must contain halo rows matching its header width.")
    try:
        columns = {}
        for i, name in enumerate(names):
            discrete = _integer_field(name)
            converter = int if discrete else float
            columns[name] = np.fromiter(
                (converter(row[i]) for row in rows),
                dtype=np.int64 if discrete else np.float64,
                count=len(rows),
            )
        return columns
    except (ValueError, OverflowError) as exc:
        raise ValueError("Invalid numerical token or out-of-range integer in tree.") from exc


def _canonical_columns(
    raw: Mapping[str, np.ndarray], h: float, mass_field: str
) -> tuple[dict[str, np.ndarray], dict[str, str]]:
    """Translate catalogue quantities into ITAMAE units while retaining originals.

    Parameters
    ----------
    raw : mapping of str to numpy.ndarray
        Source columns of equal one-dimensional length. Masses are Msun/h,
        radii comoving kpc/h and positions comoving Mpc/h.
    h : float
        Dimensionless source Hubble parameter.
    mass_field : str
        Source column used for canonical halo mass.

    Returns
    -------
    columns : dict
        Canonical columns plus unchanged ``source_<name>`` arrays.
    units : dict
        Units and coordinate conventions of canonical columns.

    Raises
    ------
    ValueError
        If essential fields are absent, aliases are ambiguous or source IDs
        were stored as floating-point values.

    Notes
    -----
    Mass transforms as M/h and radius as a R/(1000 h). Positions remain
    comoving after x/h. Velocities retain physical peculiar km/s. CT ``mmp``
    remains distinct from the converter's instantaneous-Mvir FirstProgenitor.
    Older Uchuu converter files store ``Snap_idx`` as float64. Exactly integral
    values in its unambiguous range become canonical integer snapshot indices;
    their original floating representation is retained in ``source_Snap_idx``.
    Halo and link identifiers always require integer source storage.

    References
    ----------
    .. [1] Uchuu halo-column units,
       https://skiesanduniverses.org/Simulations/Uchuu/HaloCatalogues/
    """
    lookup = {_normalized(name): name for name in raw}
    if len(lookup) != len(raw):
        raise ValueError("Catalogue contains ambiguous field aliases.")
    required = {
        "halo_id": "id",
        "descendant_id": "descid",
        "scale_factor": "scale",
        "mass": _normalized(mass_field),
    }
    missing = set(required.values()) - lookup.keys()
    if missing:
        raise ValueError(f"Missing required catalogue fields: {sorted(missing)}.")
    columns = {f"source_{name}": np.asarray(value) for name, value in raw.items()}
    for target, source in required.items():
        columns[target] = np.asarray(raw[lookup[source]])
    for target, source in {
        "host_id": "pid",
        "top_host_id": "upid",
        "main_progenitor": "mmp",
        "snapshot_index": "snapidx" if "snapidx" in lookup else "snapnum",
    }.items():
        if source in lookup:
            columns[target] = np.asarray(raw[lookup[source]])
    for field in ("halo_id", "descendant_id", "host_id", "top_host_id"):
        if field in columns and columns[field].dtype.kind not in "iu":
            raise ValueError(f"Source {field} must use integer storage; float IDs lose identity.")
    if "snapshot_index" in columns:
        snapshot = columns["snapshot_index"]
        if (
            snapshot.dtype.kind not in "iuf"
            or np.any(~np.isfinite(snapshot))
            or np.any(snapshot < -1)
        ):
            raise ValueError("Snapshot indices must be finite integers or the -1 sentinel.")
        if snapshot.dtype.kind == "f" and (
            np.any(snapshot != np.floor(snapshot)) or np.any(snapshot > 2**53)
        ):
            raise ValueError("Float-stored snapshot indices must be exactly integral within 2**53.")
        if np.any(snapshot > np.iinfo(np.int64).max):
            raise ValueError("Snapshot indices must fit int64 storage.")
        columns["snapshot_index"] = snapshot.astype(np.int64)
    columns["mass"] = np.asarray(columns["mass"], dtype=float) / h
    scale = np.asarray(columns["scale_factor"], dtype=float)
    units = {"mass": "Msun", "scale_factor": "dimensionless"}
    for target, source in {"radius": "rvir", "scale_radius": "rs", "vmax_radius": "rvmax"}.items():
        if source in lookup:
            columns[target] = np.asarray(raw[lookup[source]], dtype=float) * scale / (1000 * h)
            units[target] = "physical Mpc"
    for axis in "xyz":
        if axis in lookup:
            columns[f"position_{axis}"] = np.asarray(raw[lookup[axis]], dtype=float) / h
            units[f"position_{axis}"] = "comoving Mpc"
        if f"v{axis}" in lookup:
            columns[f"velocity_{axis}"] = np.asarray(raw[lookup[f"v{axis}"]], dtype=float)
            units[f"velocity_{axis}"] = "km/s (physical peculiar)"
    if "vmax" in lookup:
        columns["vmax"] = np.asarray(raw[lookup["vmax"]], dtype=float)
        units["vmax"] = "km/s"
    return columns, units


def _index_table(path: Path) -> Iterator[dict[str, str]]:
    """Read forest membership or byte locations without rounding identifiers.

    Parameters
    ----------
    path : pathlib.Path
        ``*.forest``/``forests.list`` or ``*.loc``/``locations.dat`` table.

    Yields
    ------
    dict
        One header-keyed token row; numerical conversions occur explicitly at
        each use so file paths and integer identities remain intact.

    Raises
    ------
    ValueError
        If the sidecar lacks a header or a row has an inconsistent width.
    """
    with _ascii_file(path) as stream:
        first = stream.readline()
        if not first.startswith("#"):
            raise ValueError(f"Expected a commented index header in {path}.")
        names = first.lstrip("# ").split()
        for line in stream:
            if not line.strip() or line.startswith("#"):
                continue
            values = line.split()
            if len(values) != len(names):
                raise ValueError(f"Index row does not match its header in {path}.")
            yield dict(zip(names, values, strict=True))


class ConsistentTreesReader:
    """Read ASCII trees and complete forests, including Shin-Uchuu sidecars.

    Parameters
    ----------
    path : str or pathlib.Path
        Tree data file or location table. Standard ``locations.dat`` and
        ``forests.list`` and parallel ``<prefix>.tree/.loc/.forest`` are
        recognized. Tree data can be gzip, bzip2 or xz compressed.
    h : float, optional
        Source dimensionless Hubble parameter when absent from the header.
    mass_field : str, optional
        Source mass column in Msun/h, default ``Mvir``.
    mass_definition : str, optional
        Convention for a nonstandard mass column. Known overdensity columns
        determine this automatically.
    cosmology_identifier : str, optional
        Identity of an explicitly associated ITAMAE cosmology. Source
        parameters are always retained separately in metadata.
    forests_path, locations_path : path-like, optional
        Explicit forest membership and tree byte-location tables.

    Notes
    -----
    Halo data are read one tree or forest at a time. Location and membership
    tables are indexed in memory. A forest can join several terminal trees
    through their host relationships; sidecars provide that grouping.
    Standalone tree reads retain host IDs outside the selected tree.

    References
    ----------
    .. [1] Uchuu DR1 format and Shin-Uchuu ASCII release,
       https://skiesanduniverses.org/Simulations/Uchuu/MergerTrees/
    .. [2] Parallel naming convention,
       https://github.com/UchuuProject/uchuutools/blob/8b8726deb12fb4c4f60caf4c50034b1d211a06d7/uchuutools/ctrees_utils.py
    """

    def __init__(
        self,
        path: str | Path,
        *,
        h: float | None = None,
        mass_field: str = "Mvir",
        mass_definition: str | None = None,
        cosmology_identifier: str | None = None,
        forests_path: str | Path | None = None,
        locations_path: str | Path | None = None,
    ) -> None:
        """Index catalogue locations and the cosmology required for unit conversion.

        Parameters
        ----------
        path : path-like
            ASCII tree file or location sidecar.
        h : float, optional
            Dimensionless Hubble parameter, required when absent from metadata.
        mass_field, mass_definition : str, optional
            Source mass column and physical convention.
        cosmology_identifier : str, optional
            Associated cosmology identity.
        forests_path, locations_path : path-like, optional
            Explicit membership and byte-offset tables.

        Raises
        ------
        ValueError
            If metadata, sidecar membership, h or mass conventions disagree.
        """
        path = Path(path)
        stem = path.with_suffix("") if path.suffix in {".gz", ".bz2", ".xz"} else path
        is_location = stem.name == "locations.dat" or stem.suffix == ".loc"
        self._index_entry = is_location
        location = (
            Path(locations_path)
            if locations_path is not None
            else (
                stem
                if is_location
                else stem.with_suffix(".loc")
                if stem.suffix == ".tree"
                else stem.parent / "locations.dat"
            )
        )
        forest = (
            Path(forests_path)
            if forests_path is not None
            else (
                stem.with_suffix(".forest")
                if stem.suffix in {".tree", ".loc"}
                else stem.parent / "forests.list"
            )
        )
        self._locations: dict[int, tuple[Path, int]] = {}
        if location.exists():
            for row in _index_table(location):
                try:
                    root = int(row["TreeRootID"])
                    offset = int(row["Offset"])
                    filename = Path(row["Filename"])
                except (KeyError, ValueError) as exc:
                    raise ValueError(
                        "Location tables require TreeRootID, Offset and Filename."
                    ) from exc
                filename = filename if filename.is_absolute() else location.parent / filename
                if not filename.exists() and filename == stem and path.exists() and not is_location:
                    filename = path
                if root in self._locations or offset < 0:
                    raise ValueError(
                        "Location root IDs must be unique and byte offsets nonnegative."
                    )
                self._locations[root] = (filename, offset)
        elif locations_path is not None or is_location:
            raise FileNotFoundError(location)
        self._forest_roots: dict[int, list[int]] = {}
        membership: set[int] = set()
        if forest.exists():
            for row in _index_table(forest):
                try:
                    root, forest_id = int(row["TreeRootID"]), int(row["ForestID"])
                except (KeyError, ValueError) as exc:
                    raise ValueError("Forest tables require TreeRootID and ForestID.") from exc
                if root in membership:
                    raise ValueError("Each tree must belong to exactly one forest.")
                membership.add(root)
                self._forest_roots.setdefault(forest_id, []).append(root)
            if self._locations and membership != self._locations.keys():
                raise ValueError("Forest and location tables must describe the same tree roots.")
        elif forests_path is not None:
            raise FileNotFoundError(forest)
        if is_location:
            if not self._locations:
                raise ValueError("The location table contains no trees.")
            path = next(iter(self._locations.values()))[0]
        self.path = path
        self._names, self._parameters, self._header = _metadata(path)
        self.h = _hubble(self._parameters, h)
        self.mass_field = mass_field
        self.mass_definition = _mass_definition(mass_field, mass_definition)
        self.cosmology_identifier = cosmology_identifier

    def _make_tree(
        self,
        raw: Mapping[str, np.ndarray],
        root: int,
        path: Path,
        *,
        header: Sequence[str] | None = None,
    ) -> MergerTree:
        """Construct a unit-normalized tree while recording original provenance.

        Parameters
        ----------
        raw : mapping
            Source arrays in catalogue units.
        root : int
            Tree root declared by a block marker or location table.
        path : pathlib.Path
            Source file for this tree.
        header : sequence of str, optional
            Header of this exact source file; defaults to the reader's initial
            file for streaming reads.

        Returns
        -------
        MergerTree
            Validated temporal genealogy with original source columns.

        Raises
        ------
        ValueError
            If the block's declared root differs from its actual descendant root.
        """
        columns, units = _canonical_columns(raw, self.h, self.mass_field)
        tree = MergerTree(
            columns,
            mass_definition=self.mass_definition,
            cosmology_identifier=self.cosmology_identifier,
            metadata={
                "format": "consistent-trees-ascii",
                "source_files": [str(path)],
                "source_tree_root_id": root,
                "simulation_params": self._parameters,
                "source_header": self._header if header is None else header,
                "h": self.h,
                "mass_field": self.mass_field,
                "column_units": units,
                "radius_definition": "vir" if "radius" in columns else None,
                "radius_source": "Rvir" if "radius" in columns else None,
                "source_column_units": "Original Consistent Trees header; no conversion",
                "format_reference": _FORMAT_URL,
                "units_reference": _UNITS_URL,
            },
        )
        if list(tree.root_ids) != [root]:
            raise ValueError("Declared ASCII tree root disagrees with descendant links.")
        return tree

    def iter_trees(self) -> Iterator[MergerTree]:
        """Stream trees while retaining external same-snapshot host identifiers.

        Yields
        ------
        MergerTree
            One terminal genealogy at a time, with canonical physical units.

        Raises
        ------
        ValueError
            If block markers, row widths, roots or the declared count disagree.
        """
        if self._locations:
            for indexed_root, (path, _) in self._locations.items():
                if self._index_entry or path.resolve() == self.path.resolve():
                    yield self.read_tree(indexed_root)
            return
        root: int | None = None
        rows: list[list[str]] = []
        declared = None
        seen = 0
        roots_seen: set[int] = set()
        with _ascii_file(self.path) as stream:
            for line in stream:
                line = line.strip()
                if not line:
                    continue
                if line.startswith("#tree "):
                    if root is not None:
                        yield self._make_tree(_parse_rows(self._names, rows), root, self.path)
                        seen += 1
                    root, rows = int(line.split()[1]), []
                    if root in roots_seen:
                        raise ValueError("ASCII tree roots must be unique within a file.")
                    roots_seen.add(root)
                elif line.startswith("#"):
                    continue
                elif root is None:
                    if declared is not None or len(line.split()) != 1:
                        raise ValueError("Expected a tree count followed by #tree markers.")
                    declared = int(line)
                else:
                    rows.append(line.split())
            if root is not None:
                yield self._make_tree(_parse_rows(self._names, rows), root, self.path)
                seen += 1
        if declared is None or declared != seen:
            raise ValueError("ASCII tree count disagrees with the number of tree blocks.")

    def read_tree(self, root_id: int) -> MergerTree:
        """Read one tree by exact root ID, using byte locations when available.

        Parameters
        ----------
        root_id : int
            Original terminal halo identifier, distinct from row numbers.

        Returns
        -------
        MergerTree
            Selected genealogy; hosts outside it retain their source IDs.

        Raises
        ------
        KeyError
            If the requested root is absent.
        ValueError
            If files joined by the sidecar have inconsistent columns or cosmology.
        """
        if isinstance(root_id, (bool, np.bool_)) or not isinstance(root_id, (int, np.integer)):
            raise ValueError("root_id must be an exact integer identifier.")
        root_id = int(root_id)
        if not self._locations:
            for tree in self.iter_trees():
                if int(tree.root_ids[0]) == root_id:
                    return tree
            raise KeyError(root_id)
        path, offset = self._locations[root_id]
        names, parameters, header = _metadata(path)
        if names != self._names or parameters != self._parameters:
            raise ValueError("Indexed tree files must share columns and simulation parameters.")
        rows = []
        with _ascii_file(path) as stream:
            stream.seek(offset)
            for line in stream:
                if line.startswith("#"):
                    break
                if line.strip():
                    rows.append(line.split())
        return self._make_tree(_parse_rows(names, rows), root_id, path, header=header)

    def read_forest(self, forest_id: int) -> MergerForest:
        """Join all temporal trees assigned to one interaction forest.

        Parameters
        ----------
        forest_id : int
            Exact ID from ``*.forest`` or ``forests.list``.

        Returns
        -------
        MergerForest
            Combined trees, with same-snapshot host links retained across roots.

        Raises
        ------
        ValueError
            If forest membership is unavailable or the identifier is inexact.
        KeyError
            If the forest ID is absent.
        """
        if isinstance(forest_id, (bool, np.bool_)) or not isinstance(forest_id, (int, np.integer)):
            raise ValueError("forest_id must be an exact integer identifier.")
        if not self._forest_roots:
            raise ValueError("Supply a .forest or forests.list sidecar to read complete forests.")
        trees = [self.read_tree(root) for root in self._forest_roots[int(forest_id)]]
        columns = {
            key: np.concatenate([tree.columns[key] for tree in trees]) for key in trees[0].columns
        }
        metadata = dict(trees[0].metadata)
        metadata.pop("source_tree_root_id", None)
        metadata.update(
            source_forest_id=int(forest_id),
            source_files=tuple(
                dict.fromkeys(str(path) for tree in trees for path in tree.metadata["source_files"])
            ),
            source_headers={
                str(path): tree.metadata["source_header"]
                for tree in trees
                for path in tree.metadata["source_files"]
            },
        )
        return MergerForest(
            columns,
            mass_definition=self.mass_definition,
            cosmology_identifier=self.cosmology_identifier,
            metadata=metadata,
        )

    def iter_forests(self) -> Iterator[MergerForest]:
        """Read each complete interaction forest with bounded halo-data memory.

        Yields
        ------
        MergerForest
            Forests in membership-table order, each in canonical units.

        Raises
        ------
        ValueError
            If the required forest membership sidecar is unavailable.
        """
        if not self._forest_roots:
            raise ValueError("Supply a .forest or forests.list sidecar to iterate forests.")
        for forest_id in self._forest_roots:
            yield self.read_forest(forest_id)


def _h5py() -> Any:
    """Load the optional HDF5 dependency at the first HDF5 operation.

    Returns
    -------
    module
        h5py, which preserves compound int64 catalogue fields.

    Raises
    ------
    ImportError
        If the ``trees`` optional dependency has not been installed.
    """
    try:
        import h5py
    except ImportError as exc:
        raise ImportError(
            "Uchuu HDF5 reading requires pip install 'sashimi-itamae[trees]'."
        ) from exc
    return h5py


def _native(value: Any) -> Any:
    """Convert HDF5 attributes into serializable provenance without unit changes.

    Parameters
    ----------
    value : object
        HDF5 attribute value, including byte strings and NumPy scalars.

    Returns
    -------
    object
        Corresponding Python scalar or nested list for immutable graph metadata.
    """
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace")
    if isinstance(value, np.ndarray):
        return _native(value.tolist())
    if isinstance(value, (tuple, list)):
        return [_native(x) for x in value]
    if isinstance(value, np.generic):
        return _native(value.item())
    return value


class UchuuHDF5Reader:
    """Read selected Uchuu forests from SoA, compound or linked HDF5 files.

    Parameters
    ----------
    path : path-like
        Data shard or container with ``File0``, ``File1``, ... external links.
    h : float, optional
        Dimensionless Hubble parameter when absent from simulation metadata.
    mass_field, mass_definition : str, optional
        Source mass column in Msun/h and its physical convention.
    cosmology_identifier : str, optional
        Explicitly associated ITAMAE cosmology identity.

    Notes
    -----
    The reader stores paths and configuration. Each operation opens its file
    in a context manager and closes it before returning. Iteration loads one
    forest at a time. HDF5 metadata indices address file-global halo rows;
    added LHaloTree walk columns address rows local to each forest.

    References
    ----------
    .. [1] Uchuu converter HDF5 schema,
       https://github.com/UchuuProject/uchuutools/blob/8b8726deb12fb4c4f60caf4c50034b1d211a06d7/docs/source/user/data_formats.rst
    """

    def __init__(
        self,
        path: str | Path,
        *,
        h: float | None = None,
        mass_field: str = "Mvir",
        mass_definition: str | None = None,
        cosmology_identifier: str | None = None,
    ) -> None:
        """Inspect a shard or container without loading its halo arrays.

        Parameters
        ----------
        path : path-like
            Data file or external-link container.
        h : float, optional
            Dimensionless Hubble parameter if absent from source attributes.
        mass_field, mass_definition : str, optional
            Source mass column and physical convention.
        cosmology_identifier : str, optional
            Associated cosmology identity retained in returned graphs.

        Raises
        ------
        ValueError
            If the file lacks the official data or external-link layout.
        ImportError
            If the HDF5 optional dependency is unavailable.
        """
        self.path = Path(path)
        self.h = h
        self.mass_field = mass_field
        self.mass_definition = _mass_definition(mass_field, mass_definition)
        self.cosmology_identifier = cosmology_identifier
        self._groups: tuple[str, ...]
        with _h5py().File(self.path, "r") as handle:
            if "ForestInfo" in handle and "Forests" in handle:
                self._groups = ("/",)
            elif "Nfiles" in handle.attrs:
                count = int(handle.attrs["Nfiles"])
                if count < 1 or any(f"File{i}" not in handle for i in range(count)):
                    raise ValueError("Container Nfiles must match its FileN links.")
                self._groups = tuple(f"File{i}" for i in range(count))
            else:
                raise ValueError("Expected Uchuu ForestInfo/Forests or a FileN container.")

    def _file_indices(self, file_index: int | None) -> range | tuple[int]:
        """Resolve a shard selector separately from scientific forest identifiers.

        Parameters
        ----------
        file_index : int or None
            Container FileN index, or None to search every linked shard.

        Returns
        -------
        iterable of int
            Valid storage indices for this file/container.

        Raises
        ------
        ValueError
            If the selector is not an integer in the container's range.
        """
        if file_index is None:
            return range(len(self._groups))
        if (
            isinstance(file_index, (bool, np.bool_))
            or not isinstance(file_index, (int, np.integer))
            or not 0 <= file_index < len(self._groups)
        ):
            raise ValueError("file_index must select an existing FileN shard.")
        return (int(file_index),)

    def _find(
        self, table: str, field: str, identifier: int, file_index: int | None
    ) -> tuple[int, np.void]:
        """Find an exact ID in bounded chunks of forest/tree metadata.

        Parameters
        ----------
        table, field : str
            Index table and exact-int64 identifier column.
        identifier : int
            Requested forest or tree-root identity.
        file_index : int or None
            Optional container shard selector.

        Returns
        -------
        tuple
            Storage shard index and matching metadata record.

        Raises
        ------
        KeyError
            If the identifier is absent.
        ValueError
            If identifiers use float storage or the match is ambiguous.
        """
        if isinstance(identifier, (bool, np.bool_)) or not isinstance(
            identifier, (int, np.integer)
        ):
            raise ValueError("Catalogue identifiers must be exact integers.")
        if not 0 <= identifier <= np.iinfo(np.int64).max:
            raise ValueError("Catalogue identifiers must fit nonnegative int64 storage.")
        found: list[tuple[int, np.void]] = []
        with _h5py().File(self.path, "r") as handle:
            for index in self._file_indices(file_index):
                dataset = handle[self._groups[index]][table]
                if dataset.dtype[field].kind not in "iu":
                    raise ValueError("HDF5 index identifiers must have integer storage.")
                for start in range(0, len(dataset), 4096):
                    rows = dataset[start : start + 4096]
                    found.extend((index, row) for row in rows[rows[field] == int(identifier)])
        if not found:
            raise KeyError(identifier)
        if len(found) != 1:
            raise ValueError("Ambiguous catalogue identifier; select a unique file_index.")
        return found[0]

    def _read(self, index: int, row: np.void, fields: Sequence[str] | None) -> MergerForest:
        """Load one contiguous forest and verify the forest-local walk pointers.

        Parameters
        ----------
        index : int
            Container shard index.
        row : numpy.void
            ForestInfo record with file-global offset and halo count.
        fields : sequence of str or None
            Source fields to retain in addition to canonical and walk fields;
            None retains all fields.

        Returns
        -------
        MergerForest
            Unit-normalized, validated forest with source metadata preserved.

        Raises
        ------
        ValueError
            If offsets exceed stored data, pointer domains are invalid or
            pointers disagree with original descendant/host identifiers.
        """
        for key in ("ForestID", "ForestHalosOffset", "ForestNhalos", "ForestNtrees"):
            if row.dtype[key].kind not in "iu" or not 0 <= int(row[key]) <= np.iinfo(np.int64).max:
                raise ValueError("ForestInfo IDs, offsets and counts require integer storage.")
        start, count = int(row["ForestHalosOffset"]), int(row["ForestNhalos"])
        if start < 0 or count <= 0:
            raise ValueError(
                "ForestInfo must contain nonnegative offsets and positive halo counts."
            )
        with _h5py().File(self.path, "r") as handle:
            group = handle[self._groups[index]]
            halo_group = group["Forests"]
            compound = "halos" in halo_group and halo_group["halos"].dtype.names is not None
            available = (
                list(halo_group["halos"].dtype.names) if compound else list(halo_group.keys())
            )
            selected = set(available) if fields is None else set(fields)
            if not selected.issubset(available):
                raise ValueError(f"Unknown source fields: {sorted(selected - set(available))}.")
            mandatory = {
                "id",
                "descid",
                "scale",
                "pid",
                "upid",
                "mmp",
                "snapnum",
                "snapidx",
                "rvir",
                "rs",
                "rvmax",
                "vmax",
                "x",
                "y",
                "z",
                "vx",
                "vy",
                "vz",
                "fofid",
                _normalized(self.mass_field),
            } | {_normalized(name) for name in _WALK_FIELDS}
            selected.update(name for name in available if _normalized(name) in mandatory)
            ordered = [name for name in available if name in selected]
            if compound:
                data = halo_group["halos"]
                if start + count > len(data):
                    raise ValueError("ForestInfo slice exceeds the halo dataset.")
                records = data.fields(ordered)[start : start + count]
                raw = {name: records[name] for name in ordered}
            else:
                raw = {}
                for name in ordered:
                    data = halo_group[name]
                    if data.ndim != 1 or start + count > len(data):
                        raise ValueError("ForestInfo slice exceeds a one-dimensional halo column.")
                    raw[name] = data[start : start + count]
            attributes = {key: _native(value) for key, value in group.attrs.items()}
            header = attributes.get("Consistent Trees_metadata", [])
            header = [header] if isinstance(header, str) else header
            parameters = _header_parameters(header)
            if "simulation_params" in group:
                for key, value in group["simulation_params"].attrs.items():
                    value = _native(value)
                    if key in parameters and not np.isclose(
                        parameters[key], value, rtol=1e-10, atol=0
                    ):
                        raise ValueError(
                            "HDF5 simulation parameters disagree with retained source header."
                        )
                    parameters[key] = value
            source_file = group.file.filename
        h = _hubble(parameters, self.h)
        columns, units = _canonical_columns(raw, h, self.mass_field)
        for key in _WALK_FIELDS:
            if key in raw and (
                raw[key].dtype.kind not in "iu"
                or np.any(raw[key] < -1)
                or np.any(raw[key] >= count)
            ):
                raise ValueError(f"{key} must use forest-local integer indices or -1.")
        if "Descendant" in raw:
            valid = raw["Descendant"] >= 0
            ids = np.full(count, -1, dtype=np.int64)
            ids[valid] = columns["halo_id"][raw["Descendant"][valid]]
            if not np.array_equal(ids, columns["descendant_id"]):
                raise ValueError("Forest-local Descendant pointers disagree with desc_id.")
        if "FirstProgenitor" in raw:
            valid = raw["FirstProgenitor"] >= 0
            if not np.array_equal(
                columns["descendant_id"][raw["FirstProgenitor"][valid]], columns["halo_id"][valid]
            ):
                raise ValueError("FirstProgenitor pointers disagree with temporal genealogy.")
        if "FirstHaloInFOFgroup" in raw and "FofID" in raw:
            pointers = raw["FirstHaloInFOFgroup"]
            if np.any(pointers < 0) or not np.array_equal(
                columns["halo_id"][pointers], raw["FofID"]
            ):
                raise ValueError("Forest-local FOF pointers disagree with FofID.")
        metadata = {
            "format": "uchuu-consistent-trees-hdf5",
            "source_files": [source_file],
            "source_container": str(self.path),
            "source_file_index": index,
            "source_forest_id": int(row["ForestID"]),
            "source_halo_offset": start,
            "source_index_scope": "original forest",
            "simulation_params": parameters,
            "source_attributes": attributes,
            "h": h,
            "mass_field": self.mass_field,
            "column_units": units,
            "radius_definition": "vir" if "radius" in columns else None,
            "radius_source": "Rvir" if "radius" in columns else None,
            "source_column_units": "Original Consistent Trees header; no conversion",
            "format_reference": _CONVERTER_URL,
            "units_reference": _UNITS_URL,
        }
        result = MergerForest(
            columns,
            mass_definition=self.mass_definition,
            cosmology_identifier=self.cosmology_identifier,
            metadata=metadata,
        )
        if len(result.root_ids) != int(row["ForestNtrees"]):
            raise ValueError("ForestNtrees disagrees with the number of terminal descendant roots.")
        return result

    def read_forest(
        self, forest_id: int, *, file_index: int | None = None, fields: Sequence[str] | None = None
    ) -> MergerForest:
        """Read a forest by exact ID, applying file-global offset metadata.

        Parameters
        ----------
        forest_id : int
            ForestID from the original catalogue.
        file_index : int, optional
            FileN selector for a container with repeated forest IDs.
        fields : sequence of str, optional
            Additional source columns to retain; default retains every column.
            Required topology and canonical structural fields are always read.

        Returns
        -------
        MergerForest
            One complete forest in canonical units.
        """
        index, row = self._find("ForestInfo", "ForestID", forest_id, file_index)
        return self._read(index, row, fields)

    def read_tree(
        self, root_id: int, *, file_index: int | None = None, fields: Sequence[str] | None = None
    ) -> MergerTree:
        """Read the containing forest and extract one temporal genealogy.

        Parameters
        ----------
        root_id : int
            TreeRootID from TreeInfo.
        file_index : int, optional
            Container shard selector.
        fields : sequence of str, optional
            Additional retained source columns.

        Returns
        -------
        MergerTree
            Selected tree with external host IDs and original forest-local
            source pointers preserved. Metadata declares their original scope.

        Notes
        -----
        Reading the forest first validates local pointer semantics. Peak memory
        is therefore proportional to the containing forest, including sibling
        trees that share its host relationships.
        """
        index, row = self._find("TreeInfo", "TreeRootID", root_id, file_index)
        for key in ("ForestID", "TreeRootID", "TreeHalosOffset", "TreeNhalos"):
            if row.dtype[key].kind not in "iu" or not 0 <= int(row[key]) <= np.iinfo(np.int64).max:
                raise ValueError(
                    "TreeInfo IDs, offsets and counts require nonnegative integer storage."
                )
        if int(row["TreeNhalos"]) == 0:
            raise ValueError("TreeInfo must declare positive halo counts.")
        forest = self.read_forest(int(row["ForestID"]), file_index=index, fields=fields)
        tree = forest.tree(int(root_id))
        if len(tree) != int(row["TreeNhalos"]):
            raise ValueError("TreeNhalos disagrees with the selected temporal genealogy.")
        local_start = int(row["TreeHalosOffset"]) - forest.metadata["source_halo_offset"]
        if (
            local_start < 0
            or local_start + len(tree) > len(forest)
            or not np.array_equal(
                forest.halo_ids[local_start : local_start + len(tree)], tree.halo_ids
            )
        ):
            raise ValueError("TreeHalosOffset disagrees with the tree's file-global halo slice.")
        return tree

    def iter_forests(
        self, *, file_index: int | None = None, fields: Sequence[str] | None = None
    ) -> Iterator[MergerForest]:
        """Iterate one forest at a time across shards or external container links.

        Parameters
        ----------
        file_index : int, optional
            Restrict iteration to one FileN shard.
        fields : sequence of str, optional
            Additional retained source columns; default keeps all columns.

        Yields
        ------
        MergerForest
            Forests in file and ForestInfo order. File handles close before
            each forest is yielded, including when iteration ends early.
        """
        for index in self._file_indices(file_index):
            with _h5py().File(self.path, "r") as handle:
                total = len(handle[self._groups[index]]["ForestInfo"])
            for start in range(0, total, 4096):
                with _h5py().File(self.path, "r") as handle:
                    rows = handle[self._groups[index]]["ForestInfo"][start : start + 4096]
                for row in rows:
                    yield self._read(index, row, fields)
