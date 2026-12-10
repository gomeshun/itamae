# Merger-tree validation record

## Baseline and scope

The selected owner baseline is `gomeshun/itamae` commit
`9932996c5604ffa75ecdfb95190244d9f0b1ba08`, the head of PR #32. This separate
change is stacked on that API work. The baseline is an owner development
revision, not an author-upstream SASHIMI revision.

Validation distinguishes four questions: correct genealogy bookkeeping,
published-format compatibility, numerical agreement with the adopted local
EPS rates, and physical calibration. The first three have checks below.
Calibration of the generated ensemble against Uchuu/Shin-Uchuu, and boost
or prompt-cusp predictions, require additional scientific comparisons and
physical prescriptions.

The existing tests remain in place. Historical reference and validation
archives retain their recorded hashes and content.

The validated executable/test/environment content fingerprint is SHA-256
`4743b8b0700b1c9a1e4f70eb46d577a770cf442caea0bc0eef6f8018925e31e0`.
It covers 109 tracked files: all Python files under `src/` and `tests/`, plus
`scripts/merger_tree_workflow.py`, `pyproject.toml`, `uv.lock` and
`.github/workflows/test.yml`. Paths are sorted lexically; the hash input for
each file is UTF-8 path, a NUL byte, file bytes, and a NUL byte. Documentation
is excluded so later prose-only edits do not change the recorded executable
identity. The PR head identifies the corresponding complete repository tree.

## Reproducible local checks

Run from the checkout being reviewed:

```bash
uv sync --locked --all-extras --group dev
uv run ruff check .
uv run ruff format --check .
uv run mypy src/itamae --ignore-missing-imports
uv run pytest -q
uv run python scripts/merger_tree_workflow.py
uv build
```

The locked environment uses Python 3.12.16, NumPy 2.5.1, SciPy 1.18.0,
h5py 3.16.0, pytest 9.1.1, Ruff 0.15.21 and mypy 2.3.0. The full suite has
**459 passing tests**, including **68 added tests**; format/lint checks and
mypy passed. The wheel and source distribution built
successfully; a clean wheel installation with NumPy/SciPy alone also completed
the public tree workflow. Importing the public ASCII/tree/generator objects
and the HDF5 reader class works without importing the optional HDF5 dependency.

CI adds the isolated `trees` extra to the existing Python 3.11–3.13 matrix,
alongside the core, Astropy, Colossus and full configurations. Tests are local
and deterministic: network sample checks below are separately documented,
so CI availability is independent of a public dataset server.

### Controlled public workflow

`scripts/merger_tree_workflow.py` connects the public `Cosmology`,
`MassVariance`, `ExtendedPressSchechter`, `EPSMergerTreeGenerator`,
`MergerTree` and `HostMassHistory` APIs. The example uses the explicitly
chosen white-noise variance `S=(1e8 Msun/M)/(1+z)**2`, an EdS collapse barrier,
a `1e8 Msun` root, `1e6 Msun` mass resolution, a `1e3 Msun` lower cutoff,
redshifts `[0, 0.2, 0.5, 1]` and seed `15`.

Observed results in both the locked source environment and a clean wheel:

| Quantity | Result |
| --- | --- |
| Stored resolved nodes | 25 |
| Internal binary split events | 10 |
| Main-branch output nodes | 4 |
| Root mass / extracted host root mass | `1e8 Msun` / `1e8 Msun` |
| Root unresolved mass to the next earlier output | `2622376.543577999 Msun` |
| Maximum relative parent mass-budget residual | `0.0` at reported floating-point precision |
| Native archive graph-identity round trip | exact match |

The zero reported residual establishes mass bookkeeping for this realization,
rather than physical exactness of the binary approximation. The clean wheel
environment used NumPy 2.5.5 and SciPy 1.18.1 with no Astropy, Colossus or
h5py installed.

## Scientific purpose of the tests

| Tests | Controlled reference and failure protected against |
| --- | --- |
| `test_merger_tree.py` | Exact odd IDs above `2**53`, hand-constructed temporal and containment graphs, immutable arrays, ambiguous flags, mass/cosmology-preserving host histories |
| `test_merger_tree_generation.py` | Analytic white-noise variance; independent adaptive quadrature for resolved and smooth rates; small-step limit of the existing finite-barrier EPS formula; a known inverse CDF; parent-by-parent mass budgets; seed and full-RNG-state reproducibility |
| `test_merger_tree_io.py` | Publisher-shaped synthetic ASCII, SoA, compound and external-link data; nonzero file offsets; forest-local pointers; multiple roots and files; precise IDs; unit conversion; missing/conflicting cosmology and source-specific main-branch flags |
| `test_merger_tree_serialization.py` | Exact dtypes, IDs, mass conventions and metadata after NPZ round trip; rejection of duplicate scientific names and object-array payloads |
| `test_merger_tree_workflow.py` | Installed public imports and the complete controlled workflow outside the checkout working directory |

The local split-frequency test uses 4,000 controlled realizations and compares
with an independently integrated probability, using a five-binomial-standard-
deviation acceptance interval. This checks one local Bernoulli rate, rather
than the full multiepoch conditional mass function. The mass-grid and
step-control tests establish numerical behavior of the declared algorithm.

Each test explains its reference, assertion, tolerance meaning and limitation
in its own NumPy-style docstring. All new active functions, methods, helpers,
classes and test definitions have docstrings.

## Publisher-format compatibility

The reader schema is checked against these primary references:

- [Uchuu DR1 merger trees](https://skiesanduniverses.org/Simulations/Uchuu/MergerTrees/).
- [Official halo columns and units](https://skiesanduniverses.org/Simulations/Uchuu/HaloCatalogues/).
- [uchuutools HDF5 format](https://uchuutools.readthedocs.io/en/latest/user/data_formats.html),
  source pinned to [`8b8726deb12fb4c4f60caf4c50034b1d211a06d7`](https://github.com/UchuuProject/uchuutools/tree/8b8726deb12fb4c4f60caf4c50034b1d211a06d7).
- [ytree's format loading documentation](https://ytree.readthedocs.io/en/latest/Loading.html)
  and its linked public samples.

### Consistent Trees ASCII sample

The public `consistent_trees/tree_0_0_0.dat` sample contains **327 trees and
10,405 halo records**, all read successfully by `ConsistentTreesReader`.
Its header gives `h=0.695`; it is a general Consistent Trees sample, separate
from Shin-Uchuu's simulation cosmology. Its first root is halo `12900`, with
canonical mass `657410071942446.1 Msun`, matching the independent value in
[ytree's published walkthrough](https://ytree.readthedocs.io/en/latest/Arbor.html#root-fields)
within a `2e-15` relative floating-point tolerance.

This checks the original field spelling, numbered header, integer tokens,
block framing, epoch/host links and actual catalogue values. Parallel
Shin-Uchuu `.tree/.forest/.loc` grouping is additionally checked against the
publisher's converter code and controlled multiple-file index fixtures.
The full Shin-Uchuu release has not been scanned.

The sample's original sidecars were also read: **312 complete forests**,
containing the same **327 trees / 10,405 halos**. A published location offset
of `3566` points at the first halo row, immediately after the `#tree` marker,
confirming the sidecar byte convention used by the reader. Public sources:

- [ASCII data, 5,105,985 bytes](https://girder.hub.yt/api/v1/file/5983623ae2a67400016a2d6f/download).
- [Forest membership, 3,945 bytes](https://girder.hub.yt/api/v1/file/59836238e2a67400016a2d69/download).
- [Tree locations, 10,141 bytes](https://girder.hub.yt/api/v1/file/59836239e2a67400016a2d6c/download).

Their SHA-256 values, respectively, are
`0c1fed82c12a873da210fed7f654709ea4241e3a2fa02343eeb01bc911320424`,
`df4c4af5ce5285b646ef178f617d2bfad08e7e9d853ba47812834bb3e807da28`,
and `c4679cbbf42768352dc60cc88fc4a188c7c10b0299acb1cfe370aa3b6f482fc6`.

### Authentic Uchuu HDF5 forest

The [public Consistent Trees HDF5 sample](https://girder.hub.yt/api/v1/file/5f2d7e1a68085e0001d267c9/download)
linked from [ytree's sample collection](https://ytree.readthedocs.io/en/latest/Data.html)
is a 494,430,975-byte file. Its original converter metadata identifies the
Uchuu `U2000/trees/00000148.tree` source, with `h=0.6774`, `Omega_M=0.3089`
and `Omega_L=0.6911`. The index contains 50,000 forests, 68,081 trees and
3,164,485 halo rows.

A bounded HTTP range extraction selected **ForestID `89740984`**, starting
at original file-global halo offset **178** and containing **85 halos / 2
trees**. Fourteen original columns were retained, including IDs, descendant
and host relations, epochs, `Mvir`, `Rvir`, `rs`, `mmp`, snapshot numbers and
the available forest-local pointers. The two root trees were:

| TreeRootID | Halo rows | CT-mmp main-branch nodes |
| --- | --- | --- |
| `89740984` | 22 | 22 |
| `90050716` | 63 | 38 |

The selected source arrays were unchanged. Only `ForestInfo` and `TreeInfo`
file-global offsets and file counts were rebased for the local subset, with
the original offset retained in its extraction metadata. All source columns
matched exactly after reader conversion and native storage. Canonical mass
`Mvir/0.6774` and physical radius `a*Rvir/(1000*0.6774)` matched their explicit
conversion references exactly. Forest loading, individual-tree selection,
main-branch traversal, source-pointer checks and native NPZ round trips passed.

This historical sample revealed two format details now covered by regressions:

- Cosmology can reside only in the retained `Consistent Trees_metadata`
  header. The reader uses that header when `simulation_params` is absent and
  checks agreement when both are available.
- `Snap_idx` was stored as float64 by an old converter. Exactly integral
  snapshot values in the explicitly safe range are accepted and converted to
  a canonical integer snapshot column. Halo and link IDs continue to require
  exact integer storage.

The locally extracted subset was 58,552 bytes with SHA-256
`cba00a159aed3f422057d87eb0dd421b8eeee7857895c6afcf99cd72ead51b61`.
The source packs each complete column into one compressed chunk. The bounded
inspection used 16,646,144 unique source bytes, including initial exploration;
the final extraction decompressed only the required gzip/deflate prefixes.
The decoded ID prefix was cross-checked with h5py's independently decoded ID
slice. The application reader itself uses standard h5py for local files.

These data are format-verification evidence and remain outside the repository.
CI uses small independently constructed fixtures with precise expected
semantics. This checks a real Uchuu-derived forest, together with the supported
layout variations; it is separate from a scan of every public release shard
or an ensemble-accuracy validation of generated trees.

With the public files downloaded locally, the main compatibility checks can
be repeated directly:

```python
from itamae import ConsistentTreesReader, UchuuHDF5Reader

forest = UchuuHDF5Reader("forest_0.h5").read_forest(89740984)
assert len(forest) == 85
assert list(forest.root_ids) == [89740984, 90050716]

reader = ConsistentTreesReader("locations.dat")
n_forests = n_trees = n_halos = 0
for forest in reader.iter_forests():
    n_forests += 1
    n_trees += len(forest.root_ids)
    n_halos += len(forest)
assert (n_forests, n_trees, n_halos) == (312, 327, 10405)
```

## Interpretation and remaining scientific work

The generator implements the uncalibrated binary construction reviewed in
[Parkinson, Cole & Helly (2008), Section 2.1, Eqs. (2)–(5)](https://arxiv.org/abs/0708.1382),
with numerical log-mass quadrature and an explicit finite unresolved cutoff.
Its exact mass partition and reproducible random draws do not establish an
exact match to the full EPS conditional distribution or an N-body catalogue.
Formation-time, main-progenitor, merger-rate and substructure statistics should
be compared over the intended mass/redshift domain before physical inference.

Imported trees preserve source masses even when finder boundaries and stripping
produce a nonconservative sum across snapshots. Resolution-limited leaves and
phantom records retain their source meaning. Small-scale prompt-cusp formation,
tidal survival and hierarchical annihilation luminosities are subsequent model
inputs, distinct from catalogue compatibility and graph traversal.
