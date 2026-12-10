# Merger trees: generation and Uchuu/Shin-Uchuu input

ITAMAE separates a **realization of halo ancestry** from an **expected-count
accretion measure**. A `MergerTree` contains resolved halo records connected
through time. `SubhaloAccretionHistory` contains weighted incoming subhalo
events for a population calculation. A physical infall prescription connects
these descriptions; temporal progenitors alone do not specify infall events.

This implementation builds on the object API in PR #32. The selected owner
baseline is `gomeshun/itamae` commit
`9932996c5604ffa75ecdfb95190244d9f0b1ba08`. It is the owner development branch,
with no claim of an author-upstream SASHIMI baseline.

## Two relations, two containers

| Object or field | Meaning |
| --- | --- |
| `MergerTree` | All resolved temporal ancestors of a single terminal descendant |
| `MergerForest` | One or more temporal trees, including host relations between trees |
| `halo_id` | Exact, nonnegative signed 64-bit identifier |
| `descendant_id` | Later halo ID, with `-1` marking a terminal root |
| `host_id` | Immediate host at the same epoch, with `-1` for a distinct halo |
| `top_host_id` | Outermost host at the same epoch; records sub-subhalo membership |
| `main_progenitor` | Source designation, retained separately from mass-based selection |

Halo IDs remain integers throughout ASCII parsing, HDF5 reading, graph
navigation and native storage. Values above `2**53` retain their precision.
IDs and LHaloTree row indices have distinct meanings.

The containers validate unique IDs, resolved temporal links, increasing scale
factor along descendant links, and acyclic same-epoch host relations. A tree
extracted from a forest preserves host IDs outside that tree; inspect
`external_host_ids` to identify those references. This is essential when a
surviving satellite and its host have separate terminal descendant trees.

Arrays and nested provenance are immutable copies. All source columns can be
retained under `source_*` names. An N-body catalogue can have mass loss,
changing halo boundaries and overlapping host/subhalo masses, so mass
conservation is an algorithm-specific property of generated trees, rather
than a universal constraint on imported graphs.

### Navigation and host histories

```python
# forest is obtained from a reader, or constructed from aligned columns.
root_id = int(forest.root_ids[0])
tree = forest.tree(root_id)
earlier_ids = tree.progenitors(root_id)
branch = tree.main_branch(selection="most_massive")
row = tree.row(int(branch[-1]))
resolved_starts = tree.leaf_ids

# Follow the catalogue's mmp definition when that choice is desired.
source_branch = tree.main_branch(selection="main_progenitor")

# The cosmology identity must be supplied when the catalogue has no model ID.
host = tree.host_mass_history(cosmology_identifier=cosmology.identifier)
```

`main_branch` returns IDs from the later halo towards the earlier resolved
record. `most_massive` chooses the largest immediate progenitor mass at each
step, with an exact-ID tie break. `main_progenitor` follows the source flags
and requires a unique marked progenitor wherever the branch continues.
The source flag and the HDF5 `FirstProgenitor` index may use different
conventions; the reader preserves both.

`host_mass_history` returns Msun masses at increasing redshift, carrying the
tree's mass definition through to `HostMassHistory`. Selecting `Mvir` on input
produces a `vir` history. An evolution model requiring `200c` should receive
a tree read from the actual `M200c` column, or masses transformed using an
explicit structural model. A change of unit alone leaves the overdensity
definition unchanged.

## Confirmed publisher formats

The [official DR1 merger-tree documentation][uchuu-trees] describes HDF5
catalogues for Uchuu and the original ASCII Consistent Trees catalogues for
Shin-Uchuu. Both readers use this documented family of formats.

| Product | On-disk representation | ITAMAE reader |
| --- | --- | --- |
| Uchuu DR1 trees | `Forests/<property>` datasets, the default structure of arrays | `UchuuHDF5Reader` |
| Alternative uchuutools output | Compound `Forests/halos` dataset, an array of structures | `UchuuHDF5Reader` |
| uchuutools container | `File0`, `File1`, … external links to data-file roots | `UchuuHDF5Reader` |
| Shin-Uchuu parallel Consistent Trees | `.tree` ASCII, with `.forest` and `.loc` indexes | `ConsistentTreesReader` |
| Standard Consistent Trees | `tree_*.dat` ASCII with `#tree` blocks | `ConsistentTreesReader` |

The HDF5 schema was checked against the publisher's
[uchuutools documentation][uchuu-format] and source at
[`8b8726deb12fb4c4f60caf4c50034b1d211a06d7`][uchuu-source].
`ForestInfo` contains `ForestID`, `ForestHalosOffset`, `ForestNhalos` and
`ForestNtrees`; `TreeInfo` includes `ForestID`, `TreeRootID`,
`TreeHalosOffset` and `TreeNhalos`. These offsets are **file-global row
indices**. Within a forest, the added LHaloTree pointers such as `Descendant`
are **forest-local row indices**. The original `id`, `desc_id`, `pid`, and
`upid` columns contain **halo identifiers**.

The official page's interval label `[0, nforests-1]` for halo pointers is a
typographical error: the pointer addresses a halo within the current forest,
so the relevant row range is `[0, ForestNhalos-1]`.

For ASCII input, the numbered column header determines field positions.
Integer tokens are parsed directly as integers. `.forest` maps tree root IDs
to forest IDs; `.loc` records file locations and byte offsets. Forest loading
uses those associations to retain host/subhalo relations across trees.

### Physical units and cosmology

The [official halo-catalogue documentation][uchuu-halos] gives the following
source conventions. The canonical columns use:

| Quantity | Source value | Canonical value |
| --- | --- | --- |
| Mass | `Mvir`, `M200c`, … in Msun/h | `mass = M_source / h`, in Msun |
| Radius | `Rvir`, `rs` in **comoving** kpc/h | `radius = a R_source / (1000 h)`, in physical Mpc |
| Position | `x`, `y`, `z` in comoving Mpc/h | `position_* = x_source / h`, in comoving Mpc |
| Velocity | `vx`, `vy`, `vz` in physical peculiar km/s | `velocity_*`, unchanged |
| Epoch | `scale = a` | `scale_factor = a`; derived redshift is `1/a - 1` |

Original `source_*` columns retain their original values and units. The
readers carry simulation/header metadata and use its value of `h` for unit
conversion. An explicit `h` fills missing metadata; a conflicting value is an
error. A cosmology identity supplied by the caller is a declaration that must
be consistent with the retained simulation parameters.

For older HDF5 exports, the retained ASCII header supplies cosmology when the
`simulation_params` group is absent. A historical floating-point `Snap_idx`
column is accepted only for exactly integral values in its explicitly safe
range. Halo/link IDs always require integer storage; the original snapshot
column is preserved alongside the canonical integer column.

The original [Uchuu/Shin-Uchuu suite][uchuu-overview] uses
`Omega_m=0.3089`, `Omega_Lambda=0.6911`, `h=0.6774`,
`Omega_b=0.0486`, `sigma8=0.8159`, `n_s=0.9667` (the published Planck 2015
choice). Keep that context when making a corresponding ITAMAE cosmology.
Other Uchuu products can have different cosmologies; the file's metadata
remains the input authority.

Install HDF5 support with:

```bash
python -m pip install -e '.[trees]'
```

ASCII reading, tree generation and native NPZ storage use the core NumPy/SciPy
dependencies. The `full` extra includes HDF5 support as well.

### Read local catalogues

```python
from itamae import ConsistentTreesReader, UchuuHDF5Reader

reader = UchuuHDF5Reader("mergertree_0.h5", mass_field="Mvir")
forest = next(reader.iter_forests(fields=[]))
tree = forest.tree(int(forest.root_ids[0]))

# A container file can be restricted to a particular linked shard.
reader = UchuuHDF5Reader("mergertree.h5", mass_field="M200c")
forest = next(reader.iter_forests(file_index=0))

# Parallel Consistent Trees sidecars are discovered alongside the data file.
reader = ConsistentTreesReader("00000148.tree")
tree = next(reader.iter_trees())
forest = next(reader.iter_forests())  # requires the .forest membership sidecar

# Standard catalogues can use forests.list and locations.dat across shards.
reader = ConsistentTreesReader("locations.dat", forests_path="forests.list")
forest = next(reader.iter_forests())
```

HDF5 `fields=None` preserves all original properties. `fields=[]` requests the
required topology and canonical structural fields, with optional additional
source names supplied as a list. Methods also accept an exact `forest_id` or
`root_id` for direct selection. HDF5 ID lookup scans index tables in bounded
chunks. Reading a single tree loads its containing forest first, validates
forest-local pointers, and then extracts that temporal genealogy.

`radius` always carries the original `Rvir` quantity in physical Mpc, including
when `mass_field="M200c"` selects a different canonical mass. Use the retained
`source_*` fields and their definitions to pair masses with their corresponding
overdensity radii. `scale_radius` carries `rs` in physical Mpc.

## Statistical generation

`EPSMergerTreeGenerator` fixes the EPS model, mass resolution and numerical
solver at construction. `.generate(...)` receives the root mass, requested
redshifts and random-number generator. It returns a single correlated tree
realization, rather than a quadrature measure of expected counts.

```python
from itamae import BinarySplitSolver, EPSMergerTreeGenerator

# eps supplies the existing variance and collapse barrier.
generator = EPSMergerTreeGenerator(
    eps,
    mass_resolution=1e8,   # Msun, minimum resolved halo
    minimum_mass=1e5,      # Msun, lower limit of the smooth-rate integral
    solver=BinarySplitSolver(
        max_split_probability=0.05,
        max_accretion_fraction=0.01,
        max_barrier_fraction=0.1,
        mass_grid_size=257,
    ),
)
tree = generator.generate(1e12, [0.0, 0.5, 1.0, 2.0, 4.0], rng=2026)
host = tree.host_mass_history()  # inherits a known EPS cosmology identity
```

The complete [executable example](../scripts/merger_tree_workflow.py) defines
its cosmology and analytic variance, generates a tree, checks the mass budget,
extracts a host history, and verifies native storage. Running it requires only
the core installation.

The initial implementation follows the **uncalibrated binary EPS construction**
described in [Parkinson, Cole & Helly (2008), Section 2.1, Eqs. (2)–(5)][pch].
With `S(m)=S(m,z=0)` and `omega(z)` in the same reference-epoch convention,
the instantaneous number rate per logarithmic progenitor mass and barrier
increment is

\[
 q(m\mid M) = \frac{M}{m}\,
 \frac{|dS(m)/d\ln m|}{\sqrt{2\pi}\,[S(m)-S(M)]^{3/2}}.
\]

Small positive steps in `omega` control the probability of a binary split.
The resolved secondary mass is drawn over the interval between the mass
resolution and half the parent mass. The complementary progenitor and the
smooth unresolved component satisfy the parent mass budget. Internal
adaptive steps are distinct from the output snapshot grid.

The output's `unresolved_accretion_mass` at a parent closes its budget against
all resolved immediate progenitors at the next requested earlier snapshot.
It includes smooth accretion and fragments that fell below the mass resolution
during that interval. Nodes on the earliest requested snapshot have
`boundary=True`; their still-earlier budget is unassigned and the column is
zero. Resolution-limited leaves before that snapshot carry the entire
unresolved parent budget. Intermediate binary events are integrated internally;
the returned graph has nodes on the requested output epochs.

The smooth component integrates a mass-weighted rate from an explicit
`minimum_mass` up to `mass_resolution`. Specifying this lower boundary makes
the variance domain and low-mass assumption reviewable, including when the
variance is compiled on a bounded mass interval. The contribution below
`minimum_mass` lies outside this prescription. Numerical probability,
quadrature and step controls establish numerical behavior for this algorithm;
they do not bound uncertainty from its binary approximation or its low-mass
cutoff.

The generator requires the existing constant-barrier `MarkovFirstCrossing`
model and a suitable decreasing `S(M,0)`. Other first-crossing prescriptions
need their own compatible sampling algorithm. The binary construction's
symmetry differs from the general EPS conditional mass function; the PCH
paper explicitly discusses this distinction. Its later Millennium-calibrated
correction is a separate model choice. This implementation has no calibration
claim against Uchuu or Shin-Uchuu.

## Native storage

```python
tree.to_npz("my_tree.npz")
restored = MergerTree.from_npz("my_tree.npz")
```

The versioned native archive stores typed arrays, a finite JSON manifest,
mass definition, cosmology identity, generator/reader provenance and container
kind. It preserves IDs above `2**53`. Loading uses `allow_pickle=False` and
revalidates the graph. An atomic replacement completes a successful save.
This is ITAMAE's own archive format; the reader preserves the source-catalogue
context independently of the native container format.

## Use for substructure, boost and prompt cusps

The implementation provides the resolved topology and metadata needed to
build subsequent physical models:

- Descendant and progenitor edges preserve the assembly genealogy.
- Host and ultimate-host IDs retain subhalo and sub-subhalo membership at a
  snapshot, including references between different terminal trees.
- Main branches provide resolved mass assembly histories; optional catalogue
  structure fields preserve measured radii and velocities.
- `leaf_ids` identifies the earliest **resolved records on branches**.
  Mass and snapshot resolution, and any phantom/interpolated records, remain
  part of the source provenance.

A boost calculation additionally specifies density profiles, internal
evolution, disruption and a rule for combining nested luminosities without
double counting. A prompt-cusp calculation additionally supplies the
small-scale initial conditions or a physically justified first-collapse
prescription. The first resolved tree record is a resolution-dependent
observation, not a universal first-collapse event. These physical layers
can consume the common tree representation as they are implemented.

## Validation and sources

The [validation record](merger-tree-validation.md) distinguishes synthetic
schema tests, publisher-format sample checks, numerical identities and
physical calibration. It records the exact owner baseline and the limits
of each comparison.

[uchuu-trees]: https://skiesanduniverses.org/Simulations/Uchuu/MergerTrees/
[uchuu-format]: https://uchuutools.readthedocs.io/en/latest/user/data_formats.html
[uchuu-source]: https://github.com/UchuuProject/uchuutools/blob/8b8726deb12fb4c4f60caf4c50034b1d211a06d7/docs/source/user/data_formats.rst
[uchuu-halos]: https://skiesanduniverses.org/Simulations/Uchuu/HaloCatalogues/
[uchuu-overview]: https://skiesanduniverses.org/Simulations/Uchuu/
[pch]: https://arxiv.org/abs/0708.1382
