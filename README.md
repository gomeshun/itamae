# ITAMAE

**Integrated Toolkit for Analytical Merger-tree And Evolution**

ITAMAE provides physical model objects and reusable numerical calculations for
the [SASHIMI](https://github.com/gomeshun/sashimi-c) family. Its scientific
workflow connects cosmology, density variance, merger trees, accretion, subhalo
evolution, and observable population statistics.

This is a development library. The `0.3.0a1` object API is the recommended
entry point; physical definitions, numerical accuracy, and a coherent design
guide API changes. The distribution is **`sashimi-itamae`** and the import is
**`itamae`**.

## Model objects

| Object | Scientific role |
| --- | --- |
| `Cosmology` | Fixed parameters with independently selected background and power capabilities |
| `PowerSpectrum` | Linear density spectrum `P(k, z)` in comoving canonical units |
| `MassVariance` | `S(M, z) = sigma(M, z)**2` and derivatives of this same function |
| `ExtendedPressSchechter` | Conditional progenitor statistics and an explicit model of infall |
| `EPSMergerTreeGenerator` | Seeded binary EPS realizations with explicit mass resolution and unresolved budgets |
| `AccretionTreeGenerator` | Minimal assembly realizations of a supplied accretion history, with explicit count sampling |
| `MergerTree` / `MergerForest` | Resolved halo ancestry and separate host/subhalo membership |
| `ConsistentTreesReader` / `UchuuHDF5Reader` | Shin-Uchuu ASCII and Uchuu HDF5 input with canonical units |
| `HostMassHistory` | A fixed host's mass evolution |
| `SubhaloAccretionHistory` | Incoming expected counts or resolved event counts, with an associated host trajectory |
| `SubhaloEvolutionModel` | Fixed physical prescriptions and solver, applied to different sources |
| `SubhaloPopulation` | A snapshot number measure with mass functions and joint histograms |

Physical models and numerical providers are constructor inputs. An explicit
`compile(...)` on a variance or evolution model returns a new object containing
reusable work. Evaluation points and incoming histories are method inputs.

The [object API guide](docs/model-api.md) describes the contracts, physical
assumptions, and how to implement additional providers.

## Install and check

From a checkout of the branch being reviewed:

```bash
python -m pip install -e .
```

Optional Colossus, Astropy and HDF5 capabilities are available with
`python -m pip install -e '.[full]'`. Development checks use the locked
environment:

```bash
uv sync --locked --all-extras --group dev
uv run ruff check .
uv run ruff format --check .
uv run mypy src/itamae --ignore-missing-imports
uv run pytest
uv run python scripts/model_workflow.py
uv run python scripts/merger_tree_workflow.py
uv run python scripts/tree_accretion_workflow.py
```

## Reuse one evolution model

This example uses explicitly selected, controlled mass-loss and homologous
profile prescriptions. SASHIMI variants supply their calibrated concentration,
stripping, structural evolution, and disruption laws through these interfaces.

```python
import numpy as np

from itamae import (
    AccuracyTarget, CharacteristicSolver, ConstantConcentration,
    EvolutionDomain, HomologousProfileEvolution, HostMassHistory,
    NFWInitialStructure, Planck18, PowerLawMassLoss,
    SubhaloAccretionHistory, SubhaloEvolutionModel,
)

host = HostMassHistory(
    redshift=[0.0, 1.0, 3.0, 5.0],
    mass=[1e12, 7e11, 3e11, 1e11],
    cosmology_identifier=Planck18.identifier,
)
history = SubhaloAccretionHistory(
    mass=[1e7, 1e8, 1e9], redshift=[1.0, 2.0, 4.0],
    weights=[12.0, 3.0, 1.0], host_history=host,
)
model = SubhaloEvolutionModel(
    cosmology=Planck18,
    initial_structure=NFWInitialStructure(),
    concentration=ConstantConcentration(10.0),
    mass_loss=PowerLawMassLoss(rate=0.2, exponent=0.1),
    profile_evolution=HomologousProfileEvolution(),
    solver=CharacteristicSolver(),
)
prepared = model.compile(
    host_history=host,
    domain=EvolutionDomain(
        mass=(1e6, 1e10), accretion_redshift=(0.0, 5.0),
        target_redshifts=(0.0,),
    ),
    accuracy=AccuracyTarget(rtol=1e-3),
)
population = prepared.evolve(history, z=0.0)
reweighted = prepared.evolve(history.with_weights(2 * history.weights), z=0.0)
assert np.isclose(reweighted.total_number, 2 * population.total_number)

dndlnm, mass_edges = population.mass_function(np.geomspace(1e5, 1e10, 31))
counts, vmax_edges, rmax_edges = population.vmax_rmax_distribution(
    np.geomspace(0.01, 100.0, 31), np.geomspace(1e-6, 1.0, 31)
)
print(prepared.accuracy_report.as_dict())
```

Masses use Msun, radii use Mpc, and velocities use km/s. Source weights are
expected counts. Histograms return counts per bin; `mass_function` returns
`dN/dln(M)` by default, with an explicit `logarithm="log10"` alternative.

## Cosmology and density variance

`Planck18` is a `Cosmology` instance. `Planck18Parameters` identifies the
Planck 2018 TT,TE,EE+lowE+lensing+BAO choice, with the documented Colossus
rounding. Its native background uses a flat matter-plus-Lambda approximation.
Select the power capability independently:

```python
from itamae import (
    ColossusLinearPower, Cosmology, MassRedshiftDomain,
    Planck18Parameters, QuadratureVarianceEvaluator, SharpKWindow,
)

cosmology = Cosmology(
    Planck18Parameters,
    perturbation_backend=ColossusLinearPower(model="eisenstein98"),
)
variance = cosmology.mass_variance(
    window=SharpKWindow(),
    evaluator=QuadratureVarianceEvaluator(k_min=1e-5, k_max=1e4),
)
S = variance(1e8, z=1.0)
sigma = variance.rms(1e8, z=1.0)
dS_dlnm = variance.derivative(1e8, z=1.0, wrt="ln_mass")
prepared_variance = variance.compile(
    domain=MassRedshiftDomain(1e6, 1e12, z_min=0.0, z_max=3.0),
    accuracy=AccuracyTarget(rtol=1e-3, derivative_rtol=1e-2),
)
```

The integration uses the explicitly selected window and mass assignment.
Colossus supplies its analytic transfer approximation, normalized by `sigma8`.
A two-coordinate `PowerSpectrum` may have scale-dependent growth.
`with_power_ratio` applies the power ratio once; an amplitude transfer function
must be squared by its provider.

## Merger trees

The [merger-tree guide](docs/merger-trees.md) covers stochastic generation,
Uchuu/Shin-Uchuu input, conversion to and from accretion histories, scientific
conventions and native storage.

```python
from itamae import ConsistentTreesReader, EPSMergerTreeGenerator, UchuuHDF5Reader

# eps is an ExtendedPressSchechter instance with a Markov first-crossing law.
generator = EPSMergerTreeGenerator(
    eps, mass_resolution=1e8, minimum_mass=1e5,
)
tree = generator.generate(1e12, redshifts=[0, 0.5, 1, 2, 4], rng=2026)
tree.to_npz("my_tree.npz")

# Read local catalogue files; iteration loads one forest/tree at a time.
uchuu = UchuuHDF5Reader("mergertree_0.h5")  # requires .[trees] or .[full]
forest = next(uchuu.iter_forests())
shin = ConsistentTreesReader("00000148.tree")
simulation_tree = next(shin.iter_trees())
```

The generator implements an explicitly uncalibrated binary EPS prescription.
Its numerical settings, mass cutoff and initial RNG state accompany each
realization. Readers retain original columns and metadata while converting
mass to Msun and comoving source radii to physical Mpc. Original `mmp` flags
and mass-based main-branch choices remain distinct. Resolved ancestry supports
future hierarchical boost and prompt-cusp models, with those physical
prescriptions supplied separately.

For a forest containing the host and its satellite tracks:

```python
from itamae import AccretionTreeGenerator

history = forest.subhalo_accretion_history(
    root_id, definition="first_infall", selection="main_progenitor",
    cosmology_identifier=cosmology.identifier,
)
# Keep measured net mass changes, including stripping/finder-boundary changes.
assembly = AccretionTreeGenerator(
    sampling="counts", mass_budget="record_exchange",
).generate(history)
recovered = assembly.subhalo_accretion_history(
    definition="branch_merger", selection="main_progenitor",
)
```

First-infall extraction follows direct host membership and retains one count
per observed entry. Reverse generation builds the host main branch and one
incoming leaf per realized event, preserving their masses and epochs. This
minimal assembly prescription supplies the missing topology explicitly.
Choose `sampling="poisson"` with an RNG for expected-count histories, or
`sampling="counts"` for exact integral counts. The guide explains membership
censoring, signed mass budgets, and the requirement for a later host epoch
after each incoming event. A [controlled executable example](scripts/tree_accretion_workflow.py)
also connects the extracted history to population evolution and histograms.

## Precomputation contracts

- `compile` performs numerical preparation such as tabulation and interpolation.
  It returns a new object with the same evaluation API; the original remains
  directly usable.
- A compiled evolution response fixes the host history, cosmology, mass law,
  solver, incoming domain, and output epochs. Sources can vary their coordinates
  and weights within that domain.
- Compiled objects reject changed dependencies and queries outside their
  coverage. Mutable physical providers expose complete `state_key()` values;
  fixed providers supply stable physical identifiers.
- `AccuracyReport` records finite comparisons against direct computation.
  Interpolation targets, ODE/quadrature controls, and physical calibration have
  separate meanings.

The current high-level evolution solver follows independent bound-mass
characteristics with endpoint profile prescriptions. Orbit-dependent,
population-coupled and path-dependent internal evolution use additional state
and solver implementations. Existing numerical primitives, including the
[Picard solver](docs/picard-mass-loss.md), remain available as building blocks.

## Scientific documentation

- [Object API and extension contracts](docs/model-api.md)
- [Executable workflow](scripts/model_workflow.py)
- [Numerical validation of this API](docs/model-api-validation.md)
- [Merger trees and Uchuu/Shin-Uchuu formats](docs/merger-trees.md)
- [Merger-tree validation](docs/merger-tree-validation.md)
- [Merger-tree workflow](scripts/merger_tree_workflow.py)
- [Tree/accretion/evolution workflow](scripts/tree_accretion_workflow.py)
- [Cosmology/profile/orbit notebook](notebooks/usage_walkthrough.ipynb)
- [Canonical units](docs/canonical-units.md)
- [Sharp-k integration](docs/sharp-k-integration.md)
- [Cache identities](docs/cache-contract.md)
- [Calculation provenance](docs/calculation-provenance.md)
- [Shared numerical executor](docs/execution-contract.md)

## Development and attribution

Implementation PRs target `itamae-migration`; the migration umbrella targets
`main`. Each SASHIMI variant owns its physical prescriptions and calibrations.
Historical regression material retains its recorded source identity. See
[AGENTS.md](AGENTS.md) for scientific documentation requirements.

Use [CITATION.cff](CITATION.cff) and record the exact version and source revision
used for a calculation. Cite the publications associated with the selected
physical prescriptions. ITAMAE retains its existing [MIT license](LICENSE).
