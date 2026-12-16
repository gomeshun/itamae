# Physical model API

## Object ownership and evaluation

The object interface separates three stages of a numerical calculation.

| Stage | Inputs | Result |
| --- | --- | --- |
| Construction | Physical prescriptions and numerical providers | A reusable scientific model |
| `compile(...)` | Physical domain, accuracy target, fixed external conditions | A new model owning reusable numerical work |
| Evaluation | Query coordinates or an incoming number measure | Values or a population snapshot |

`MassVariance.compile` and `SubhaloEvolutionModel.compile` implement the
precomputation stage. Direct evaluation works immediately after construction.
The cosmology and spectrum facades evaluate their selected providers directly;
they do not add empty compilation steps. Compilation currently means numerical
tabulation and interpolation, independently of any future machine-code JIT.

The package's recommended imports are available from `itamae`. Numerical
primitives also remain in their focused subpackages. The implementation builds
on the existing finite-band variance integrator, ODE controller, NFW primitives,
and weighted catalogue, while using the physical objects as the public workflow.

## Cosmology and power

`CosmologyParameters` is immutable. `Planck18Parameters` and the corresponding
`Planck18` instance use the Planck 2018 TT,TE,EE+lowE+lensing+BAO choice, following
the documented Colossus preset rounding. The exact numbers and scientific
references are recorded in `cosmology/model.py`.

`Cosmology(parameters, background_backend=..., perturbation_backend=...)`
separates background functions from power-spectrum production. A combined
provider can be passed through `backend=`. Background parameters are checked
against the selected parameter object; a tagged spectrum must carry the same
parameter identity.

The available background implementations are `NativeFlatLCDM` and optional
`ColossusCosmology`. The native background describes matter plus Lambda and
uses its documented growth approximation. `ColossusLinearPower` supplies an
explicitly selected analytic transfer model. Its separate Colossus object
avoids changing the global current cosmology. Power is normalized to the
specified `sigma8`. Its CMB temperature and relativistic-species defaults are
included in the spectrum identity. These approximations are part of the
calculation provenance.

A further perturbation provider implements
`power_spectrum(parameters) -> PowerSpectrum`. A CAMB/CLASS implementation
can satisfy this contract with canonical units and a parameter-complete
identity; this change does not ship CAMB/CLASS adapters or import those packages.

`PowerSpectrum(evaluator, identifier=..., ...)` represents `P(k, z)`, with
comoving `k` in Mpc^-1 and power in Mpc^3. Scalar and array inputs broadcast.
Scale-dependent growth can be implemented directly in `evaluator(k, z)`.
`PowerSpectrum.from_reference` explicitly selects `P(k,z)=D(z)**2 P(k,0)` and
requires `D(0)=1`. It inherits the reference spectrum's cosmology identity;
an explicitly supplied identity must agree with a tagged reference.
`with_power_ratio` multiplies by an already squared
`P_modified/P_base`; its ratio is applied exactly once.

The Colossus conversions are numerical `k_colossus=k/h`,
`P_canonical=P_colossus/h**3`, and
`rho_canonical=rho_colossus*1e9*h**2`. The latter fixes the missing h-squared
conversion in the previous density wrapper. Optional backend tests check
canonical densities and power against the provider's own documented units.

## A mass variance is one function

`MassVariance(M,z)` returns dimensionless `S(M,z)=sigma(M,z)**2`.
`rms(M,z)` returns its square root. Every derivative refers to S:

| Call | Quantity | Units |
| --- | --- | --- |
| `variance(M,z)` | S | dimensionless |
| `variance.rms(M,z)` | sigma | dimensionless |
| `variance.derivative(M,z,wrt="mass")` | dS/dM at fixed z | Msun^-1 |
| `variance.derivative(M,z,wrt="ln_mass")` | dS/dln M at fixed z | dimensionless |
| `variance.derivative(M,z,wrt="redshift")` | dS/dz at fixed M | dimensionless |

Physical inputs are `power`, `window`, and `mass_radius`. The numerical
representation is `evaluator`. `MeanDensityMassRadius` uses the present mean
density to assign comoving radius `R=(3M/(4 pi rho_mean))**(1/3)`; its
`filter_scale` explicitly controls the window argument `kR/c`.

`QuadratureVarianceEvaluator` reuses `IntegratedVarianceModel` at each
requested redshift, so the two-coordinate power can be nonseparable. Sharp-k
derivatives use the existing analytic moving-boundary expression. A
`CallableVarianceEvaluator` supplies an analytic/external S and its two
partial derivatives, keeping the same public interface.

`compile(domain=MassRedshiftDomain(...), accuracy=...)` constructs a bounded
interpolant in ln M and z. Strictly positive tables interpolate ln S. Tables
containing zeros interpolate sqrt(S) and square the interpolant, preserving
nonnegative variance. Values and derivatives come from the same transformed
spline through the chain rule. When all sampled redshift slices are
nonincreasing in mass, limited cubic control differences preserve that
ordering inside each cell and between redshifts. Equal-mass-variance
intervals remain flat wherever all interpolated differences are zero.
Nonmonotone input grids are not forced into this shape; EPS still checks its
own ordering assumptions. Approximation to source values and derivatives
remains subject to the declared finite numerical checks. Grid nodes and two interior offsets
in every cell are compared with the source evaluator; values, dS/dln M and
dS/dz have separately reported checks. A single-epoch table interpolates
mass only, and explicitly delegates its redshift derivative to the source.

Every evaluation checks the compiled physical dependencies and domain against
the owning model, as well as the source evaluator's current identity. Changes
to power, window, mass-radius relation, cosmology identity, or compilation
domain require a fresh table compiled from the intended source model.

Interpolation targets describe agreement with this direct numerical reference.
The integration band, quadrature resolution, power model, and physical window
remain separate sources of approximation. Increasing interpolation resolution
alone does not validate the finite-k integration range.

## EPS and incoming number measures

`ExtendedPressSchechter(variance, barrier, first_crossing=...,
accretion_model=...)` uses a common reference variance `S(M,0)` and a
reference-epoch barrier, conventionally `omega(z)=delta_c/D(z)`. The default
`MarkovFirstCrossing` supplies the constant-barrier Markov conditional density.
The conditional progenitor abundance is

```math
\frac{dN}{d\ln m}
=\frac{M}{m}\,
  f\bigl(S(m,0)-S(M,0),\omega(z)-\omega(z_0)\bigr)
  \left|\frac{dS(m,0)}{d\ln m}\right|.
```

The source formula is Lacey & Cole (1993), Eq. (2.15),
[doi:10.1093/mnras/262.3.627](https://doi.org/10.1093/mnras/262.3.627).
The same-epoch limit is a delta measure and is outside the continuous-density
method. Markov, constant-barrier statistics are an explicit approximation;
changing the window alone does not supply non-Markov cross-scale correlations.

A progenitor population at one epoch and a rate of distinct accretion events
are different physical inputs. The selected `accretion_model` therefore
implements

```python
accretion_model(eps, mass, redshift, host_history)  # dN_acc / dln(mass) / dz
```

`eps.subhalo_accretion_history(...)` integrates this explicitly selected rate
over logarithmic-mass/redshift cells. Gaussian quadrature includes both cell
widths exactly once. A rate per cosmic time must be converted with `|dt/dz|`
by its provider. No implicit Yang fit or unique EPS-to-infall mapping is chosen.

`HostMassHistory` stores the host's positive masses in Msun on an increasing
redshift grid, interpolating ln M linearly. It carries the cosmology identity
and mass convention. Host coordinates and masses are immutable, and its
content identity includes the interpolation convention.

`SubhaloAccretionHistory` is the incoming measure
`sum_i weight_i delta_(mass_i,z_i)`. Its `mass`, `redshift`, and `weights`
arrays are immutable; optional concentration values already assigned by
the source are aligned with these nodes. `from_density` constructs this
measure by quadrature. `with_weights` constructs another source sharing the
same physical nodes and host. Its weights sum to an expected number.

## Evolution and reusable host conditions

`SubhaloEvolutionModel` receives fixed `cosmology`, `initial_structure`,
`concentration`, `mass_loss`, `profile_evolution`, `disruption`, and `solver`
components. The physical prescriptions needed for a calculation are explicit.
`evolve(history,z=...)` receives the incoming measure, and returns a
`SubhaloPopulation` at one redshift. Nodes accreted at smaller redshift than
the requested snapshot have yet to arrive and are excluded from that snapshot.

The supplied `CharacteristicSolver` integrates independent bound masses using
the existing `solve_evolution` controller. Its physical derivative contract is

```python
mass_loss(current_mass, redshift, host_mass, cosmology)  # dln(m)/dz >= 0
```

Integration proceeds from larger accretion redshift to smaller output
redshift, so a positive derivative describes decreasing mass with time.
It integrates the log of retained mass fraction to preserve positive mass.
`PowerLawMassLoss(rate, exponent)` is an explicit mathematical family with
user-selected coefficients, not an automatically adopted tidal calibration.

This solver's mass law is independent of concentration and population
abundance. Initial structure and endpoint profile evolution are separate
components. `NFWInitialStructure` uses M200c at accretion.
`HomologousProfileEvolution` explicitly assumes constant scale density and
radii scaling as the cube root of retained mass fraction. It is an available
controlled comparison, rather than a calibrated tidal track. A general
path-dependent SIDM model needs additional internal state and a suitable solver.

`compile(host_history=host, domain=EvolutionDomain(...), accuracy=...)`
tabulates log mass retention on incoming log-mass/redshift coordinates for
each declared output epoch. A withheld direct ODE comparison samples cell
centers and edge midpoints, refining the grid until the requested comparison
passes or the refinement budget is exhausted. The comparison concerns retained
mass fraction; its absolute tolerance is dimensionless.

The tables contain the response, while incoming expected counts stay in
`evolve` calls. This supports reuse across both changed weights and different
incoming coordinates within the compiled domain. Initial structure and
disruption are evaluated per source; each selected statistical factor enters
the final weight once. Concentration is supplied either by the source or by
the evolution model, with an explicit error for conflicting ownership.

Compiled reuse checks the host, cosmology, mass-law state, solver settings,
incoming bounds, and output epoch. Mutable mass laws expose `state_key()`
containing all coefficients and captured physical dependencies. A callback's
memory address or label alone does not establish this identity.

Custom solvers can declare their numerical identity through `identifier` or
`state_key()`. Result provenance uses the explicit identifier when available
and the dependency key for a solver exposing only `state_key()`. Array-valued
state keys retain the original logical shape, including scalar arrays; byte
order and memory layout are normalized for reproducible reuse.

The source-independent response assumes independent evolution under fixed
external conditions. Population-dependent host response or subhalo-subhalo
coupling requires a different solver; reweighting one fixed response would
then represent a different approximation.

## Population statistics and observables

`SubhaloPopulation` wraps the existing `WeightedSubhaloCatalog` at one output
redshift. It retains named weight factors, structural columns, and provenance.
Weight factors are normalized to float64 before becoming immutable; physical
columns retain their supplied dtypes, including boolean survival flags.
The fundamental operation is `integrate(observable)=sum_i w_i O_i`.
`total_number` is `integrate(1)`; it is generally different from the number
of quadrature nodes.

`histogram` and `histogram2d` return expected counts and physical bin edges.
`mass_function(...,logarithm="ln")` divides counts by natural log mass width;
`"log10"` uses decades. `vmax_rmax_distribution` returns a joint count grid,
or a density in explicitly selected logarithmic coordinates.
`marginalize(keep=[...])` projects to selected coordinates while preserving
all expected-count weights. Plotting libraries consume these numerical arrays.

`sample(rng)` supplies an independent Poisson realization with an explicitly
provided NumPy generator. One-point intensity data do not specify correlated
merger-tree realizations. Additional observables require the corresponding
state: spatial statistics need orbital coordinates, and annihilation-related
observables need an explicit density/profile model and geometry.

## Accuracy, provenance, and development scope

`AccuracyTarget` compares `abs(actual-reference)` against
`atol+rtol*abs(reference)`, with a separate derivative budget.
`AccuracyReport` records the reference method, sample count and largest
observed scaled errors. These empirical reports are distinct from formal
error bounds over every point in a domain.

Physical model identities are recorded separately from solver and compiled
domain metadata. Replacing a physical parameter creates a new model or
changes its declared state key; the old response then fails its reuse check.
Domain extension is an explicit new compile request. There is no hidden
expensive automatic recompilation during evaluation.

This change implements the object workflow and actual reusable numerical
representations. It keeps the library's scientific building blocks, and
updates the recommended API without adding compatibility aliases for the
discarded `SigmaMz`, `SubhaloPopulationModel`, or `SubhaloPopulationMap` names.
SASHIMI-specific fitted laws remain provider choices. Additional orbital,
hierarchical, or population-coupled solvers can build on these explicit
boundaries as their physical state requirements are implemented.
