# Object API: validation and review

## Baseline and scope

This implementation is based on `gomeshun/itamae`'s `itamae-migration` revision
`05c3473381de637937c5355bd8f96c01eb8a7c91`. That is the selected owner baseline
for this shared library. Validation targets the physical-object API, numerical
response reuse, and the existing numerical building blocks it uses.

The baseline suite contained 343 tests. The initial object-API revision
`9932996c5604ffa75ecdfb95190244d9f0b1ba08` contained **391 tests**, all passing
locally in the repository's locked Python 3.12 environment. The 48
additional cases cover independent scientific references, explicit input
contracts, and the complete public workflow. Existing tests were retained;
the density-conversion explanation in `test_cosmology.py` was updated to point
to the new dedicated unit test.

## PR #32 review follow-up

The follow-up starts from the initial object-API revision above. Regression
cases were run against that revision before changing the implementation,
reproducing all six reviewed failure modes. The fixes preserve the physical
model API and make its declared identity and immutability contracts effective.

| Review | Protected behavior |
| --- | --- |
| [Reference-spectrum cosmology](https://github.com/gomeshun/itamae/pull/32#discussion_r4866569127) | Separable growth inherits a known cosmology; an explicitly conflicting tag raises before a mislabeled spectrum can reach variance construction |
| [Compiled-variance ownership](https://github.com/gomeshun/itamae/pull/32#discussion_r4866569180) | Values and derivatives validate the owning physics and domain as well as the original source state, including single-epoch redshift derivatives |
| [Dependency array shape](https://github.com/gomeshun/itamae/pull/32#discussion_r4866569240) | Zero-dimensional, one-dimensional and two-dimensional singleton arrays have distinct keys; equivalent byte orders and layouts share a key |
| [Custom solver identity](https://github.com/gomeshun/itamae/pull/32#discussion_r4866569279) | Solvers exposing only `state_key()` support both direct and compiled evolution, with their dependency key retained in population provenance |
| [Immutable population weights](https://github.com/gomeshun/itamae/pull/32#discussion_r4866569314) | Boolean, integer and floating-point factors become immutable after float64 normalization, including actual disruption survival factors; physical Boolean columns retain their dtype |
| [Zero-containing variance tables](https://github.com/gomeshun/itamae/pull/32#discussion_r4866569352) | Interpolating sqrt(S), then squaring, preserves nonnegative S; derivatives follow the same interpolant through the chain rule, with zero plateaus checked against explicit absolute budgets |

The interpolation checks remain empirical finite-sample comparisons against
the declared source, with independent analytic and finite-difference checks in
the regression suite. They cover both mass-only and mass-redshift tables.

The follow-up suite passes **429 tests** in the locked Python 3.12 environment,
adding 38 cases to the initial object-API suite. The existing scientific
assertions are retained, including the original varied-redshift reuse check.
Ruff lint and formatting checks pass for all 100 Python files, and mypy passes
for all 58 source files. The full suite includes the executable public workflow
and its count-conservation and direct-versus-compiled evolution checks.

The controlled quartic zero-plateau regression uses `rtol=1e-3`, `atol=1e-4`
for S and `derivative_rtol=1e-2`, `derivative_atol=1e-3` for its derivatives.
Its coarse four-node table must fail the accuracy target cleanly with no
refinements; allowing the default refinement budget must meet the target.
Off-grid values remain nonnegative, and finite differences of those returned
values agree with the exposed derivatives within `rtol=1e-6`, `atol=1e-9`.

## Scientific purpose of the added tests

| Tests | Independent reference or protected contract | Practical limit |
| --- | --- | --- |
| [Compilation contracts](../tests/test_compilation.py) | Mixed absolute/relative errors at zero, separate derivative budgets, explicit domains, changed physical dependency state | Provider authors must declare every mutable dependency |
| [Cosmology](../tests/test_cosmology_model.py) | Parameter agreement, canonical Colossus unit conversion, restoration of the original global object, independently integrated sigma8, actual variance compilation through z=0 | Native background and transfer approximations retain their documented physical limits |
| [Power](../tests/test_power_model.py) | Broadcast P(k,z) with scale-dependent growth; exactly one application of a power ratio; mutable provider identity | No calibration of arbitrary supplied transfer functions |
| [Variance](../tests/test_mass_variance_model.py) | Analytic finite-band integrals, analytic partial derivatives, value/derivative coherence, positive and zero spectra, direct-source call counts, stale-state rejection | Finite validation samples do not certify a uniform domain-wide bound |
| [Host and source measures](../tests/test_accretion_history.py) | Log-mass host interpolation, exact polynomial source quadrature, immutable coordinates, content identities, each cell width included once | One-point expected counts do not encode full merger-tree correlations |
| [EPS](../tests/test_eps_model.py) | Independent first-crossing normalization integral, common-epoch S, expected progenitor abundance, explicit accretion mapping and cosmology agreement | Classical Markov and constant-barrier assumptions are explicit |
| [Evolution](../tests/test_evolution_model.py) | Exact exponential and nonlinear power-law solutions; no new mass-law calls on compiled reuse; host/state/domain rejection; concentration and survival counted once; empty and equal-epoch limits | Numerical agreement is for independent mass characteristics and chosen endpoint structural prescriptions |
| [Population](../tests/test_population_model.py) | Count and moment conservation, natural-log/decade conversion, joint projections, factorized weights, explicit RNG | Poisson realizations add no higher-order population correlations |
| [Public workflow](../tests/test_model_workflow.py) | Installed public imports outside the checkout, full object composition, exact source integral, counts through mass and joint histograms, source reweighting | The executable example uses explicitly controlled uncalibrated physical prescriptions |

Each test and helper documents its controlled setup, meaning of tolerance, and
failure criterion. The new test set introduces no historical test retirements
or weakened scientific assertions. Source-linked historical review material
remains unchanged.

## Initial object-API workflow result

Run `uv run python scripts/model_workflow.py` after installing the checkout.
The example has a scale-free spectrum with matter-only growth, an explicit
uniform incoming number density, positive power-law stripping, and a
homologous NFW structural response. Those prescriptions are chosen for
transparent numerical checks.

For 256 incoming quadrature nodes, the exact expected count is

```math
N_{\rm acc}=0.5\,\ln(10^{10}/10^6)\,(4-0)
          =18.420680743952367.
```

The source and evolved population both return this count. Integrating the
mass function returns `18.420680743952314` and summing the Vmax-Rmax count grid
returns `18.420680743952367`. Doubling the source weights gives a population
count ratio of exactly `2.0`, with the same precomputed response.

At the example's incoming nodes, the largest relative difference between
compiled and direct final mass is approximately `2.6625e-4` (0.0266%). The
compilation target is `rtol=1e-3`, `atol=1e-10` in retained mass fraction. Its
1,600 sampled checks have maximum error/budget ratio approximately `0.2713`.

The variance report compares 2,401 samples and has maximum value/error-budget
ratio approximately `0.5417` and derivative ratio approximately `0.7314`.
Its value relative target is `1e-3`, and derivative relative target is `1e-2`.
These numbers describe this controlled example and the selected reference
solvers. They establish neither a calibrated SASHIMI prediction nor a universal
error guarantee for other laws, domains or observables.

## Initial object-API development and packaging checks

The local checks use the versions pinned in `uv.lock`:

```bash
uv sync --locked --all-extras --group dev
uv run pytest -q
uv run ruff check .
uv run ruff format --check .
uv run mypy src/itamae --ignore-missing-imports
uv run python -m build --no-isolation
```

The full suite, Ruff lint/format checks, and mypy checks pass. A wheel and sdist
for `0.3.0a1` build successfully, including rebuilding the wheel from the sdist.
The built wheel imports every public export and runs the complete example in
a clean NumPy/SciPy-only environment, with Colossus and Astropy absent. Optional
Colossus behavior is exercised separately in the full-dependency test suite.

All Python examples in the README are executed as a check of documented
signatures. The existing notebook's computation cells also execute outside the
checkout with the headless Agg plotting backend. Local notebook validation
uses this in-process route because this execution environment restricts the
fresh Jupyter kernel's loopback sockets. The existing `Usage walkthrough` CI
job remains responsible for fresh-kernel execution and saved figure outputs.

The locked SciPy version exposed a scalar-return shape difference in its
bivariate spline evaluator. The public variance now restores the validated
broadcast shape explicitly; the zero-spectrum test checks scalar and empty
outputs for S and all three derivative coordinates.

The existing Colossus density wrapper now applies `1e9*h**2` to obtain
Msun/Mpc^3, and its numerical identity includes that convention. Calculations
using the previous density wrapper should recompute derived numerical inputs
under the corrected units.
