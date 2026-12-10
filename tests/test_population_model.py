"""Check scientific normalization of projected population observables."""

import numpy as np
import pytest

from itamae.population import SubhaloPopulation


def _population():
    """Construct four nodes with independently specified expected counts.

    Returns
    -------
    SubhaloPopulation
        Toy masses in Msun, vmax in km/s and rmax in Mpc at redshift zero.
    """
    return SubhaloPopulation(
        {
            "m_bound": [1.0, 2.0, 10.0, 20.0],
            "vmax": [1.0, 2.0, 10.0, 20.0],
            "rmax": [1e-6, 5e-6, 1e-5, 5e-5],
        },
        [0.3, 0.7, 1.1, 1.9],
        redshift=0.0,
    )


def test_mass_function_preserves_counts_and_logarithm_convention():
    """Recover expected numbers after integrating each logarithmic mass function.

    Notes
    -----
    Two nonuniform mass bins contain expected counts one and three. Multiplying
    dN/dln(m) or dN/dlog10(m) by its own bin widths must recover four. The factor
    ln(10) between the two densities is an algebraic convention check, not a
    calibration of a subhalo mass function.
    """
    population = _population()
    edges = np.array([1.0, 5.0, 30.0])
    counts, _ = population.histogram("m_bound", edges)
    np.testing.assert_allclose(counts, [1.0, 3.0], rtol=1e-15)
    ln_mf, _ = population.mass_function(edges)
    log10_mf, _ = population.mass_function(edges, logarithm="log10")
    assert np.sum(ln_mf * np.diff(np.log(edges))) == pytest.approx(4.0)
    assert np.sum(log10_mf * np.diff(np.log10(edges))) == pytest.approx(4.0)
    np.testing.assert_allclose(log10_mf, ln_mf * np.log(10), rtol=3e-15)


def test_joint_distribution_projection_preserves_number_and_moments():
    """Keep abundance normalization through coordinate projection and joint bins.

    Notes
    -----
    All toy nodes lie inside the vmax-rmax bins, so counts and integrated
    logarithmic density must sum to four. Projecting out mass preserves these
    counts. Integrating mass independently gives 50.7 Msun, which checks that
    projection and observables use expected-number rather than normalized-PDF
    weights. This does not validate a structural evolution prescription.
    """
    population = _population()
    values, v, r = population.vmax_rmax_distribution([1, 5, 30], [1e-6, 1e-5, 1e-4], logarithm="ln")
    assert np.sum(
        values * np.multiply.outer(np.diff(np.log(v)), np.diff(np.log(r)))
    ) == pytest.approx(4.0)
    projected = population.marginalize(keep=["vmax", "rmax"])
    assert projected.total_number == population.total_number == 4.0
    assert population.integrate("m_bound") == pytest.approx(50.7)
    assert projected.histogram2d("vmax", "rmax", ([1, 5, 30], [1e-6, 1e-5, 1e-4]))[
        0
    ].sum() == pytest.approx(4.0)


def test_factorized_weights_and_selection_are_applied_once():
    """Preserve survival and independent probability factors through selection.

    Notes
    -----
    Base counts [2,3,5], survival [1,0,1], and orbit probabilities [0.5,0.5,0.5]
    imply final expected counts [1,0,2.5]. Selecting and projecting must retain
    that product exactly once. The factors are controlled inputs, not estimated
    disruption probabilities.
    """
    population = SubhaloPopulation(
        {"m_bound": [1e5, 1e6, 1e7], "alive": [True, False, True]},
        {
            "weight_base": [2.0, 3.0, 5.0],
            "weight_survival": [1.0, 0.0, 1.0],
            "weight_orbit": [0.5, 0.5, 0.5],
        },
        redshift=0.0,
    )
    np.testing.assert_array_equal(population.weights, [1.0, 0.0, 2.5])
    selected = population.select(population.columns["alive"])
    assert selected.total_number == 3.5
    assert selected.marginalize(keep=["m_bound"]).total_number == 3.5
    assert population.select([False, False, False]).total_number == 0.0


def test_population_inputs_and_epoch_remain_immutable():
    """Keep a result interpretable after its caller mutates source arrays.

    Notes
    -----
    The result must retain its original masses and counts and reject physical
    arrays with enabled writes. Contradictory redshift metadata must fail.
    These checks protect reproducibility of cached scientific results.
    """
    mass = np.array([1e5, 1e6])
    weight = np.array([2.0, 3.0])
    population = SubhaloPopulation({"m_bound": mass}, weight, redshift=1.0)
    mass[:] = 0
    weight[:] = 0
    assert population.integrate("m_bound") == 3.2e6
    with pytest.raises(ValueError):
        population.columns["m_bound"].flags.writeable = True
    with pytest.raises(ValueError, match="redshift"):
        SubhaloPopulation({"m_bound": [1e5]}, [1.0], redshift=1.0, metadata={"redshift": 0.0})


@pytest.mark.parametrize("dtype", [np.bool_, np.int64, np.float32, np.float64])
@pytest.mark.parametrize("factorized", [False, True])
def test_population_weight_storage_remains_immutable_after_conversion(dtype, factorized):
    """Keep expected counts fixed across supported input numerical representations.

    Parameters
    ----------
    dtype : numpy dtype
        Boolean, integer, single-precision or double-precision weight input.
    factorized : bool
        Supply final expected counts directly or as named base/survival factors.

    Notes
    -----
    Controlled zero/one weights describe two surviving nodes and are exactly
    representable in every selected dtype. Their product is unchanged when
    represented as two independent factors. Caller mutation and attempted
    writes to stored factors must preserve the exact count of two and the
    1.01e7 Msun weighted mass. Stored factors use float64, while the physical
    survival column retains Boolean dtype. This guards snapshot reproducibility
    through dtype conversion, not the physical origin of the supplied counts.
    """
    weight = np.array([1, 0, 1], dtype=dtype)
    alive = np.array([True, False, True])
    factors = {"weight_base": weight, "weight_survival": weight} if factorized else weight
    population = SubhaloPopulation(
        {"m_bound": [1e5, 1e6, 1e7], "alive": alive}, factors, redshift=0.0
    )
    weight[:] = 0
    alive[:] = False
    for values in population.catalog.weights.values():
        assert values.dtype == np.dtype(np.float64)
        with pytest.raises(ValueError):
            values[0] = 0
        with pytest.raises(ValueError):
            values.flags.writeable = True
    assert population.columns["alive"].dtype == np.dtype(bool)
    np.testing.assert_array_equal(population.columns["alive"], [True, False, True])
    np.testing.assert_array_equal(population.weights, [1.0, 0.0, 1.0])
    assert population.total_number == 2.0
    assert population.integrate("m_bound") == 1.01e7


@pytest.mark.parametrize("weight", [[1.0 + 1.0j], ["1.0"], [np.nan], [np.inf]])
def test_population_rejects_nonreal_and_nonfinite_weights(weight):
    """Validate real finite counts before normalizing their storage dtype.

    Parameters
    ----------
    weight : array_like, shape (1,)
        Complex, textual or nonfinite input that cannot define a real finite
        expected number for the single physical node.

    Notes
    -----
    Float conversion must preserve the explicit real-number validation rather
    than discarding an imaginary part or parsing a string. Each malformed input
    must raise ValueError before constructing a population. This tests input
    interpretation; valid weight normalization is checked separately.
    """
    with pytest.raises(ValueError, match="finite real"):
        SubhaloPopulation({"m_bound": [1e5]}, weight, redshift=0.0)


def test_poisson_sampling_uses_explicit_random_state():
    """Reproduce independent count realizations from identical explicit generators.

    Notes
    -----
    Identical generator seeds must give identical sampled physical rows. The
    result contains no quadrature weights. This is a reproducibility check,
    not an assertion that Poisson realizations recover merger-tree correlations.
    """
    population = _population()
    first = population.sample(np.random.default_rng(42))
    second = population.sample(np.random.default_rng(42))
    assert set(first) == set(population.columns)
    for key in first:
        np.testing.assert_array_equal(first[key], second[key])
