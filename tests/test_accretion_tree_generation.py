"""Explicit event-count realization and mass bookkeeping for accretion trees."""

import json

import numpy as np
import pytest

from itamae.accretion import HostMassHistory, SubhaloAccretionHistory
from itamae.trees.from_history import AccretionTreeGenerator


@pytest.fixture
def counted_history():
    """Provide an independently budgeted host with repeated incoming cohorts.

    Returns
    -------
    SubhaloAccretionHistory
        Four cohorts describing seven events in Msun, with two equal-redshift
        cohorts, fractional host-grid event epochs and supplied concentrations.

    Notes
    -----
    The controlled host has masses [100,80,50,20] Msun at z=[0,1,2,3].
    Small incoming masses leave positive residuals under log-mass interpolation.
    These arbitrary scales test bookkeeping and interpretation, rather than a
    cosmological calibration or physical formation prescription.
    """
    host = HostMassHistory(
        [0, 1, 2, 3],
        [100, 80, 50, 20],
        cosmology_identifier="controlled-cosmology",
        mass_definition="200c",
    )
    return SubhaloAccretionHistory(
        [3, 3, 1, 1],
        [0.5, 1, 1, 2.5],
        [2, 1, 3, 1],
        host_history=host,
        concentration=[10, 11, 12, 13],
        metadata={"source_model": "controlled incoming cohorts"},
    )


def test_counts_build_union_grid_and_close_each_parent_budget(counted_history):
    """Attach each counted event at its given epoch and verify local mass identities.

    Parameters
    ----------
    counted_history : SubhaloAccretionHistory
        Controlled seven-event source with a positive residual budget.

    Notes
    -----
    The independently expected union grid is [0,.5,1,2,2.5,3]. Event descendants
    must lie at the immediately later grid point, while their contemporaneous
    host stays the designated main progenitor. Every evolved host equals its
    main-plus-incoming progenitor mass and the signed residual to 3e-15 relative
    rounding precision. This algebraic identity does not establish physical
    mass conservation for a spherical-overdensity halo definition.
    """
    tree = AccretionTreeGenerator(sampling="counts").generate(counted_history)
    assert len(tree) == 13
    host_rows = np.flatnonzero(tree.columns["host_main_branch"])
    event_rows = np.flatnonzero(~tree.columns["host_main_branch"])
    np.testing.assert_allclose(
        1 / tree.columns["scale_factor"][host_rows] - 1, [0, 0.5, 1, 2, 2.5, 3], atol=2e-16
    )
    np.testing.assert_array_equal(tree.main_branch(selection="main_progenitor"), host_rows)
    np.testing.assert_array_equal(
        tree.columns["source_event_index"][event_rows], [0, 0, 1, 2, 2, 2, 3]
    )
    for row in event_rows:
        cohort = tree.columns["source_event_index"][row]
        parent = tree.columns["descendant_id"][row]
        assert tree.columns["mass"][row] == counted_history.mass[cohort]
        assert tree.columns["scale_factor"][row] < tree.columns["scale_factor"][parent]
        assert tree.columns["scale_factor"][row] == tree.columns["scale_factor"][parent + 1]
        assert tree.columns["boundary"][row]
        assert not tree.columns["main_progenitor"][row]
    for parent in host_rows[:-1]:
        children = tree.progenitors(int(parent))
        incoming = sum(tree.row(child)["mass"] for child in children)
        residual = tree.columns["untracked_mass_change"][parent]
        assert residual >= 0
        assert incoming + residual == pytest.approx(tree.columns["mass"][parent], rel=3e-15)
    assert tree.columns["boundary"][host_rows[-1]]
    assert tree.mass_definition == "200c"
    assert tree.cosmology_identifier == "controlled-cosmology"
    assert tree.metadata["generator"] == "minimal-accretion-assembly:v1"
    assert tree.metadata["pre_accretion_ancestry"] == "unprovided"
    assert tree.metadata["post_infall_tracks"] == "unprovided"
    assert tree.metadata["source_history_identifier"] == counted_history.identifier


def test_concentrations_original_host_and_input_storage_are_preserved(counted_history):
    """Preserve supplied physical values while exposing unknown host concentrations.

    Parameters
    ----------
    counted_history : SubhaloAccretionHistory
        Source cohorts with deterministic supplied concentrations.

    Notes
    -----
    Event concentrations must equal their cohort values exactly, while host
    concentrations remain NaN rather than receiving invented physics. The
    densified host interpolant must agree with the original over 101 redshifts
    within 3e-15 relative rounding precision. Original input arrays, their
    immutable flags and original-grid provenance must remain unchanged.
    """
    before = [
        array.tobytes()
        for array in (
            counted_history.mass,
            counted_history.redshift,
            counted_history.weights,
            counted_history.host_history.mass,
        )
    ]
    tree = AccretionTreeGenerator(sampling="counts").generate(counted_history)
    on_host = tree.columns["host_main_branch"]
    indices = tree.columns["source_event_index"][~on_host]
    assert np.all(np.isnan(tree.columns["source_concentration"][on_host]))
    np.testing.assert_array_equal(
        tree.columns["source_concentration"][~on_host], counted_history.concentration[indices]
    )
    original = counted_history.host_history
    reconstructed = tree.host_mass_history(selection="main_progenitor")
    probes = np.linspace(*original.domain, 101)
    np.testing.assert_allclose(reconstructed(probes), original(probes), rtol=3e-15)
    np.testing.assert_array_equal(tree.metadata["original_host_redshifts"], original.redshift)
    np.testing.assert_array_equal(tree.metadata["original_host_masses"], original.mass)
    assert tree.metadata["source_host_identifier"] == original.identifier
    assert reconstructed.identifier != original.identifier
    for array, saved in zip(
        (
            counted_history.mass,
            counted_history.redshift,
            counted_history.weights,
            counted_history.host_history.mass,
        ),
        before,
        strict=True,
    ):
        assert array.tobytes() == saved
        assert not array.flags.writeable


def test_count_measure_roundtrip_uses_declared_main_branch_and_progenitor_epoch(counted_history):
    """Recover the original counted measure through explicit branch-merger extraction.

    Parameters
    ----------
    counted_history : SubhaloAccretionHistory
        Seven-event counted measure represented by four source cohorts.

    Notes
    -----
    The minimal assembly generator expands each count into a separate leaf.
    Explicit branch-merger extraction at progenitor epochs must recover those
    seven masses, redshifts and concentrations with unit weights. Sorted tuples
    compare measures independently of graph row order; mass/concentration are
    serialization identities and redshift allows 2e-15 numerical a-to-z error.
    This establishes a declared constructed-measure round trip, not recovery of
    the source simulation's unknown joint genealogy or surviving satellite tracks.
    """
    tree = AccretionTreeGenerator(sampling="counts").generate(counted_history)
    extracted = tree.subhalo_accretion_history(
        definition="branch_merger",
        selection="main_progenitor",
        event_epoch="progenitor",
        concentration_column="source_concentration",
    )
    counts = counted_history.weights.astype(int)
    mass = np.repeat(counted_history.mass, counts)
    redshift = np.repeat(counted_history.redshift, counts)
    concentration = np.repeat(counted_history.concentration, counts)
    expected = np.lexsort((concentration, mass, redshift))
    observed = np.lexsort((extracted.concentration, extracted.mass, extracted.redshift))
    np.testing.assert_array_equal(extracted.mass[observed], mass[expected])
    np.testing.assert_allclose(extracted.redshift[observed], redshift[expected], atol=2e-15, rtol=0)
    np.testing.assert_array_equal(extracted.concentration[observed], concentration[expected])
    np.testing.assert_array_equal(extracted.weights, np.ones(7))
    assert extracted.total_number == counted_history.total_number


@pytest.mark.parametrize("weights", [[2, 1.5, 3, 1], [2, 1.000000000001, 3, 1]])
def test_counts_require_exact_integer_weights(counted_history, weights):
    """Keep expected fractional weights separate from exact realized multiplicities.

    Parameters
    ----------
    counted_history : SubhaloAccretionHistory
        Valid reference source coordinates.
    weights : array_like
        A visibly fractional or nearly integral expected count.

    Notes
    -----
    Both noninteger weights must raise explicitly; no rounding tolerance may
    change their meaning into exact counts. This tests source interpretation,
    rather than a statistical approximation to their Poisson realization.
    """
    source = counted_history.with_weights(weights)
    with pytest.raises(ValueError, match="exactly integer"):
        AccretionTreeGenerator(sampling="counts").generate(source)


def test_sampling_choice_and_random_source_are_explicit(counted_history):
    """Require the caller to choose the extra probability model needed for a tree.

    Parameters
    ----------
    counted_history : SubhaloAccretionHistory
        Valid source for call-contract checks.

    Notes
    -----
    Omitting the sampling model, supplying an unknown model, or omitting a
    Poisson RNG must fail. Deterministic counts also reject an unused RNG.
    These explicit choices prevent an implicit conversion of expectation to
    realization; they do not define correlations beyond the selected model.
    """
    with pytest.raises(TypeError, match="sampling"):
        AccretionTreeGenerator()
    with pytest.raises(ValueError, match="sampling"):
        AccretionTreeGenerator(sampling="round")
    with pytest.raises(ValueError, match="mass_budget"):
        AccretionTreeGenerator(sampling="counts", mass_budget="rescale")
    with pytest.raises(TypeError, match="explicit"):
        AccretionTreeGenerator(sampling="poisson").generate(counted_history)
    with pytest.raises(ValueError, match="rng"):
        AccretionTreeGenerator(sampling="counts").generate(counted_history, rng=1)


def test_poisson_realization_and_rng_provenance_are_reproducible(counted_history):
    """Draw one independent Poisson count per cohort without altering its mean.

    Parameters
    ----------
    counted_history : SubhaloAccretionHistory
        Reference coordinate set with replaced fractional expected counts.

    Notes
    -----
    A separate NumPy generator supplies the exact seeded reference counts.
    Repeated calls with the same seed must yield identical graph columns and
    state provenance. Record_exchange is explicit so large draws preserve their
    signed budget instead of conditioning the count distribution on acceptance.
    This is a reproducibility test of the selected independent model, not an
    assertion that independent Poisson counts describe cosmological correlations.
    """
    source = counted_history.with_weights([0.2, 1.5, 2.7, 0.8])
    model = AccretionTreeGenerator(sampling="poisson", mass_budget="record_exchange")
    first = model.generate(source, rng=501)
    second = model.generate(source, rng=501)
    expected = np.random.default_rng(501).poisson(source.weights)
    np.testing.assert_array_equal(first.metadata["realized_cohort_counts"], expected)
    np.testing.assert_array_equal(first.metadata["source_weights"], source.weights)
    assert first.metadata["source_weight_interpretation"] == "independent Poisson means"
    assert np.count_nonzero(~first.columns["host_main_branch"]) == np.sum(expected)
    assert first.metadata["rng_state_sha256"] == second.metadata["rng_state_sha256"]
    assert first.metadata["rng_initial_state"]["bit_generator"] == "PCG64"
    for name in first.columns:
        np.testing.assert_array_equal(first.columns[name], second.columns[name])


def test_signed_exchange_preserves_incompatible_source_and_host_masses():
    """Expose an excess incoming mass explicitly instead of modifying the input.

    Notes
    -----
    A 100 Msun descendant, 80 Msun main progenitor and 30 Msun incoming event
    have a -10 Msun residual. Strict mode must raise; record_exchange must
    retain the exact three masses and the signed -10 residual. This arithmetic
    does not decide whether stripping, halo-definition changes or a different
    joint source model would explain such an input scientifically.
    """
    host = HostMassHistory([0, 1], [100, 80], cosmology_identifier="controlled")
    source = SubhaloAccretionHistory([30], [1], [1], host_history=host)
    with pytest.raises(ValueError, match="Strict mass budget"):
        AccretionTreeGenerator(sampling="counts").generate(source)
    tree = AccretionTreeGenerator(sampling="counts", mass_budget="record_exchange").generate(source)
    np.testing.assert_array_equal(tree.columns["mass"], [100, 80, 30])
    np.testing.assert_array_equal(tree.columns["untracked_mass_change"], [-10, 0, 0])
    assert tree.metadata["mass_budget"] == "record_exchange"
    np.testing.assert_array_equal(source.mass, [30])
    np.testing.assert_array_equal(host.mass, [100, 80])


def test_strict_budget_tolerates_only_roundoff_and_retains_its_signed_residual():
    """Keep finite floating-point representation separate from physical mass deficits.

    Notes
    -----
    Decimal masses 0.3, 0.2 and 0.1 obey the intended budget but have a tiny
    negative float64 residual. Strict mode must accept and retain that residual
    while an incoming mass larger by 1e-10 Msun must fail. The acceptance scale
    is fixed floating-point roundoff, rather than a physical accuracy tolerance.
    """
    host = HostMassHistory([0, 1], [0.3, 0.2], cosmology_identifier="controlled")
    source = SubhaloAccretionHistory([0.1], [1], [1], host_history=host)
    tree = AccretionTreeGenerator(sampling="counts").generate(source)
    change = tree.columns["untracked_mass_change"][0]
    assert -1e-16 < change < 0
    incompatible = SubhaloAccretionHistory([0.1 + 1e-10], [1], [1], host_history=host)
    with pytest.raises(ValueError, match="Strict mass budget"):
        AccretionTreeGenerator(sampling="counts").generate(incompatible)


def test_empty_history_still_preserves_the_supplied_main_branch():
    """Represent a host-only assembly without manufacturing incoming events.

    Notes
    -----
    An empty source on a three-epoch host must yield exactly those three nodes,
    two known mass increments and a boundary leaf. Exact values test preservation
    of the given host samples; they make no claim about unresolved subhalos in
    the physical system.
    """
    host = HostMassHistory([0, 1, 2], [100, 70, 20], cosmology_identifier="controlled")
    source = SubhaloAccretionHistory([], [], [], host_history=host)
    tree = AccretionTreeGenerator(sampling="counts").generate(source)
    np.testing.assert_array_equal(tree.columns["mass"], host.mass)
    np.testing.assert_array_equal(tree.columns["untracked_mass_change"], [30, 50, 0])
    np.testing.assert_array_equal(tree.columns["source_event_index"], [-1, -1, -1])
    np.testing.assert_array_equal(tree.columns["boundary"], [False, False, True])
    assert "source_concentration" not in tree.columns


def test_latest_epoch_events_fail_before_poisson_drawing():
    """Avoid fictitious time shifts and conditioning on zero endpoint draws.

    Notes
    -----
    A positive expected cohort at the latest host epoch has no later descendant.
    It must fail before changing the caller's RNG even if a Poisson draw could
    be zero. A zero-weight cohort at that epoch is harmless and adds no leaf.
    This tests the declared temporal construction, not a physical infall timing
    prescription between simulation outputs.
    """
    host = HostMassHistory([0, 1], [100, 80], cosmology_identifier="controlled")
    source = SubhaloAccretionHistory([1], [0], [0.01], host_history=host)
    rng = np.random.default_rng(13)
    before = json.dumps(rng.bit_generator.state, sort_keys=True)
    with pytest.raises(ValueError, match="latest host epoch"):
        AccretionTreeGenerator(sampling="poisson").generate(source, rng=rng)
    assert json.dumps(rng.bit_generator.state, sort_keys=True) == before
    empty = AccretionTreeGenerator(sampling="counts").generate(source.with_weights([0]))
    assert len(empty) == 2


def test_node_budget_rejects_one_draw_without_truncation_or_retry(counted_history):
    """Bound tree size while preserving the once-drawn probability model.

    Parameters
    ----------
    counted_history : SubhaloAccretionHistory
        Reference events and host grid for deterministic and stochastic limits.

    Notes
    -----
    Exact counted events exceed a deliberately small node limit and must fail.
    For a large Poisson cohort, the caller RNG must advance exactly as one
    independent count draw, even though its resulting graph exceeds the limit.
    There is no capped count, acceptance retry or silently partial realization.
    """
    with pytest.raises(RuntimeError, match="max_nodes"):
        AccretionTreeGenerator(sampling="counts", max_nodes=5).generate(counted_history)
    source = counted_history.with_weights([100, 0, 0, 0])
    rng = np.random.default_rng(711)
    reference = np.random.default_rng(711)
    reference.poisson(source.weights)
    with pytest.raises(RuntimeError, match="max_nodes"):
        AccretionTreeGenerator(sampling="poisson", max_nodes=5).generate(source, rng=rng)
    assert json.dumps(rng.bit_generator.state, sort_keys=True) == json.dumps(
        reference.bit_generator.state, sort_keys=True
    )


def test_distinct_event_times_must_be_representable_as_distinct_scale_factors():
    """Reject an unresolved floating-point time interval rather than shifting it.

    Notes
    -----
    Redshift 1e-20 is positive but maps to the same float64 scale factor as zero.
    The event therefore cannot have a strictly later numerical descendant in
    this representation, and generation must fail explicitly. This precision
    check does not set a physical minimum duration between accretion events.
    """
    host = HostMassHistory([0, 1], [100, 80], cosmology_identifier="controlled")
    source = SubhaloAccretionHistory([1], [1e-20], [1], host_history=host)
    with pytest.raises(ValueError, match="scale_factor"):
        AccretionTreeGenerator(sampling="counts").generate(source)


def test_roundtrip_at_original_host_endpoint_allows_only_scale_factor_roundoff():
    """Retain an endpoint event through the finite-precision a-to-z representation.

    Notes
    -----
    The host starts at z=0.1 and ends at z=0.3, for which reciprocal scale-factor
    conversion changes the binary float representations slightly. An event at
    the original upper endpoint must still be extracted inside its reconstructed
    host domain. Mass, count and concentration are exact; redshift agrees within
    3e-16 absolute roundoff without introducing an artificial shifted epoch.
    This tests the floating representation of a chosen snapshot convention.
    """
    host = HostMassHistory([0.1, 0.3], [100, 80], cosmology_identifier="controlled")
    source = SubhaloAccretionHistory([2], [0.3], [1], host_history=host, concentration=[10])
    tree = AccretionTreeGenerator(sampling="counts").generate(source)
    extracted = tree.subhalo_accretion_history(
        definition="branch_merger",
        selection="main_progenitor",
        event_epoch="progenitor",
        concentration_column="source_concentration",
    )
    np.testing.assert_array_equal(extracted.mass, source.mass)
    np.testing.assert_array_equal(extracted.weights, source.weights)
    np.testing.assert_array_equal(extracted.concentration, source.concentration)
    np.testing.assert_allclose(extracted.redshift, source.redshift, rtol=0, atol=3e-16)
    assert extracted.redshift[0] == extracted.host_history.redshift[-1]
    np.testing.assert_array_equal(tree.metadata["original_host_redshifts"], [0.1, 0.3])
    assert tree.metadata["source_weight_interpretation"] == "exact counts"
