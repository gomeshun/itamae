"""Physical parameter binding and optional-provider unit checks."""

from dataclasses import FrozenInstanceError, replace

import numpy as np
import pytest

from itamae.cosmology import (
    ColossusLinearPower,
    Cosmology,
    CosmologyParameters,
    NativeFlatLCDM,
    Planck18,
    Planck18Parameters,
)
from itamae.power import PowerSpectrum, SharpKWindow
from itamae.variance import QuadratureVarianceEvaluator
from itamae.compilation import MassRedshiftDomain


def controlled_power(k, z):
    """Give a synthetic linear spectrum independent of cosmological fitting.

    Parameters
    ----------
    k, z : numpy.ndarray
        Broadcast comoving k in Mpc^-1 and redshift.

    Returns
    -------
    numpy.ndarray
        k^-2/(1+z)^2 in canonical comoving Mpc^3.
    """
    return k**-2 / (1 + z) ** 2


def test_named_instance_and_parameter_backend_consistency():
    """Bind one immutable parameter set to its numerical background.

    Notes
    -----
    The preset's own H0 fixes H(0), and its native background supplies the
    clock and densities. Labels may change without changing physical
    identity. A genuinely different matter fraction must produce a new
    identity and reject an old bound backend. This checks parameter plumbing;
    the Planck likelihood fit is supplied externally.
    """
    assert isinstance(Planck18, Cosmology)
    assert Planck18.parameters is Planck18Parameters
    assert Planck18.H(0) == pytest.approx(100 * Planck18Parameters.h)
    assert Planck18.growth_factor(0) == pytest.approx(1.0)
    assert Planck18.cosmic_time(1) < Planck18.cosmic_time(0)
    assert Planck18.lookback_time(1) > 0
    assert Planck18.collapse_threshold(1) > Planck18.collapse_threshold(0)
    with pytest.raises(FrozenInstanceError):
        Planck18Parameters.h = 0.7
    assert (
        replace(Planck18Parameters, name="same-values").identifier == Planck18Parameters.identifier
    )
    changed = replace(Planck18Parameters, omega_m0=0.4)
    assert changed.identifier != Planck18Parameters.identifier
    with pytest.raises(ValueError, match="match"):
        Cosmology(changed, background_backend=Planck18.background_backend)


def test_power_capability_and_variance_carry_cosmology_context():
    """Separate available background calculations from an explicit power provider.

    Notes
    -----
    The synthetic tagged spectrum uses the preset's parameters. Its variance
    must use the present mean density and carry the full cosmology identity
    for EPS/host checks. A conflicting spectrum identity fails explicitly.
    This prevents silent mixing while making no claim about power accuracy.
    """
    with pytest.raises(ValueError, match="perturbation_backend"):
        Planck18.power_spectrum()
    power = PowerSpectrum(
        controlled_power,
        identifier="controlled",
        cosmology_identifier=Planck18Parameters.identifier,
    )
    variance = Planck18.mass_variance(
        power=power,
        window=SharpKWindow(),
        evaluator=QuadratureVarianceEvaluator(0.001, 100, n_k=33),
    )
    assert variance.cosmology_identifier == Planck18.identifier
    assert variance.mass_radius.rho_mean == Planck18.rho_m(0)
    assert variance(1e8, 1) > 0
    mismatched = PowerSpectrum(
        controlled_power,
        identifier="controlled-other",
        cosmology_identifier=replace(Planck18Parameters, h=0.7).identifier,
    )
    with pytest.raises(ValueError, match="does not match"):
        Planck18.mass_variance(
            power=mismatched,
            window=SharpKWindow(),
            evaluator=QuadratureVarianceEvaluator(0.001, 100),
        )


def test_colossus_power_uses_canonical_units_and_preserves_global_state():
    """Compare the optional backend to an independently constructed Colossus reference.

    Notes
    -----
    At several k,z pairs the exact adapter conversion is
    P_canonical(k)=P_Colossus(k/h)/h^3. Agreement at 1e-12 checks coordinate
    units, normalization and broadcasting, not the Eisenstein-Hu physical
    approximation. The previous global object must remain selected exactly.

    References
    ----------
    .. [1] https://bdiemer.bitbucket.io/colossus/cosmology_cosmology.html
    """
    colossus = pytest.importorskip("colossus.cosmology.cosmology")
    previous = getattr(colossus, "current_cosmo", None)
    p = Planck18Parameters
    reference = colossus.Cosmology(
        name="independent-test",
        flat=True,
        H0=100 * p.h,
        Om0=p.omega_m0,
        Ob0=p.omega_b0,
        ns=p.n_s,
        sigma8=p.sigma8,
        persistence="",
        interpolation=False,
    )
    selected = colossus.setCosmology("WMAP9")
    try:
        cosmology = Cosmology(p, backend=ColossusLinearPower())
        power = cosmology.power_spectrum()
        k = np.array([0.01, 0.1, 1.0])
        z = np.array([0.0, 1.0, 2.0])
        expected = np.array(
            [reference.matterPowerSpectrum(ki / p.h, z=zi) / p.h**3 for ki, zi in zip(k, z)]
        )
        np.testing.assert_allclose(power(k, z), expected, rtol=1e-12)
        assert power.cosmology_identifier == p.identifier
        assert colossus.getCurrent() is selected
    finally:
        colossus.setCurrent(previous)


def test_colossus_canonical_densities_and_original_object_restore():
    """Detect omitted h^2 factors and preserve a customized global cosmology.

    Notes
    -----
    Native and Colossus use identical Omega_m,H0 here. Matter density and
    present critical density must agree within 5e-5, allowing small constant
    differences. The old unit error is order h^-2 and decisively fails this
    test. High-redshift critical density is excluded because the native
    background neglects radiation. Global identity restoration is exact.

    References
    ----------
    .. [1] https://bdiemer.bitbucket.io/colossus/units.html
    """
    colossus = pytest.importorskip("colossus.cosmology.cosmology")
    from itamae.cosmology import ColossusCosmology

    previous = getattr(colossus, "current_cosmo", None)
    selected = colossus.setCosmology("planck18", H0=70.0)
    try:
        backend = ColossusCosmology("planck18")
        native = NativeFlatLCDM(backend.omega_m0, backend.h)
        np.testing.assert_allclose(
            backend.rho_m(np.array([0.0, 1.0, 3.0])),
            native.rho_m(np.array([0.0, 1.0, 3.0])),
            rtol=5e-5,
        )
        assert backend.rho_crit(0) == pytest.approx(native.rho_crit(0), rel=5e-5)
        assert colossus.getCurrent() is selected
        assert colossus.getCurrent().H0 == 70.0
        facade = Cosmology(Planck18Parameters, background_backend=backend)
        assert facade.H(0) == pytest.approx(100 * Planck18Parameters.h)
    finally:
        colossus.setCurrent(previous)


def test_missing_or_invalid_parameters_fail_before_optional_computation():
    """Require enough physical input for each requested capability.

    Notes
    -----
    A background-only parameter set can compute H but needs baryon fraction,
    tilt and normalization before using Colossus linear power. Invalid
    baryon ordering must fail at construction. These checks protect missing
    parameter semantics and do not restrict an externally supplied spectrum.
    """
    p = CosmologyParameters(0.3, 0.7)
    assert Cosmology(p).H(0) == pytest.approx(70.0)
    with pytest.raises(ValueError, match="requires omega_b0"):
        ColossusLinearPower().power_spectrum(p)
    with pytest.raises(ValueError):
        CosmologyParameters(0.3, 0.7, omega_b0=0.4)


def test_colossus_variance_normalization_and_compilation_at_redshift_zero():
    """Validate canonical sigma8 normalization and a smooth compiled endpoint.

    Notes
    -----
    A finite-band top-hat integral at comoving R=8/h Mpc must recover the
    provider's prescribed sigma8 to 2e-4, checking the k/P/density unit chain
    independently of Colossus's sigma method. A separate sharp-k variance
    must compile over a range including z=0 with its reported value and
    derivative targets. This catches a numerical growth discontinuity at
    zero while making no assertion about the physical transfer-fit error.

    References
    ----------
    .. [1] https://bdiemer.bitbucket.io/colossus/cosmology_cosmology.html
    """
    pytest.importorskip("colossus")
    from itamae.power import SphericalTopHatWindow

    cosmology = Cosmology(Planck18Parameters, backend=ColossusLinearPower())
    evaluator = QuadratureVarianceEvaluator(1e-5, 1e3, n_k=4097)
    top_hat = cosmology.mass_variance(window=SphericalTopHatWindow(), evaluator=evaluator)
    radius = 8 / cosmology.parameters.h
    mass = 4 * np.pi / 3 * cosmology.rho_m(0) * radius**3
    assert top_hat.rms(mass, 0) == pytest.approx(cosmology.parameters.sigma8, rel=2e-4)
    sharp = cosmology.mass_variance(
        window=SharpKWindow(), evaluator=QuadratureVarianceEvaluator(1e-5, 1e3, n_k=65)
    )
    compiled = sharp.compile(domain=MassRedshiftDomain(1e8, 1e10, 0, 1, 9, 9), max_refinements=1)
    assert compiled.accuracy_report.passed
    assert compiled.cosmology_identifier == cosmology.identifier
    np.testing.assert_allclose(
        compiled.derivative([2e8, 5e9], [0.0, 0.2], wrt="redshift"),
        sharp.derivative([2e8, 5e9], [0.0, 0.2], wrt="redshift"),
        rtol=0.01,
    )
