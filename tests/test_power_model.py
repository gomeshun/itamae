"""Physical power-coordinate and dependency contracts of the object API."""

import numpy as np
import pytest

from itamae.power import PowerSpectrum, TabulatedPowerSpectrum


def nonseparable_power(k, z):
    """Supply a controlled spectrum with scale-dependent redshift evolution.

    Parameters
    ----------
    k, z : numpy.ndarray
        Wavenumber in Mpc^-1 and dimensionless redshift.

    Returns
    -------
    numpy.ndarray
        Synthetic power k^-2 (1+zk) in Mpc^3.
    """
    return k**-2 * (1.0 + z * k)


def controlled_growth(z):
    """Supply an exact normalized growth function for algebraic testing.

    Parameters
    ----------
    z : array_like
        Nonnegative redshift.

    Returns
    -------
    numpy.ndarray
        Dimensionless 1/(1+z), the prescribed test law.
    """
    return 1.0 / (1.0 + np.asarray(z))


def constant_ratio(k, z):
    """Supply an already squared power ratio for weight-accounting tests.

    Parameters
    ----------
    k, z : numpy.ndarray
        Broadcast wavenumber and redshift, unused in this constant law.

    Returns
    -------
    float
        Prescribed dimensionless power ratio 0.25.
    """
    return 0.25


def test_power_coordinates_and_scale_dependent_growth():
    """Preserve a nonseparable spectrum under broadcast evaluation.

    Notes
    -----
    The independent expression k^-2(1+zk) has explicitly scale-dependent
    redshift ratios. Agreement at a 2-by-3 coordinate grid is algebraic,
    establishing units/shape transport rather than physical calibration.
    Invalid coordinates must fail before a physical value is returned.
    """
    power = PowerSpectrum(nonseparable_power, identifier="controlled-nonseparable")
    k = np.array([0.1, 1.0])[:, None]
    z = np.array([0.0, 1.0, 2.0])[None, :]
    np.testing.assert_allclose(power(k, z), k**-2 * (1 + z * k), rtol=1e-14)
    ratio = power(k, 1) / power(k, 0)
    assert ratio[0] != ratio[1]
    with pytest.raises(ValueError):
        power(0)
    with pytest.raises(ValueError):
        power(1, -1)
    with pytest.raises(ValueError):
        power(1, np.nan)


def test_reference_growth_and_power_ratio_are_applied_once():
    """Keep normalization and amplitude-versus-power conventions explicit.

    Notes
    -----
    A constant reference table gives P=4, D(1)=1/2 and power_ratio=1/4.
    The exact output is 1/4. This catches applying growth or the transfer
    square twice; it does not constrain the validity of either physical law.
    """
    reference = TabulatedPowerSpectrum([0.1, 10], [4, 4], identifier="constant")
    power = PowerSpectrum.from_reference(
        reference, growth_function=controlled_growth, growth_identifier="D=1/(1+z)"
    )
    np.testing.assert_allclose(power([0.5, 1], 1), 1, rtol=1e-14)
    modified = power.with_power_ratio(constant_ratio, identifier="power-ratio-quarter")
    np.testing.assert_allclose(modified([0.5, 1], 1), 0.25, rtol=1e-14)
    np.testing.assert_array_equal(
        modified.integration_breakpoints, reference.integration_breakpoints
    )


def test_power_provider_identity_tracks_declared_mutable_state():
    """Include mutable scientific parameters in reusable dependency identities.

    Notes
    -----
    Only a declared amplitude changes. The identity must change while the
    human-readable label remains fixed; this protects compiled consumers
    from reusing a table at a different normalization. Arbitrary unreported
    Python closure mutation remains outside the explicit provider contract.
    """
    provider = MutableAmplitude()
    power = PowerSpectrum(provider, identifier="fixed-label")
    before = power.identifier
    provider.amplitude = 2.0
    assert before != power.identifier
    assert power(1) == 2.0


class MutableAmplitude:
    """Expose scientific parameter changes through the compilation contract.

    Notes
    -----
    This deliberately mutable synthetic provider tests cache invalidation.
    Its amplitude is the only parameter entering the spectrum.
    """

    def __init__(self):
        """Set a controlled unit normalization.

        Notes
        -----
        The value is a synthetic test input with no observational fit.
        """
        self.amplitude = 1.0

    def state_key(self):
        """Declare the complete scientific state of the synthetic provider.

        Returns
        -------
        dict
            Current dimensionless amplitude.
        """
        return {"amplitude": self.amplitude}

    def __call__(self, k, z):
        """Evaluate a constant physical spectrum.

        Parameters
        ----------
        k, z : numpy.ndarray
            Broadcast Fourier coordinates, unused in this test law.

        Returns
        -------
        numpy.ndarray
            Constant power in Mpc^3 with the query shape.
        """
        return self.amplitude * np.ones_like(k)
