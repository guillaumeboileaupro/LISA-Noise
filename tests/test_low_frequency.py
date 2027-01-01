# SPDX-License-Identifier: GPL-3.0-only
"""Low-frequency precision against 50-digit references written from the equations."""
import unittest

import mpmath as mp
import numpy as np

from gw_core.contracts import FrequencyAxis
from lisa_noise.directed_secondary import DirectedSecondaryNoise
from lisa_noise.fractional_frequency import FractionalFrequencyNoise
from lisa_noise.spectral import NormalizedNoiseLevels

try:
    import lisa_noise_native  # noqa: F401
    BACKENDS = ("python", "rust")
except ImportError:
    BACKENDS = ("python",)

EPS = np.finfo(float).eps
MP = mp.mp.clone()
MP.dps = 50
# Independent of the package constant.
SPEED_OF_LIGHT = MP.mpf(299792458)
# The last pair has equal light times.
LIGHT_TIMES_S = (8.1, 8.6, 8.2, 8.51, 8.3, 8.3)
CASES = {
    "unequal": tuple((3e-15*(1+.2*i), 15e-12*(1+.1*i)) for i in range(6)),
    "equal": ((3e-15, 15e-12),)*6,
    "test masses only": ((3e-15, 0.),)*6,
}


def reference_psds(f, acceleration_asd, displacement_asd):
    """Hartwig et al., arXiv:2303.15929: TM and OMS terms at 50 digits."""
    f, omega = MP.mpf(f), 2*MP.pi*MP.mpf(f)
    tm = ((MP.mpf(acceleration_asd)/(omega*SPEED_OF_LIGHT))**2
          * (1+(MP.mpf("4e-4")/f)**2)*(1+(f/MP.mpf("8e-3"))**4))
    oms = ((MP.mpf(displacement_asd)*omega/SPEED_OF_LIGHT)**2
           * (1+(MP.mpf("2e-3")/f)**4))
    return tm, oms


class LowFrequencyTests(unittest.TestCase):
    def near(self, actual, expected, scale, limit):
        """|actual-expected| <= limit*scale, evaluated at 50 digits."""
        error = float(abs(MP.mpf(float(actual))-expected)/scale)
        self.assertLessEqual(error, limit)

    def test_normalized_acceleration(self):
        for f in np.geomspace(1e-9, 1e-2, 71):
            omega = 2*MP.pi*MP.mpf(f)
            expected = MP.mpf(1.44e-48)/omega**4*(1+(MP.mpf("4e-4")/MP.mpf(f))**2)
            self.near(NormalizedNoiseLevels().link_psds(float(f))[1], expected, expected, 8*EPS)

    def test_drivers_covariance_and_cancellation(self):
        grid = np.geomspace(1e-8, 1e-2, 61)
        axis = FrequencyAxis(tuple(grid))
        band = dict(low_cut_hz=grid[0], high_cut_hz=grid[-1])
        for name, levels in CASES.items():
            model = DirectedSecondaryNoise(tuple(FractionalFrequencyNoise(*x) for x in levels))
            for backend in BACKENDS:
                tm, oms = model.driver_psds(axis, backend=backend, **band)
                csd = model.static_link_spectrum(axis, np.array(LIGHT_TIMES_S),
                                                 backend=backend, **band).values
                for k, f in enumerate(grid):
                    for i in (0, 2, 4):
                        with self.subTest(case=name, backend=backend, f=f, link=i):
                            self.check_pair(f, i, levels, tm[k], oms[k], csd[k])

    def check_pair(self, f, i, levels, tm, oms, csd):
        j = i+1
        tm_i, oms_i = reference_psds(f, *levels[i])
        tm_j, oms_j = reference_psds(f, *levels[j])
        phase_i, phase_j = (2*MP.pi*MP.mpf(f)*MP.mpf(LIGHT_TIMES_S[x]) for x in (i, j))
        both = tm_i+tm_j
        self.near(tm[i], tm_i, tm_i, 8*EPS)
        self.near(oms[i], oms_i, oms_i or 1, 8*EPS)
        self.near(csd[i, i].real, oms_i+both, oms_i+both, 8*EPS)
        self.near(csd[i, j].real, tm_i*MP.cos(phase_j)+tm_j*MP.cos(phase_i), both, 8*EPS)
        # Scaled by its two terms, far below the auto spectra at low frequency.
        self.near(csd[i, j].imag, tm_i*MP.sin(phase_j)-tm_j*MP.sin(phase_i),
                  tm_i*phase_j+tm_j*phase_i, 8*EPS)
        # Variance of eta_i - eta_j. Test-mass noise cancels, so a CSD stored
        # in binary64 keeps an absolute error of a few EPS of the auto spectra.
        null = oms_i+oms_j+4*tm_i*MP.sin(phase_j/2)**2+4*tm_j*MP.sin(phase_i/2)**2
        actual = csd[i, i].real+csd[j, j].real-2*csd[i, j].real
        self.near(actual, null, null, float(8*EPS*(1+both/null)))

    def test_extreme_frequencies_are_accurate_or_refused(self):
        level = (3e-15, 15e-12)
        model = DirectedSecondaryNoise((FractionalFrequencyNoise(*level),)*6)
        for backend in BACKENDS:
            for f in (1e-20, 1e-40, 1e-60, 1e-79):
                tm, oms = model.driver_psds(FrequencyAxis((f,)), low_cut_hz=f,
                                            high_cut_hz=f, backend=backend)
                expected = reference_psds(f, *level)
                self.near(tm[0, 0], expected[0], expected[0], 8*EPS)
                self.near(oms[0, 0], expected[1], expected[1], 8*EPS)
            for f in (1e-95, 1e-170, 1e-300):
                with self.assertRaises(ValueError):
                    model.driver_psds(FrequencyAxis((f,)), low_cut_hz=f,
                                      high_cut_hz=f, backend=backend)


if __name__ == "__main__":
    unittest.main()
