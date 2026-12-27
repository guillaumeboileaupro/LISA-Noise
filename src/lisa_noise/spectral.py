# SPDX-License-Identifier: GPL-3.0-only
"""Simplified normalized path-length noise model of Boileau et al. (2021)."""
from dataclasses import dataclass
from math import isfinite, pi


@dataclass(frozen=True)
class NormalizedNoiseLevels:
    """Reference levels of Eq. (38), arXiv:2105.04283v2.

    Position noise is normalized by length squared (Hz^-1); acceleration
    noise is normalized by length squared (s^-4 Hz^-1). These are power
    levels, not displacement/acceleration amplitude spectral densities.
    """
    position_psd: float = 3.6e-41
    acceleration_psd: float = 1.44e-48

    def __post_init__(self):
        if not all(isfinite(x) and x >= 0
                   for x in (self.position_psd, self.acceleration_psd)):
            raise ValueError("normalized PSD levels must be nonnegative and finite")

    def link_psds(self, frequency_hz: float) -> tuple[float, float]:
        """Return position and integrated acceleration PSD terms, in Hz^-1.

        Simplified low-frequency acceleration reddening only; no high
        frequency roll-up, optical reddening or modern mission noise claim.
        """
        if not isfinite(frequency_hz) or frequency_hz <= 0:
            raise ValueError("frequency must be positive and finite")
        try:
            acceleration = self.acceleration_psd
            if acceleration:
                for _ in range(4):
                    acceleration = (acceleration/frequency_hz)/(2*pi)
                acceleration *= 1+(4e-4/frequency_hz)**2
        except OverflowError as exc:
            raise ValueError("acceleration PSD outside floating-point range") from exc
        if not isfinite(acceleration) or (self.acceleration_psd > 0 and acceleration == 0):
            raise ValueError("acceleration PSD outside floating-point range")
        return self.position_psd, acceleration
