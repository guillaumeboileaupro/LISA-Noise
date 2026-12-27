# SPDX-License-Identifier: GPL-3.0-only
from math import isfinite
from random import Random
from typing import Iterator


def white_noise_samples(count: int, standard_deviation: float, seed: int) -> Iterator[float]:
    """Generate an independent synthetic white-noise fixture in bounded memory."""
    if type(count) is not int or count < 0:
        raise ValueError("count must be a nonnegative integer")
    if not isfinite(standard_deviation) or standard_deviation < 0:
        raise ValueError("standard deviation must be finite and nonnegative")
    if type(seed) is not int:
        raise ValueError("seed must be an integer")
    rng = Random(seed)
    for _ in range(count):
        yield rng.gauss(0.0, standard_deviation)
