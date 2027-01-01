# SPDX-License-Identifier: GPL-3.0-only
"""Check installed LISA-Noise packages, without the repository on the path.

Run it with the Python of the installation: python -I check_installation.py
"""
from importlib.metadata import version
from pathlib import Path
import platform
import sysconfig

import numpy as np
import gw_constants
import gw_core
import lisa_noise
import lisa_noise_native
from lisa_noise.correlated import SharedModes, covariance_blocks, reduced_link_graph, secondary_psds
from lisa_noise.fractional_frequency import FractionalFrequencyNoise
from lisa_noise.noise_evidence import build

site = {Path(sysconfig.get_path(k)).resolve() for k in ("purelib", "platlib")}
for module in (gw_constants, gw_core, lisa_noise, lisa_noise_native):
    assert site & set(Path(module.__file__).resolve().parents), f"{module.__file__} is not installed"
graph = reduced_link_graph()
f = np.geomspace(1e-5, .1, 500)
modes = SharedModes(np.full((12, 2), .5), np.arange(24.).reshape(12, 2))
native, reference = (np.concatenate([block for _, block in covariance_blocks(
    graph, f, secondary_psds([FractionalFrequencyNoise()]*6), np.linspace(8.1, 8.6, 6), modes,
    max_block_bytes=2**20, backend=backend)]) for backend in ("rust", "python"))
scale = np.sqrt(np.einsum("fii->fi", reference).real)
error = float(np.max(abs(native-reference)/scale[:, :, None]/scale[:, None, :]))
assert error < 2e-14, error
_, evidence = build(20270101)
assert evidence["passed"], evidence["checks"]
print(f"Python {platform.python_version()}, {' '.join(platform.libc_ver())}, numpy {np.__version__}: "
      f"lisa-noise {version('lisa-noise')}, lisa-noise-native {version('lisa-noise-native')}, "
      f"native minus reference {error:.1e}")
