#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-only
"""Bounded Linux end-to-end benchmark; run each backend in a fresh process."""
import argparse
import json
import resource
import time
import numpy as np
from gw_core.contracts import FrequencyAxis
from lisa_noise.directed_secondary import DirectedSecondaryNoise
from lisa_noise.fractional_frequency import FractionalFrequencyNoise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--backend", choices=("rust", "python"), default="rust")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--bins", type=int, default=20000)
    args = parser.parse_args()
    if args.bins < 2:
        parser.error("at least two bins are required")
    axis = FrequencyAxis(tuple(np.geomspace(1e-6,.1,args.bins)))
    model = DirectedSecondaryNoise(tuple(FractionalFrequencyNoise((2.5+.2*i)*1e-15,
                                                                   (11.+i)*1e-12)
                                         for i in range(6)))
    start = time.perf_counter()
    result = model.static_link_spectrum(
        axis, np.array([8.1,8.6,8.2,8.51,8.3,8.4]), low_cut_hz=1e-6,
        high_cut_hz=.1, backend=args.backend, workers=args.workers)
    elapsed = time.perf_counter()-start
    print(json.dumps({"backend": args.backend, "workers": args.workers, "bins": args.bins,
                      "elapsed_s": elapsed, "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                      "dense_output_bytes": result.values.nbytes,
                      "trace_sum": float(result.values.diagonal(axis1=1,axis2=2).real.sum())},
                     sort_keys=True))


if __name__ == "__main__":
    main()
