#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-only
"""Time and memory of correlated CSDs, block by block; one fresh process per case.

The sum of the traces is kept, not the CSD, so memory shows the working set.
"""
import argparse
import json
import resource
import time

import numpy as np

from lisa_noise.correlated import (SharedModes, covariance_blocks, reduced_link_graph,
                                   secondary_psds, split_sideband_graph)
from lisa_noise.fractional_frequency import FractionalFrequencyNoise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--graph", choices=("links", "sidebands"), default="links")
    parser.add_argument("--backend", choices=("rust", "python"), default="rust")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--bins", type=int, default=20000)
    parser.add_argument("--block-mib", type=int, default=16)
    args = parser.parse_args()
    if args.graph == "links":
        graph = reduced_link_graph()
        psds = secondary_psds([FractionalFrequencyNoise()]*6)
    else:
        graph = split_sideband_graph(np.linspace(-4e-7, 4e-7, 30), np.ones(6), np.full(6, 8e-6))

        def psds(f):
            return np.broadcast_to(1e-40*(1+(1e-3/f[:, None])**2), (len(f), len(graph.primitives)))
    shape = (len(graph.primitives), 2)
    modes = SharedModes(np.full(shape, .5), np.zeros(shape))
    f = np.linspace(1e-5, .1, args.bins)
    before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    start, total = time.perf_counter(), 0.
    for _, block in covariance_blocks(graph, f, psds, np.full(6, 8.3), modes, backend=args.backend,
                                      workers=args.workers, max_block_bytes=args.block_mib*2**20):
        total += float(np.einsum("fii->", block).real)
    print(json.dumps(vars(args) | {
        "elapsed_s": round(time.perf_counter()-start, 4), "trace_sum": total,
        "peak_rss_added_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss-before,
        "dense_csd_bytes": 16*args.bins*len(graph.channels)**2}, sort_keys=True))


if __name__ == "__main__":
    main()
