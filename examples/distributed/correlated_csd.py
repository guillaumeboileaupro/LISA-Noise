# SPDX-License-Identifier: GPL-3.0-only
"""Split one correlated link CSD between independent batch tasks.

  prepare RUN ...    write RUN/plan.json: model, frequency grid and rows of each task
  task RUN INDEX     compute one part; does nothing if it is already complete
  merge RUN          check every part and write RUN/csd.c128

Tasks share only the RUN directory. A killed task leaves no partial result, so
it can simply be submitted again. The output holds little-endian complex
doubles, 6 x 6 per frequency, links 12, 21, 13, 31, 23, 32 (sender first).
Edit model() for another noise model: it is part of the plan through its digest.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys

import numpy as np
from lisa_noise.correlated import SharedModes, covariance_blocks, reduced_link_graph, secondary_psds
from lisa_noise.fractional_frequency import FractionalFrequencyNoise

BIN = 16*36


def model():
    """Nominal levels, with one illustrative driver shared by all test masses."""
    graph = reduced_link_graph()
    weights = np.zeros((len(graph.primitives), 1))
    weights[:6] = .5
    modes = SharedModes(weights, np.zeros_like(weights))
    return graph, secondary_psds([FractionalFrequencyNoise()]*6), np.linspace(8.1, 8.6, 6), modes


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        while data := stream.read(2**20):
            h.update(data)
    return h.hexdigest()


def write(path, save):
    """Write under a temporary name, then rename: a file is complete or absent."""
    temporary = path.with_name(f".{path.name}.{os.uname().nodename}.{os.getpid()}")
    try:
        with open(temporary, "wb") as stream:
            save(stream)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def write_json(path, value):
    write(path, lambda s: s.write((json.dumps(value, indent=2)+"\n").encode()))


def prepare(run, a):
    if not 1 <= a.tasks <= a.bins or not a.first_bin >= 1 or not 0 < a.spacing_hz < np.inf:
        raise SystemExit("positive frequencies and between one task and one task per bin required")
    (run/"parts").mkdir(parents=True, exist_ok=True)
    plan = dict(script_sha256=digest(__file__), first_bin=a.first_bin, bins=a.bins, spacing_hz=a.spacing_hz,
                edges=[a.bins*i//a.tasks for i in range(a.tasks+1)])
    path = run/"plan.json"
    if path.exists() and json.loads(path.read_text()) != plan:
        raise SystemExit(f"{path} describes another computation: use a new directory")
    write_json(path, plan)
    print(f"{a.tasks} tasks, {a.bins} frequencies")


def load(run):
    path = run/"plan.json"
    plan = json.loads(path.read_text())
    if plan["script_sha256"] != digest(__file__):
        raise SystemExit("this script changed since prepare")
    return plan, digest(path)


def complete(run, plan, plan_id, index):
    """True if a part exists, belongs to this plan and is intact."""
    data, record = (run/"parts"/f"{index:05d}.{x}" for x in ("c128", "json"))
    if not data.exists() or not record.exists():
        return False
    first, stop = plan["edges"][index:index+2]
    r = json.loads(record.read_text())
    return r["plan_sha256"] == plan_id and data.stat().st_size == BIN*(stop-first) and r["sha256"] == digest(data)


def task(run, index, workers, block_mib):
    plan, plan_id = load(run)
    if not 0 <= index < len(plan["edges"])-1:
        raise SystemExit("no such task")
    if complete(run, plan, plan_id, index):
        print(f"part {index} already complete")
        return
    first, stop = plan["edges"][index:index+2]
    f = (plan["first_bin"]+np.arange(first, stop))*plan["spacing_hz"]
    graph, psds, light_times_s, modes = model()

    def save(stream):
        for _, block in covariance_blocks(graph, f, psds, light_times_s, modes,
                                          max_block_bytes=block_mib*2**20, workers=workers):
            stream.write(block.astype("<c16", copy=False).tobytes())
    data = run/"parts"/f"{index:05d}.c128"
    write(data, save)
    write_json(data.with_suffix(".json"), dict(plan_sha256=plan_id, sha256=digest(data)))
    print(f"part {index}: bins {first} to {stop} on {os.uname().nodename}")


def merge(run):
    plan, plan_id = load(run)
    count = len(plan["edges"])-1
    missing = [i for i in range(count) if not complete(run, plan, plan_id, i)]
    if missing:
        raise SystemExit("incomplete parts, submit again: "+",".join(map(str, missing)))

    def save(stream):
        for i in range(count):
            with open(run/"parts"/f"{i:05d}.c128", "rb") as part:
                while data := part.read(2**24):
                    stream.write(data)
    write(run/"csd.c128", save)
    print(f"{run/'csd.c128'}: {plan['bins']} frequencies")


def main(arguments=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    p = {name: commands.add_parser(name) for name in ("prepare", "task", "merge")}
    for x in p.values():
        x.add_argument("run", type=Path)
    p["prepare"].add_argument("--first-bin", type=int, default=1000)
    p["prepare"].add_argument("--bins", type=int, required=True)
    p["prepare"].add_argument("--spacing-hz", type=float, required=True)
    p["prepare"].add_argument("--tasks", type=int, required=True)
    p["task"].add_argument("index", type=int)
    p["task"].add_argument("--workers", type=int, default=1)
    p["task"].add_argument("--block-mib", type=int, default=16)
    a = parser.parse_args(arguments)
    if a.command == "prepare":
        prepare(a.run, a)
    elif a.command == "task":
        task(a.run, a.index, a.workers, a.block_mib)
    else:
        merge(a.run)


if __name__ == "__main__":
    sys.exit(main())
