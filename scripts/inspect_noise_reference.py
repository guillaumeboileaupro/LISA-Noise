# SPDX-License-Identifier: GPL-3.0-only
"""Inspect a checksum-verified external HDF5 file without publishing its data."""
import argparse
import json
from pathlib import Path
import h5py
import numpy as np
from gw_core.reference_data import Artifact, verify


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    manifest = Path(__file__).resolve().parents[1] / "data/noise-4a.json"
    spec = Artifact(**json.loads(manifest.read_text())[0])
    path = args.directory / spec.filename
    print(json.dumps(verify(spec, path)))
    with h5py.File(path, "r") as file:
        def inspect(name, item):
            record = {"path": name, "attributes": {k: str(v)[:512] for k, v in item.attrs.items()}}
            if isinstance(item, h5py.Dataset):
                record.update(shape=item.shape, dtype=str(item.dtype))
                # Only test small contiguous slices; complete data validation follows.
                if item.size and item.dtype.kind in "fciub":
                    sample = item[tuple(slice(0, min(4, n)) for n in item.shape)]
                    record["sample_finite"] = bool(np.isfinite(sample).all())
            print(json.dumps(record))
        file.visititems(inspect)
        print(json.dumps({"root_attributes": {k: str(v)[:512] for k,v in file.attrs.items()},
                          "physics_qualified": False}))


if __name__ == "__main__":
    main()
