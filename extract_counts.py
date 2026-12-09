"""Reproduce the two q=0 bars of Fig. 4f from the public Edmond archive."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import zipfile

import numpy as np
from scipy.io import loadmat

CHECKSUM = "c1b13637d4b35ec3ea8a9420cd537cd21d61d895c9e7a50700d871d8b96a8f2b"


def extract(archive):
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == CHECKSUM
    keys = ["ar_q", "ar_NeA_E", "ar_NeB_E", "ar_Ne_E",
            "ar_NeAB_q", "ar_NeAB_q_N1", "sel_px_N1"]
    with zipfile.ZipFile(archive) as source:
        payload = io.BytesIO(source.read("Fig 4/data_fig4_reduced.mat"))
    m = loadmat(payload, variable_names=keys)
    central = np.flatnonzero(m["ar_q"].ravel() == 0).item()
    selected = m["sel_px_N1"].ravel().astype(int) - 1
    assert np.array_equal(selected, np.arange(123, 142))
    records = {}
    for label, ix, pairs in [("all_energies", slice(None), "ar_NeAB_q"),
                             ("one_quantum_loss", selected, "ar_NeAB_q_N1")]:
        counts = {key: int(m[field][:, ix].sum(dtype=np.int64))
                  for key, field in [("heralds", "ar_Ne_E"), ("A", "ar_NeA_E"), ("B", "ar_NeB_E")]}
        counts["AB"] = int(m[pairs][:, central].sum(dtype=np.int64))
        records[label] = counts
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    print(json.dumps(extract(parser.parse_args().archive), indent=2))
