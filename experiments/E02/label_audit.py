"""Summarize the supplied per-cell observation table from the original H5AD."""
import argparse
import csv
import sys

import h5py
import numpy as np


def obs_values(group, name):
    obj = group[name]
    if isinstance(obj, h5py.Group):
        levels = obj["categories"].asstr()[:]
        codes = obj["codes"][:]
        return np.array([levels[c] if c >= 0 else "" for c in codes])
    if h5py.check_string_dtype(obj.dtype):
        return obj.asstr()[:]
    return obj[:]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("h5ad")
    args = parser.parse_args()
    with h5py.File(args.h5ad, "r") as handle:
        obs = handle["obs"]
        mouse = obs_values(obs, "mouse")
        individual = obs_values(obs, "celltype_custom_independant")
        voted = obs_values(obs, "celltype_custom_majority_voting")
        manual = obs_values(obs, "celltype_manual")
    before = np.array(["rete" in str(x).lower() for x in individual])
    after = np.array(["rete" in str(x).lower() for x in voted])
    unknown = np.array(["unknown" in str(x).lower() for x in manual])
    out = csv.writer(sys.stdout, delimiter="\t")
    out.writerow(["mouse", "retained", "rete_individual", "rete_voted", "rete_manual_unknown"])
    for label in sorted(set(mouse)):
        mask = mouse == label
        out.writerow([label, mask.sum(), (mask & before).sum(), (mask & after).sum(), (mask & before & unknown).sum()])


if __name__ == "__main__":
    main()
