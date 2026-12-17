"""Run paired neutral counters on four-tip trees at fixed mutation exposure.

From the repository root, set SLIMMER to the 1.8.0+ binary and run
python tests/wf_validation/check_descent.py. This is a diagnostic, with
Monte Carlo standard errors across independent trees. No cutoff is fitted.
"""
import argparse
import csv
import json
import os
from pathlib import Path
import random
import shutil
import sys
import tempfile
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import SLiMTree
from utils.engineOutputs import GENETIC_CODE

STATIONARY = ROOT / "Examples/Ex_1_Default_Simulation/stationary_distributions.csv"
N, CODONS, LENGTH = 100, 150, 0.6


def opportunities():
    # Under -N and JC all 64 codons are allowed. Of their 576 directed changes,
    # only sense-to-sense changes enter the two counters.
    moves = np.zeros(2)
    for a, aa in GENETIC_CODE.items():
        for b, bb in GENETIC_CODE.items():
            if "X" not in (aa, bb) and sum(x != y for x, y in zip(a, b)) == 1:
                moves[int(aa == bb)] += 1
    return moves / (64 * 9)


def simulate(binary, theta):
    mu = theta / (4 * N)
    args = ["slim-tree", "tree.nwk", str(STATIONARY), "--engine", "slimmer", "--slimmer", binary,
            "--dnds_method", "both", "-s", "--branch_calibration", "descent", "-N", "-g", str(CODONS),
            "-b", "20", "-n", str(N), "-v", str(mu), "-r", "0.000025", "--jobs", "2"]
    original = os.getcwd()
    with tempfile.TemporaryDirectory() as tmp, patch.object(sys, "argv", args):
        try:
            os.chdir(tmp)
            Path("tree.nwk").write_text("((A:0.6,B:0.6):0.6,(C:0.6,D:0.6):0.6);\n")
            SLiMTree.main()
            counts = np.zeros((2, 2))
            branches = 0
            for path in sorted(Path("slimmerRuns").glob("*.branch.json")):
                spec = json.loads(path.read_text())
                if spec["parent_pop_name"] is None:
                    continue
                if spec["generations"] != round(LENGTH / mu):
                    raise ValueError("unexpected branch duration")
                prefix = Path(spec["selection_dir"]) / spec["clade_name"]
                with open(str(prefix) + "_descent_dNdS.tsv") as f:
                    row = next(csv.DictReader(f, delimiter="\t"))
                    counts[0] += [float(row["Dn"]), float(row["Ds"])]
                with open(str(prefix) + "_dNdS.txt") as f:
                    counts[1] += [int(f.readline().split()[1]) for _ in range(2)]
                branches += 1
            if branches != 6:
                raise ValueError("expected six branches after burn-in")
            return counts / (branches * CODONS * 3 * LENGTH)
        finally:
            os.chdir(original)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replicates", type=int, default=8)
    parser.add_argument("--seed", type=int, default=1981)
    args = parser.parse_args()
    binary = shutil.which(os.environ.get("SLIMMER", "slimmer"))
    if not binary or args.replicates < 2:
        parser.error("set SLIMMER to a SLiMmer 1.8.0+ binary and use at least two replicates")
    binary = os.path.abspath(binary)
    random.seed(args.seed)
    np.random.seed(args.seed)
    expected = opportunities()
    for theta in (0.05, 0.6):
        rates = np.array([simulate(binary, theta) for _ in range(args.replicates)])
        for i, label in enumerate(("descent", "takeover")):
            ratios = rates[:, i] / expected
            pooled = rates[:, i].sum(axis=1) / expected.sum()
            summary = np.column_stack((ratios, pooled))
            mean = summary.mean(axis=0)
            se = summary.std(axis=0, ddof=1) / np.sqrt(args.replicates)
            print(f"theta={theta} {label} observed/expected (SE) " +
                  "  ".join(f"{k} {x:.4f} ({e:.4f})" for k, x, e in zip(("N", "S", "pooled"), mean, se)))


if __name__ == "__main__":
    main()
