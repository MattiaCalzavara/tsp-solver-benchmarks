"""Compare heuristic modes under a fixed time budget on seeded instances."""
import argparse
import csv
from pathlib import Path
import re
import subprocess
import sys
import time

METHODS = {
    "multistart": ["-m", "mnn", "-o"],
    "k-grasp": ["-m", "kg", "3", "0.1", "100", "-o"],
    "vns": ["-m", "mnn", "-o", "-r", "vns"],
}
COST = re.compile(r"FINAL_COST:\s*([0-9.]+)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", default="build/tsp", type=Path)
    parser.add_argument("--nodes", default=150, type=int)
    parser.add_argument("--seeds", default=[1, 2, 3], type=int, nargs="+")
    parser.add_argument("--seconds", default=2, type=int)
    args = parser.parse_args()
    if args.nodes < 4 or args.seconds < 1:
        parser.error("--nodes must be at least 4 and --seconds at least 1")
    rows = []
    for seed in args.seeds:
        for name, options in METHODS.items():
            command = [
                str(args.solver.resolve()), "-l", str(args.seconds), "-t", "1",
                "-s", str(seed), "-c", str(args.nodes), *options,
            ]
            start = time.perf_counter()
            result = subprocess.run(command, capture_output=True, text=True, check=True)
            match = COST.search(result.stdout + result.stderr)
            if match is None:
                raise RuntimeError(f"No tour cost reported by {name}: {result.stderr}")
            rows.append((seed, args.nodes, name, float(match[1]), time.perf_counter() - start))
    writer = csv.writer(sys.stdout)
    writer.writerow(("seed", "nodes", "method", "tour_cost", "wall_seconds"))
    writer.writerows(rows)


if __name__ == "__main__":
    main()
