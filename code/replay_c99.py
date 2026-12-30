#!/usr/bin/env python3
"""
Standalone zero-dependency replay wrapper for the strict-C99 interval certifier
(`code/cert_ah_death.c`) of abelian-higgs-degree1-shape-mode-death.

Zero bare `assert` statements; no /tmp usage.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
import subprocess
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SRC_C = os.path.join(SCRIPT_DIR, "cert_ah_death.c")
CFLAGS = [
    "-std=c99",
    "-Wall",
    "-Wextra",
    "-Werror",
    "-ffp-contract=off",
    "-frounding-math",
    "-fno-fast-math",
    "-mno-fma",
    "-mno-80387",
    "-fno-builtin",
    "-fno-math-errno",
    "-O2",
]

CORRIDOR_SHARDS = [
    ("0.20", "0.225"),
    ("0.225", "0.25"),
    ("0.25", "0.30"),
    ("0.30", "0.35"),
    ("0.35", "0.43"),
    ("0.43", "0.52"),
    ("0.52", "0.61"),
    ("0.61", "0.70"),
    ("0.70", "0.90"),
    ("0.90", "1.00"),
    ("1.00", "1.10"),
    ("1.10", "1.51"),
    ("1.51", "1.75"),
    ("1.75", "1.88"),
    ("1.88", "2.00"),
    ("2.00", "2.125"),
    ("2.125", "2.25"),
    ("2.25", "2.375"),
    ("2.375", "2.50"),
    ("2.50", "2.625"),
    ("2.625", "2.75"),
    ("2.75", "2.8125"),
    ("2.8125", "2.875"),
    ("2.875", "2.90625"),
    ("2.90625", "2.9375"),
    ("2.9375", "2.96875"),
    ("2.96875", "2.985"),
    ("2.985", "3.00"),
]


def _run_shard(args_tuple):
    bin_path, a, b = args_tuple
    res = subprocess.run(
        [bin_path, "--corridor-range", a, b],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    if res.returncode != 0:
        raise RuntimeError(f"corridor shard [{a}, {b}] failed (rc={res.returncode}): {res.stderr}")
    return res.stdout


def main(argv=None):
    ap = argparse.ArgumentParser(description="Replay Abelian-Higgs zero-libm C99 certifier.")
    ap.add_argument("--mode", choices=["spot", "corridor"], required=True)
    args = ap.parse_args(argv)

    bin_path = os.path.join(SCRIPT_DIR, "cert_ah_death_replay")
    cmd = ["gcc"] + CFLAGS + ["-o", bin_path, SRC_C]
    comp = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if comp.returncode != 0:
        sys.stderr.write(comp.stderr)
        raise SystemExit(f"gcc compilation failed (rc={comp.returncode})")

    if args.mode == "spot":
        res = subprocess.run([bin_path, "--spot"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        sys.stdout.write(res.stdout)
        if res.stderr:
            sys.stderr.write(res.stderr)
        if res.returncode != 0:
            raise SystemExit(f"certifier --spot failed (rc={res.returncode})")
        return 0

    workers = min(len(CORRIDOR_SHARDS), int(os.environ.get("PAPER_CHECK_WORKERS", "4")))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        outputs = list(pool.map(_run_shard, [(bin_path, a, b) for a, b in CORRIDOR_SHARDS]))
    sys.stdout.write("".join(outputs))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
