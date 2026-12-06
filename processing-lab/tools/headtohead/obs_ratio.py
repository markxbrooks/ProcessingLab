#!/usr/bin/env python3
"""Stage 3 gate: observations per resolution shell, PL against a reference.

    ccp4-python obs_ratio.py <pl.mtz> <reference.mtz|XDS_ASCII.HKL> [more...]

Counts unmerged observations per shell straight from each file, so unlike
``pl_miss_geometry.py`` nothing here depends on a cross-program match
tolerance -- it answers "how many", not "which ones". The first file is the
one under test; every later file is a column to compare it against, and the
gate (>= 0.98 in every shell to 1.5 A) is judged against the FIRST
reference given, which for Stage 3 is DIALS.

A reference may be an MTZ or an ``XDS_ASCII.HKL``; the extension decides.
Observations with a non-zero FLAG or a non-positive sigma are dropped, as
the merge would drop them.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import gemmi
import numpy as np

# Shell edges in Angstrom, high-resolution end last. The gate is written to
# 1.5 A, so the table stops there.
EDGES = [20.0, 6.0, 4.0, 3.0, 2.5, 2.2, 2.0, 1.8, 1.65, 1.5]
GATE = 0.98


def shell_counts(res: np.ndarray) -> list[int]:
    return [int(((res <= lo) & (res > hi)).sum())
            for lo, hi in zip(EDGES, EDGES[1:])]


def from_mtz(path: Path) -> tuple[list[int], int]:
    mtz = gemmi.read_mtz_file(str(path))
    idx = {c.label: i for i, c in enumerate(mtz.columns)}
    data = np.array(mtz, copy=False)
    keep = np.ones(len(data), bool)
    if "FLAG" in idx:
        keep &= data[:, idx["FLAG"]].astype(int) == 0
    for sig in ("SIGI", "SIGI_1", "SIGIPR"):
        if sig in idx:
            keep &= data[:, idx[sig]] > 0
            break
    return shell_counts(mtz.make_d_array()[keep]), int(keep.sum())


def from_xds(path: Path) -> tuple[list[int], int]:
    """Resolution from the header cell, so no PL geometry is involved."""
    hkl: list[tuple[int, int, int]] = []
    cell = None
    reading = True
    with path.open() as fh:
        for line in fh:
            if reading:
                if line.startswith("!UNIT_CELL_CONSTANTS="):
                    cell = [float(v) for v in line.partition("=")[2].split()]
                elif line.startswith("!END_OF_HEADER"):
                    reading = False
                continue
            if line.startswith("!END_OF_DATA"):
                break
            p = line.split()
            if len(p) < 5 or float(p[4]) <= 0:
                continue
            hkl.append((int(float(p[0])), int(float(p[1])), int(float(p[2]))))
    if cell is None:
        raise SystemExit(f"{path}: no !UNIT_CELL_CONSTANTS in header")
    a, c = cell[0], cell[2]
    m = np.array(hkl, float)
    res = 1.0 / np.sqrt((m[:, 0] ** 2 + m[:, 1] ** 2) / a ** 2
                        + m[:, 2] ** 2 / c ** 2)
    return shell_counts(res), len(hkl)


def load(path: Path) -> tuple[list[int], int]:
    return from_xds(path) if path.suffix.upper() == ".HKL" else from_mtz(path)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("under_test", type=Path)
    ap.add_argument("references", type=Path, nargs="+")
    ap.add_argument("--names", nargs="+", default=None,
                    help="labels, one per file including the one under test")
    args = ap.parse_args()

    paths = [args.under_test, *args.references]
    names = args.names or [p.parent.name or p.stem for p in paths]
    if len(names) != len(paths):
        raise SystemExit("--names needs one label per file")

    counts, totals = {}, {}
    for name, path in zip(names, paths):
        counts[name], totals[name] = load(path)
        print(f"{name:14s} total {totals[name]:8d}   to 1.5 A "
              f"{sum(counts[name]):8d}")

    test, gate_ref = names[0], names[1]
    head = f"\n{'shell (A)':>14s} {test:>10s}"
    for n in names[1:]:
        head += f" {n:>10s}"
    for n in names[1:]:
        head += f" {'/' + n[:7]:>9s}"
    print(head + "  gate")

    worst = None
    for i, (lo, hi) in enumerate(zip(EDGES, EDGES[1:])):
        row = f"{lo:6.2f}-{hi:5.2f} {counts[test][i]:10d}"
        for n in names[1:]:
            row += f" {counts[n][i]:10d}"
        for n in names[1:]:
            r = counts[test][i] / counts[n][i] if counts[n][i] else 0.0
            row += f" {r:9.3f}"
        g = (counts[test][i] / counts[gate_ref][i]
             if counts[gate_ref][i] else 0.0)
        worst = g if worst is None else min(worst, g)
        print(row + f"  {'ok' if g >= GATE else 'FAIL'}")

    print(f"\nworst shell {test}/{gate_ref} to 1.5 A: {worst:.3f} "
          f"(gate needs >= {GATE}) -> {'PASS' if worst >= GATE else 'FAIL'}")
    for n in names[1:]:
        print(f"  overall to 1.5 A {test}/{n}: "
              f"{sum(counts[test]) / sum(counts[n]):.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
