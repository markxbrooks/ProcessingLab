#!/usr/bin/env python3
"""Classify XDS observations missing from PL by XY+frame match.

Matches XDS_ASCII.HKL to a PL ``correct.mtz`` (or ``process.mtz``) by
detector position and frame — not ASU keys. Geometric classes are tagged
first; remaining misses are matched to ``process_omits.csv`` reasons from
an instrumented PROCESS pass.

Reasons in the omit ledger:
  1 = !ok / failed box
  2 = too few background
  3 = MINFRAC
  4 = overlap (all slices dropped at partial sum)
  5 = sweep-edge partial

Usage::

  ccp4-python classify_pl_misses.py \\
      --session $S --pl-mtz $S/pl_lpfloor/correct.mtz \\
      --xds-ascii $S/xds/XDS_ASCII.HKL \\
      --omits $S/pl_s3class/process_omits.csv
"""
from __future__ import annotations

import argparse
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import gemmi
import numpy as np

REASON_NAME = {
    1: "not_ok",
    2: "few_bg",
    3: "minfrac",
    4: "overlap_sum",
    5: "sweep_edge",
}

SHELLS = ("d>6", "6-3", "3-2", "2-1.5", "d<1.5")


def shell_of(d: float) -> str:
    if d > 6:
        return "d>6"
    if d > 3:
        return "6-3"
    if d > 2:
        return "3-2"
    if d > 1.5:
        return "2-1.5"
    return "d<1.5"


def dsp(h: int, k: int, l: int, a: float, c: float) -> float:
    return 1.0 / math.sqrt((h * h + k * k) / (a * a) + l * l / (c * c))


def near_gap(x: float, y: float, tol: float = 5.0) -> bool:
    xs = [1028 + 6 + i * (1028 + 12) for i in range(3)]
    ys = [512 + 6 + j * (512 + 12) for j in range(7)]
    return any(abs(x - gx) <= tol for gx in xs) or any(
        abs(y - gy) <= tol for gy in ys
    )


def near_edge(x: float, y: float, nx: int, ny: int, tol: float = 8.0) -> bool:
    return x < tol or y < tol or x > nx - tol or y > ny - tol


def load_pl_keys(path: Path) -> tuple[set[tuple[int, int, int]], int]:
    m = gemmi.read_mtz_file(str(path))
    idx = {c.label: i for i, c in enumerate(m.columns)}
    data = np.array(m)
    keys: set[tuple[int, int, int]] = set()
    n = 0
    for row in data:
        if "FLAG" in idx and int(row[idx["FLAG"]]) != 0:
            continue
        if row[idx["SIGI"]] <= 0:
            continue
        b = int(row[idx["BATCH"]])
        x = row[idx["XDET"]] + 1
        y = row[idx["YDET"]] + 1
        keys.add((b, int(round(x)), int(round(y))))
        n += 1
    return keys, n


def load_xds(path: Path) -> list[tuple[int, int, int, float, float, float]]:
    out: list[tuple[int, int, int, float, float, float]] = []
    hdr = True
    with path.open() as f:
        for line in f:
            if hdr:
                if line.startswith("!END_OF_HEADER"):
                    hdr = False
                continue
            if line.startswith("!END_OF_DATA"):
                break
            p = line.split()
            if len(p) < 8 or float(p[4]) <= 0:
                continue
            out.append(
                (
                    int(float(p[0])),
                    int(float(p[1])),
                    int(float(p[2])),
                    float(p[5]),
                    float(p[6]),
                    float(p[7]),
                )
            )
    return out


def load_omits(path: Path) -> dict[tuple[int, int, int], int]:
    """Map (batch, round(x+1), round(y+1)) → reason (PL XDET is 0-based)."""
    om: dict[tuple[int, int, int], int] = {}
    with path.open() as f:
        next(f)  # header
        for line in f:
            b_s, x_s, y_s, r_s = line.strip().split(",")
            b = int(b_s)
            x = float(x_s) + 1.0
            y = float(y_s) + 1.0
            reason = int(r_s)
            key = (b, int(round(x)), int(round(y)))
            # Prefer lower reason codes when collisions happen (!ok before edge).
            prev = om.get(key)
            if prev is None or reason < prev:
                om[key] = reason
    return om


def found_in(
    keys: set[tuple[int, int, int]], b: int, x: float, y: float, tol: int = 2, bt: int = 2
) -> bool:
    ix, iy = int(round(x)), int(round(y))
    for db in range(-bt, bt + 1):
        for dx in range(-tol, tol + 1):
            for dy in range(-tol, tol + 1):
                if (b + db, ix + dx, iy + dy) in keys:
                    return True
    return False


def match_omit(
    om: dict[tuple[int, int, int], int], b: int, x: float, y: float, tol: int = 2, bt: int = 2
) -> int | None:
    ix, iy = int(round(x)), int(round(y))
    best = None
    for db in range(-bt, bt + 1):
        for dx in range(-tol, tol + 1):
            for dy in range(-tol, tol + 1):
                r = om.get((b + db, ix + dx, iy + dy))
                if r is None:
                    continue
                if best is None or r < best:
                    best = r
    return best


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pl-mtz", type=Path, required=True)
    ap.add_argument("--xds-ascii", type=Path, required=True)
    ap.add_argument("--omits", type=Path, required=True)
    ap.add_argument("--a", type=float, default=57.94)
    ap.add_argument("--c", type=float, default=150.27)
    ap.add_argument("--nx", type=int, default=4148)
    ap.add_argument("--ny", type=int, default=4362)
    ap.add_argument("--cx", type=float, default=2214.8)
    ap.add_argument("--cy", type=float, default=2306.1)
    args = ap.parse_args()

    pl, pl_n = load_pl_keys(args.pl_mtz)
    print(f"PL keys: {len(pl)} (from {pl_n} obs)")
    xds = load_xds(args.xds_ascii)
    print(f"XDS: {len(xds)}")
    om = load_omits(args.omits)
    print(f"omit keys: {len(om)} (from {args.omits})")

    miss: list[tuple[int, int, int, float, float, float]] = []
    matched = 0
    for h, k, l, x, y, z in xds:
        b = int(round(z))
        if found_in(pl, b, x, y):
            matched += 1
        else:
            miss.append((h, k, l, x, y, z))
    print(f"matched {matched} missed {len(miss)} ({100 * len(miss) / len(xds):.2f}%)")
    print(f"count ratio PL/XDS={pl_n / len(xds):.4f}")

    geo = Counter()
    by_shell: dict[str, Counter] = defaultdict(Counter)
    for h, k, l, x, y, z in miss:
        tags: list[str] = []
        if near_gap(x, y):
            tags.append("module_gap")
        if near_edge(x, y, args.nx, args.ny):
            tags.append("det_edge")
        # The zero layer (q perpendicular to the spindle) images as a line
        # of constant detector-fast coordinate through the beam centre, so
        # for this Eiger -- rotation axis along fast -- it is |x - cx|, not
        # |y - cy|. Testing the perpendicular line found 25 of 114k misses
        # and hid the inverted exclude_cusp cull inside other_unmatched for
        # a whole Stage 3 pass; the band's median |x - cx| is 29 px against
        # 870 px for everything else. Use pl_miss_geometry.py to test
        # |axis.qhat| directly rather than inferring it from XY.
        if abs(x - args.cx) < 40:
            tags.append("zero_layer")
        if abs(y - args.cy) < 40:
            tags.append("spindle_line")
        if z <= 5 or z >= 2395:
            tags.append("sweep_end")
        if not tags:
            reason = match_omit(om, int(round(z)), x, y)
            if reason is None:
                tags.append("other_unmatched")
            else:
                tags.append(REASON_NAME.get(reason, f"reason_{reason}"))
        for t in tags:
            geo[t] += 1
        d = dsp(h, k, l, args.a, args.c) if (h or k or l) else 99.0
        sh = shell_of(d)
        for t in tags:
            by_shell[sh][t] += 1

    print("classification of misses (primary tags; geometric first):")
    for t, n in geo.most_common():
        print(f"  {t:16s} {n:7d} ({100 * n / len(miss):5.1f}%)")

    print("by shell × class:")
    for sh in SHELLS:
        c = by_shell[sh]
        if not c:
            continue
        parts = ", ".join(f"{k}={v}" for k, v in c.most_common())
        print(f"  {sh}: {parts}")

    # Largest recoverable (non-geometric) class.
    recoverable = {
        k: v
        for k, v in geo.items()
        if k
        in {
            "not_ok",
            "few_bg",
            "minfrac",
            "overlap_sum",
            "sweep_edge",
            "other_unmatched",
            "zero_layer",
        }
    }
    if recoverable:
        top = max(recoverable, key=recoverable.get)
        print(
            f"largest recoverable class: {top} ({recoverable[top]} of {len(miss)} misses)"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
