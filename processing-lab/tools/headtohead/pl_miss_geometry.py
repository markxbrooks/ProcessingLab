#!/usr/bin/env python3
"""Geometric discriminators for the XDS observations PL is missing.

    ccp4-python pl_miss_geometry.py <pl.mtz> <XDS_ASCII.HKL>

``classify_pl_misses.py`` answers "which omit reason did PL record"; this
answers "where in diffraction geometry do the misses sit", which is what
finds a cull whose sense is wrong. It needs no PL instrumentation — only
the MTZ and the reference file — and reads its whole geometry from the
``XDS_ASCII.HKL`` header, so nothing depends on PL's own refinement.

It reports three things.

**1. Match-window sensitivity.** The miss rate at a range of XY/frame
tolerances. A miss rate that keeps falling as the window grows is a
matching artifact, not a deficit. On thaumatin going from ±2 frames/±2 px
to ±8/±6 moved 7.60% → 6.74%, so about 0.9 pp of the published figure was
the window.

**2. ζ** (``|m2·e1| / |e1|``, ``e1 = s1 × s0``), against
``ReflectionPredictor``'s ``min_zeta``. Small ζ is the long-path blind
region.

**3. |axis·q̂|**, which ``exclude_cusp`` thresholds. This is the one that
matters: ``|axis·q̂| → 1`` is the blind cone, ``→ 0`` is the zero layer.
Reporting the miss rate in bands either side of ``cusp_fraction`` shows at
once whether the cull is on the right end — a cliff at the threshold is
the signature.

Resolution is reported in and out of the Stage 3 gate's 1.5 Å range: on
thaumatin 26.8% of XDS's observations are beyond it and must not be
counted against that gate.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path

import gemmi
import numpy as np


def read_xds(path: Path):
    """Header dict and (hkl, x, y, z) arrays for observations with σ > 0."""
    hdr: dict[str, str] = {}
    rows = []
    reading = True
    with path.open() as fh:
        for line in fh:
            if reading:
                if line.startswith("!END_OF_HEADER"):
                    reading = False
                elif line.startswith("!") and "=" in line:
                    key, _, val = line[1:].partition("=")
                    hdr[key.strip()] = val.strip()
                continue
            if line.startswith("!END_OF_DATA"):
                break
            p = line.split()
            # A negative σ is an XDS misfit; skip as the merge would.
            if len(p) < 8 or float(p[4]) <= 0:
                continue
            rows.append(
                (int(float(p[0])), int(float(p[1])), int(float(p[2])),
                 float(p[5]), float(p[6]), float(p[7]))
            )
    a = np.array(rows, float)
    return hdr, a[:, :3], a[:, 3], a[:, 4], a[:, 5]


def pl_buckets(path: Path):
    """PL accepted observations as an 8×8-px bucket map keyed by batch."""
    mtz = gemmi.read_mtz_file(str(path))
    idx = {c.label: i for i, c in enumerate(mtz.columns)}
    data = np.array(mtz, copy=False)
    keep = np.ones(len(data), bool)
    if "FLAG" in idx:
        keep &= data[:, idx["FLAG"]].astype(int) == 0
    keep &= data[:, idx["SIGI"]] > 0
    buck: dict[tuple[int, int, int], list[tuple[int, int]]] = defaultdict(list)
    for b, x, y in zip(
        data[keep, idx["BATCH"]].astype(int),
        np.rint(data[keep, idx["XDET"]] + 1).astype(int),
        np.rint(data[keep, idx["YDET"]] + 1).astype(int),
    ):
        buck[(b, x >> 3, y >> 3)].append((x, y))
    return buck, int(keep.sum())


def nearest(buck, b: int, x: float, y: float, bt: int, xyt: int):
    """(|Δframe|, Chebyshev Δpx) of the closest PL observation, or None."""
    ix, iy = int(round(x)), int(round(y))
    best = None
    for db in range(-bt, bt + 1):
        for gx in range((ix - xyt) >> 3, ((ix + xyt) >> 3) + 1):
            for gy in range((iy - xyt) >> 3, ((iy + xyt) >> 3) + 1):
                for px, py in buck.get((b + db, gx, gy), ()):
                    dxy = max(abs(px - ix), abs(py - iy))
                    if dxy <= xyt:
                        cand = (abs(db), dxy)
                        if best is None or cand < best:
                            best = cand
    return best


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("pl_mtz", type=Path)
    ap.add_argument("xds_ascii", type=Path)
    ap.add_argument("--min-zeta", type=float, default=0.05,
                    help="ReflectionPredictor min_zeta (default 0.05)")
    ap.add_argument("--cusp-fraction", type=float, default=0.035,
                    help="PROCESS cusp_fraction (default 0.035)")
    ap.add_argument("--frames", type=int, default=8, help="widest |Δframe|")
    ap.add_argument("--px", type=int, default=6, help="widest Δpx")
    args = ap.parse_args()

    hdr, hkl, xx, yy, zz = read_xds(args.xds_ascii)
    vec = lambda k: np.array([float(v) for v in hdr[k].split()])
    m2 = vec("ROTATION_AXIS")
    m2 /= np.linalg.norm(m2)
    lam = float(hdr["X-RAY_WAVELENGTH"])
    s0 = vec("INCIDENT_BEAM_DIRECTION")
    s0 = s0 / np.linalg.norm(s0) / lam
    amat = np.column_stack([vec("UNIT_CELL_A-AXIS"), vec("UNIT_CELL_B-AXIS"),
                            vec("UNIT_CELL_C-AXIS")])
    astar = np.linalg.inv(amat).T
    osc = float(hdr["OSCILLATION_RANGE"])
    phi0 = float(hdr["STARTING_ANGLE"])
    frame0 = float(hdr["STARTING_FRAME"])
    cell = [float(v) for v in hdr["UNIT_CELL_CONSTANTS"].split()]
    a_len, c_len = cell[0], cell[2]

    q0 = hkl @ astar.T
    qn = np.linalg.norm(q0, axis=1)
    # |axis·q̂| is invariant under the sweep rotation, so no φ is needed.
    axial = np.abs(q0 @ m2) / np.maximum(qn, 1e-30)

    phi = np.radians(phi0 + (zz - frame0) * osc)
    cos, sin = np.cos(phi)[:, None], np.sin(phi)[:, None]
    bm2 = np.broadcast_to(m2, q0.shape)
    q = (q0 * cos + np.cross(bm2, q0) * sin
         + bm2 * (q0 @ m2)[:, None] * (1.0 - cos))
    e1 = np.cross(q + s0, np.broadcast_to(s0, q.shape))
    zeta = np.abs(e1 @ m2) / np.maximum(np.linalg.norm(e1, axis=1), 1e-30)

    dres = 1.0 / np.sqrt((hkl[:, 0] ** 2 + hkl[:, 1] ** 2) / a_len ** 2
                         + hkl[:, 2] ** 2 / c_len ** 2)

    buck, n_pl = pl_buckets(args.pl_mtz)
    print(f"PL accepted {n_pl}   XDS {len(hkl)}   "
          f"count ratio {n_pl / len(hkl):.4f}")
    near = [nearest(buck, int(round(z)), x, y, args.frames, args.px)
            for x, y, z in zip(xx, yy, zz)]
    dfr = np.array([-1 if n is None else n[0] for n in near])
    dpx = np.array([-1 if n is None else n[1] for n in near])
    ingate = dres > 1.5

    print(f"\n=== 1. miss rate vs match window ===")
    print(f"{'window':>16s} {'all':>9s} {'d>1.5A':>9s} {'d<1.5A':>9s}")
    for bt in sorted({2, 3, 4, args.frames}):
        for xyt in sorted({2, 4, args.px}):
            ok = (dfr >= 0) & (dfr <= bt) & (dpx <= xyt)
            print(f"  +-{bt}f +-{xyt}px   {100 * (~ok).mean():7.2f}% "
                  f"{100 * (~ok & ingate).sum() / ingate.sum():8.2f}% "
                  f"{100 * (~ok & ~ingate).sum() / (~ingate).sum():8.2f}%")

    # Everything below uses a mid-range window: tight enough to mean
    # "the same spot", wide enough that centroid scatter is not counted.
    miss = ~((dfr >= 0) & (dfr <= 3) & (dpx <= 4))
    print(f"\nusing +-3f/+-4px: missed {miss.sum()} ({100 * miss.mean():.2f}%), "
          f"in-gate {100 * miss[ingate].mean():.2f}%")

    def bands(name, val, edges, cut, cut_is_upper):
        print(f"\n=== {name} ===")
        for lo, hi in zip(edges, edges[1:]):
            b = (val >= lo) & (val < hi)
            if not b.sum():
                continue
            culled = hi <= cut if cut_is_upper else lo >= cut
            print(f"  {lo:6.3f}-{hi:6.3f}: n={b.sum():8d}  "
                  f"miss {100 * miss[b].mean():6.2f}%"
                  f"{'   <- culled' if culled else ''}")
        band = val < cut if cut_is_upper else val > cut
        if band.sum():
            print(f"  band holds {band.sum()} obs ({100 * band.mean():.2f}% of "
                  f"XDS); PL misses {100 * miss[band].mean():.2f}% of them; "
                  f"{100 * (miss & band).sum() / max(miss.sum(), 1):.1f}% of "
                  f"all misses, {100 * (miss & band & ingate).sum() / max((miss & ingate).sum(), 1):.1f}% of in-gate")
            print(f"  in-gate miss rate without the band: "
                  f"{100 * (miss & ingate & ~band).sum() / ingate.sum():.2f}%")

    bands(f"2. zeta (min_zeta = {args.min_zeta})", zeta,
          [0, .02, .05, .08, .12, .2, .35, .6, 1.01], args.min_zeta, True)
    bands(f"3. |axis.qhat| (exclude_cusp culls < {args.cusp_fraction}; the "
          f"blind cone is the OTHER end, near 1)", axial,
          [0, .01, .02, .035, .05, .08, .15, .3, .5, .75, 1.01],
          args.cusp_fraction, True)

    print("\n=== 4. resolution ===")
    for lo, hi in [(6, 99), (3, 6), (2, 3), (1.5, 2), (0, 1.5)]:
        b = (dres > lo) & (dres <= hi)
        if b.sum():
            print(f"  d {lo:4.1f}-{hi:<4.1f}A: n={b.sum():8d}  "
                  f"miss {100 * miss[b].mean():6.2f}%")
    print(f"  beyond the Stage 3 gate's 1.5 A: {(~ingate).sum()} obs "
          f"({100 * (~ingate).mean():.1f}% of XDS) — not countable against it")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
