#!/usr/bin/env python3
"""Residual-map diagnosis from PROFILE SHOEBOX capture.

    ccp4-python profile_residual.py <profile_shoeboxes/> [--max-print 8]
                                   [--beam-px X,Y] [--deep]

Reconstructs R = D − (B + k P) on valid peak pixels (and optional φ stack
layers with the central-slice model). With --deep, reports tails and
breakdowns by I/σ, partiality, φ index, detector radius, and valid-pixel
fraction. Capture should come from PROFILE HOLDOUT eval blocks so the
profile was not trained on these pixels. φ stacks are exploratory.
"""
from __future__ import annotations

import argparse
import csv
import math
import struct
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

MAGIC = b"PLSHBX01"


def load_index(dir_path: Path):
    rows = []
    with open(dir_path / "index.csv") as fh:
        for r in csv.DictReader(fh):
            rows.append(r)
    return rows


def load_box(bin_fh, offset: int):
    bin_fh.seek(offset)
    id_, side, nphi = struct.unpack("<iii", bin_fh.read(12))
    npix = side * side
    D = np.frombuffer(bin_fh.read(npix * 4), dtype="<f4").copy()
    mask = np.frombuffer(bin_fh.read(npix), dtype=np.uint8).copy()
    P = np.frombuffer(bin_fh.read(npix * 4), dtype="<f4").copy()
    D_stack = mask_stack = None
    if nphi > 1:
        nstack = npix * nphi
        D_stack = np.frombuffer(bin_fh.read(nstack * 4), dtype="<f4").copy()
        mask_stack = np.frombuffer(bin_fh.read(nstack), dtype=np.uint8).copy()
        D_stack = D_stack.reshape(nphi, side, side)
        mask_stack = mask_stack.reshape(nphi, side, side)
    return {
        "id": id_,
        "side": side,
        "nphi": nphi,
        "D": D.reshape(side, side),
        "mask": mask.reshape(side, side),
        "P": P.reshape(side, side),
        "D_stack": D_stack,
        "mask_stack": mask_stack,
    }


def background(bg_a, bg_b, bg_c, side):
    half = side // 2
    B = np.zeros((side, side), dtype=np.float64)
    for dr in range(-half, half + 1):
        for dc in range(-half, half + 1):
            B[dr + half, dc + half] = bg_a * dc + bg_b * dr + bg_c
    return B


def residuals(D, mask, P, B, k):
    model = B + k * P
    R = D.astype(np.float64) - model
    var = np.maximum(model, 1.0)
    Z = R / np.sqrt(var)
    m = mask.astype(bool)
    return R, Z, m


def shell(d):
    d = float(d)
    if d > 6:
        return "20-6"
    if 2.0 < d <= 2.5:
        return "2.5-2.0"
    if 1.3 < d <= 1.5:
        return "1.5-1.3"
    return "other"


def isigi_bin(i, sigi):
    if not (sigi > 0) or not math.isfinite(i):
        return "weak"
    r = abs(i) / sigi
    if r < 3:
        return "I/σ<3"
    if r < 10:
        return "3–10"
    if r < 30:
        return "10–30"
    return "I/σ≥30"


def frac_bin(f):
    f = float(f)
    if f < 0.3:
        return "frac<0.3"
    if f < 0.7:
        return "0.3–0.7"
    return "frac≥0.7"


def radius_bin(r):
    if r < 400:
        return "r0–400"
    if r < 800:
        return "r400–800"
    if r < 1400:
        return "r800–1400"
    return "r≥1400"


def mask_bin(frac):
    if frac < 0.85:
        return "valid<0.85"
    if frac < 0.98:
        return "0.85–0.98"
    return "valid≥0.98"


def summarize(label, items, wide=False):
    if not items:
        return
    mr = np.array([x["mean_R"] for x in items], dtype=float)
    mz = np.array([x["med_|z|"] for x in items], dtype=float)
    cr = np.array([x["core_minus_rim"] for x in items], dtype=float)
    fz = np.array([x["frac_|z|>3"] for x in items], dtype=float)
    line = (
        f"  {label:14s} n={len(items):5d}  "
        f"mean_R med={np.nanmedian(mr):+.3f} "
        f"p05={np.nanpercentile(mr, 5):+.3f} p95={np.nanpercentile(mr, 95):+.3f}  "
        f"|z| med={np.nanmedian(mz):.2f}  "
        f"frac|z|>3 med={np.nanmedian(fz):.3f}  "
        f"core−rim med={np.nanmedian(cr):+.3f}"
    )
    print(line)
    if wide:
        # Directional bias hint
        pos = np.nanmean(cr > 0.05)
        neg = np.nanmean(cr < -0.05)
        print(
            f"             core−rim frac>+0.05={pos:.3f}  "
            f"frac<-0.05={neg:.3f}"
        )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("dir", type=Path)
    ap.add_argument("--max-print", type=int, default=8)
    ap.add_argument("--beam-px", default="2214.8,2306.1")
    ap.add_argument(
        "--deep",
        action="store_true",
        help="tails + I/σ, φ, radius, mask, partiality strata",
    )
    args = ap.parse_args()

    idx = load_index(args.dir)
    if not idx:
        raise SystemExit("empty index: " + str(args.dir))
    bx, by = [float(x) for x in args.beam_px.split(",")]
    bin_path = args.dir / "boxes.bin"

    by_shell = defaultdict(list)
    by_src = defaultdict(list)
    by_isigi = defaultdict(list)
    by_frac = defaultdict(list)
    by_rad = defaultdict(list)
    by_mask = defaultdict(list)
    by_phi = defaultdict(list)
    core_rim = []
    phi_spread = []

    print(f"records={len(idx)}  dir={args.dir}  deep={args.deep}")
    printed = 0
    with open(bin_path, "rb") as bin_fh:
        magic = bin_fh.read(8)
        if magic != MAGIC:
            raise SystemExit(f"bad magic {magic!r}")
        _n, _ = struct.unpack("<II", bin_fh.read(8))

        for row in idx:
            box = load_box(bin_fh, int(row["byte_offset"]))
            side = box["side"]
            half = side // 2
            B = background(
                float(row["bg_a"]),
                float(row["bg_b"]),
                float(row["bg_c"]),
                side,
            )
            k = float(row["k_fit"])
            R, Z, m = residuals(box["D"], box["mask"], box["P"], B, k)
            if not m.any():
                continue
            mean_r = float(np.mean(R[m]))
            absz = np.abs(Z[m])
            med_z = float(np.median(absz))
            frac_z3 = float(np.mean(absz > 3))
            core = np.zeros_like(m)
            for dr in range(-1, 2):
                for dc in range(-1, 2):
                    core[half + dr, half + dc] = True
            core &= m
            rim = m & ~core
            core_mean = float(np.mean(R[core])) if core.any() else float("nan")
            rim_mean = float(np.mean(R[rim])) if rim.any() else float("nan")
            cr = (
                core_mean - rim_mean
                if np.isfinite(core_mean) and np.isfinite(rim_mean)
                else float("nan")
            )
            valid_frac = float(np.mean(m))
            xo = float(row.get("xobs_px", "nan"))
            yo = float(row.get("yobs_px", "nan"))
            if math.isfinite(xo) and math.isfinite(yo):
                rad = math.hypot(xo - bx, yo - by)
            else:
                # Predicted peak pixel from capture
                rad = math.hypot(
                    float(row["col0"]) - bx, float(row["row0"]) - by
                )
            rec = {
                "mean_R": mean_r,
                "med_|z|": med_z,
                "frac_|z|>3": frac_z3,
                "core_R": core_mean,
                "rim_R": rim_mean,
                "core_minus_rim": cr,
                "valid_frac": valid_frac,
                "radius": rad,
            }
            by_shell[shell(row["d_A"])].append(rec)
            by_src[row["source"]].append(rec)
            by_isigi[isigi_bin(float(row["I"]), float(row["SIGI"]))].append(rec)
            by_frac[frac_bin(row["fraction"])].append(rec)
            by_rad[radius_bin(rad)].append(rec)
            by_mask[mask_bin(valid_frac)].append(rec)
            core_rim.append(cr)

            # φ layers with fixed central model
            if box["D_stack"] is not None:
                means = []
                for iphi in range(box["nphi"]):
                    Rm, Zm, mm = residuals(
                        box["D_stack"][iphi],
                        box["mask_stack"][iphi],
                        box["P"],
                        B,
                        k,
                    )
                    if not mm.any():
                        means.append(float("nan"))
                        continue
                    mr_phi = float(np.mean(Rm[mm]))
                    means.append(mr_phi)
                    by_phi[f"phi{iphi - box['nphi'] // 2:+d}"].append(
                        {
                            "mean_R": mr_phi,
                            "med_|z|": float(np.median(np.abs(Zm[mm]))),
                            "frac_|z|>3": float(np.mean(np.abs(Zm[mm]) > 3)),
                            "core_minus_rim": float("nan"),
                        }
                    )
                finite = [x for x in means if np.isfinite(x)]
                if len(finite) >= 2:
                    phi_spread.append(max(finite) - min(finite))
                if printed < args.max_print:
                    print(
                        f"  id={row['id']} hkl=({row['h']},{row['k']},{row['l']}) "
                        f"d={float(row['d_A']):.2f} src={row['source']} "
                        f"core-rim={cr:+.2f} "
                        f"φ mean_R={['%.2f' % x for x in means]}"
                    )
                    printed += 1

    print("\n--- by resolution ---")
    for s in ("20-6", "2.5-2.0", "1.5-1.3", "other"):
        summarize(s, by_shell.get(s, []), wide=args.deep)

    print("\n--- by profile source ---")
    for s, items in sorted(by_src.items(), key=lambda kv: -len(kv[1])):
        summarize(s, items, wide=args.deep)

    if args.deep:
        print("\n--- by I/σ ---")
        for s in ("I/σ<3", "3–10", "10–30", "I/σ≥30"):
            summarize(s, by_isigi.get(s, []), wide=True)
        print("\n--- by partiality (fraction) ---")
        for s in ("frac<0.3", "0.3–0.7", "frac≥0.7"):
            summarize(s, by_frac.get(s, []), wide=True)
        print("\n--- by detector radius (px) ---")
        for s in ("r0–400", "r400–800", "r800–1400", "r≥1400"):
            summarize(s, by_rad.get(s, []), wide=True)
        print("\n--- by valid-pixel fraction ---")
        for s in ("valid<0.85", "0.85–0.98", "valid≥0.98"):
            summarize(s, by_mask.get(s, []), wide=True)
        print("\n--- by φ offset (central model on stack; exploratory) ---")
        for s in sorted(by_phi.keys()):
            summarize(s, by_phi[s])
        if phi_spread:
            ps = np.array(phi_spread, dtype=float)
            print(
                f"\nφ mean_R span (max−min over slices): "
                f"med={np.nanmedian(ps):.3f} "
                f"p95={np.nanpercentile(ps, 95):.3f} n={len(ps)}"
            )

        # Structured-bias flags
        print("\n--- structured-bias flags ---")
        cr_a = np.array(core_rim, dtype=float)
        print(
            f"  core−rim: med={np.nanmedian(cr_a):+.3f}  "
            f"frac>+0.05={np.nanmean(cr_a > 0.05):.3f}  "
            f"frac<-0.05={np.nanmean(cr_a < -0.05):.3f}"
        )
        # Mid shell rim-heavy (too broad) was −0.012 in shallow pass
        mid = by_shell.get("2.5-2.0", [])
        low = by_shell.get("20-6", [])
        if mid:
            mcr = np.nanmedian([x["core_minus_rim"] for x in mid])
            print(f"  mid 2.5–2.0 core−rim med={mcr:+.3f}")
        if low:
            lcr = np.nanmedian([x["core_minus_rim"] for x in low])
            print(f"  low 20–6 core−rim med={lcr:+.3f}")
        # Masked boxes residual |mean_R| vs full
        m_lo = by_mask.get("valid<0.85", [])
        m_hi = by_mask.get("valid≥0.98", [])
        if m_lo and m_hi:
            print(
                f"  |mean_R| med valid<0.85={np.nanmedian([abs(x['mean_R']) for x in m_lo]):.3f}  "
                f"vs valid≥0.98={np.nanmedian([abs(x['mean_R']) for x in m_hi]):.3f}"
            )
        # Strong spots often show shape mismatch more clearly
        strong = by_isigi.get("I/σ≥30", [])
        if strong:
            print(
                f"  strong I/σ≥30 core−rim med="
                f"{np.nanmedian([x['core_minus_rim'] for x in strong]):+.3f}  "
                f"frac|z|>3 med={np.nanmedian([x['frac_|z|>3'] for x in strong]):.3f}"
            )

    cr = np.array(core_rim, dtype=float)
    print(
        f"\ncore−rim overall: med={np.nanmedian(cr):+.3f} "
        f"(>0 ⇒ too-narrow tendency; <0 ⇒ too-broad)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
