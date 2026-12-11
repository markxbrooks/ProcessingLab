#!/usr/bin/env python3
"""Held-out I vs IPR diagnosis from profile_fit.csv (+ optional correct.mtz).

    ccp4-python profile_holdout.py <profile_fit.csv> [--mtz correct.mtz]
                                  [--dmax 6] [--beam-px X,Y]

Uses rows with holdout_eval=1 when present; otherwise all profile_ok rows.
Reports mate-proxy agreement for summation I vs IPR on identical keys,
broken down by resolution, source slot, and detector radius. Does not
change observation selection (no INTENSITY PROFILE required).

Needs gemmi + numpy (CCP4 python).
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
from collections import defaultdict

import gemmi
import numpy as np


def load_csv(path: str):
    """Load profile_ok rows; prefer holdout_eval=1 when that column is set."""
    rows = []
    eval_rows = []
    saw_holdout = False
    with open(path) as fh:
        for r in csv.DictReader(fh):
            if int(float(r.get("profile_ok", 0))) != 1:
                continue
            he = r.get("holdout_eval")
            if he is not None and he != "":
                saw_holdout = True
                if int(float(he)) == 1:
                    eval_rows.append(r)
            else:
                rows.append(r)
    if saw_holdout:
        return eval_rows
    return rows


def as_float(r, key, default=float("nan")):
    try:
        return float(r[key])
    except (KeyError, ValueError):
        return default


def mate_proxy(groups, use_ipr: bool):
    num = den = 0.0
    absz = []
    n = 0
    for idxs in groups.values():
        if len(idxs) < 2:
            continue
        vals = np.array(
            [as_float(r, "IPR" if use_ipr else "I") for r in idxs]
        )
        sigs = np.array(
            [as_float(r, "SIGIPR" if use_ipr else "SIGI") for r in idxs]
        )
        for j, r in enumerate(idxs):
            mean = (vals.sum() - vals[j]) / (len(idxs) - 1)
            num += abs(vals[j] - mean)
            den += max(abs(mean), 1e-9)
            if sigs[j] > 0:
                absz.append(abs((vals[j] - mean) / sigs[j]))
            n += 1
    proxy = num / den if den > 0 else float("nan")
    az = np.array(absz) if absz else np.array([float("nan")])
    return proxy, float(np.nanmedian(az)), float(np.nanmean(az)), n


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("csv")
    ap.add_argument("--mtz", default=None, help="optional correct.mtz for d(hkl)")
    ap.add_argument("--dmax", type=float, default=6.0)
    ap.add_argument("--beam-px", default="2214.8,2306.1")
    args = ap.parse_args()

    rows = load_csv(args.csv)
    if not rows:
        raise SystemExit("no profile_ok rows in " + args.csv)

    eval_rows = [r for r in rows if int(float(r.get("holdout_eval", 0))) == 1]
    use = eval_rows if eval_rows else rows
    tag = "holdout_eval" if eval_rows else "all profile_ok"
    print(f"rows total profile_ok={len(rows)}  using {tag} n={len(use)}")

    cell = None
    if args.mtz:
        mtz = gemmi.read_mtz_file(args.mtz)
        cell = mtz.cell
        sg = mtz.spacegroup
    else:
        # thaumatin-like fallback for grouping only
        cell = gemmi.UnitCell(57.95, 57.95, 150.3, 90, 90, 90)
        sg = gemmi.SpaceGroup(92)

    asu = gemmi.ReciprocalAsu(sg)
    ops = sg.operations()
    bx, by = [float(x) for x in args.beam_px.split(",")]

    for r in use:
        h, k, l = int(r["h"]), int(r["k"]), int(r["l"])
        r["_d"] = cell.calculate_d([h, k, l])
        r["_key"] = tuple(asu.to_asu([h, k, l], ops)[0])
        xo = as_float(r, "xobs_px")
        yo = as_float(r, "yobs_px")
        if math.isnan(xo) or math.isnan(yo):
            # fall back: x_mm/y_mm not in px; leave large radius
            r["_r"] = 1e9
        else:
            r["_r"] = math.hypot(xo - bx, yo - by)

    # Mate groups on chosen set
    groups = defaultdict(list)
    for r in use:
        groups[r["_key"]].append(r)

    ps, mz, meanz, n = mate_proxy(groups, False)
    pp, mpz, meanpz, n2 = mate_proxy(groups, True)
    print(
        f"\nmate proxy ({tag}):\n"
        f"  summation I: {ps:.4f}  |z| med={mz:.2f} mean={meanz:.2f} n={n}\n"
        f"  profile IPR: {pp:.4f}  |z| med={mpz:.2f} mean={meanpz:.2f} n={n2}\n"
        f"  Δ (IPR−I)    {pp - ps:+.4f}"
    )

    low = [r for r in use if r["_d"] > args.dmax]
    g_low = defaultdict(list)
    for r in low:
        g_low[r["_key"]].append(r)
    ps_l, _, _, n_l = mate_proxy(g_low, False)
    pp_l, _, _, _ = mate_proxy(g_low, True)
    print(
        f"\nlow-res d>{args.dmax}: n={len(low)}  "
        f"mate proxy I={ps_l:.4f} IPR={pp_l:.4f} Δ={pp_l - ps_l:+.4f}"
    )

    print("\n--- by resolution (strong |I|>3σ) IPR/I ---")
    edges = [20, 6, 4, 3, 2.5, 2.0, 1.8, 1.65, 1.5, 1.3, 1.0]
    print(f'{"shell":>12s} {"n":>7s} {"med IPR/I":>10s} {"frac |Δ|>3σ":>12s}')
    for lo, hi in zip(edges, edges[1:]):
        if lo == 20:
            m = [r for r in use if r["_d"] > hi]
        else:
            m = [r for r in use if hi < r["_d"] <= lo]
        if len(m) < 30:
            continue
        strong = [
            r
            for r in m
            if abs(as_float(r, "I")) > 3 * max(as_float(r, "SIGI"), 1e-9)
        ]
        if not strong:
            continue
        ratios = [
            as_float(r, "IPR") / as_float(r, "I")
            for r in strong
            if abs(as_float(r, "I")) > 1e-9
        ]
        dz = [
            abs(as_float(r, "IPR") - as_float(r, "I"))
            / max(as_float(r, "SIGI"), 1e-9)
            for r in m
        ]
        print(
            f"{lo:5.2f}-{hi:4.2f} {len(m):7d} {np.median(ratios):10.3f} "
            f"{np.mean(np.array(dz) > 3):12.3f}"
        )

    print("\n--- by profile source ---")
    by_src = defaultdict(list)
    for r in use:
        by_src[r.get("source", "?")].append(r)
    for src, rr in sorted(by_src.items(), key=lambda x: -len(x[1])):
        g = defaultdict(list)
        for r in rr:
            g[r["_key"]].append(r)
        ps_s, _, _, ns = mate_proxy(g, False)
        pp_s, _, _, _ = mate_proxy(g, True)
        print(
            f"  {src:12s} n={len(rr):7d}  mate I={ps_s:.4f} IPR={pp_s:.4f} "
            f"Δ={pp_s - ps_s:+.4f}"
        )

    print("\n--- low-res by detector radius (px) ---")
    for lo, hi in [(0, 200), (200, 400), (400, 600), (600, 1500)]:
        m = [r for r in low if lo <= r["_r"] < hi]
        if len(m) < 20:
            continue
        g = defaultdict(list)
        for r in m:
            g[r["_key"]].append(r)
        ps_r, _, _, _ = mate_proxy(g, False)
        pp_r, _, _, _ = mate_proxy(g, True)
        print(
            f"  r {lo:4d}-{hi:4d}: n={len(m):5d}  "
            f"mate I={ps_r:.4f} IPR={pp_r:.4f} Δ={pp_r - ps_r:+.4f}"
        )

    # Volume diagnostic
    pr3 = np.array([as_float(r, "pr3") for r in use])
    pv = np.array([as_float(r, "p_valid") for r in use])
    okv = np.isfinite(pr3) & np.isfinite(pv) & (pr3 > 0)
    if okv.any():
        ratio = pv[okv] / pr3[okv]
        print(
            f"\np_valid/pr3: med={np.median(ratio):.3f} "
            f"p05={np.percentile(ratio, 5):.3f} "
            f"p95={np.percentile(ratio, 95):.3f}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
