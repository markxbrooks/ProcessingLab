#!/usr/bin/env python3
"""Stratified subsample of holdout_eval rows from a large profile_fit.csv.

    ccp4-python profile_fit_extract.py <profile_fit.csv> -o extract.csv \\
        [--n 80000] [--mtz correct.mtz]

Streams the ledger (never loads the full 1.1 GB into memory as a list of
dicts for every row). Prefers holdout_eval=1 + profile_ok=1. Quotas prioritize
d>6 Å with mid/high control shells. Use the extract with profile_holdout.py
for interactive mate-proxy work; the frozen end-gate product itself must
not be re-PROCESSed.
"""
from __future__ import annotations

import argparse
import csv
import random
from pathlib import Path

import gemmi


def shell_of(d: float) -> str:
    if d > 6.0:
        return "low"
    if 2.0 < d <= 2.5:
        return "mid"
    if 1.3 < d <= 1.5:
        return "high"
    return "other"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("csv")
    ap.add_argument("-o", "--output", required=True)
    ap.add_argument("--n", type=int, default=80000)
    ap.add_argument("--mtz", default=None)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    rng = random.Random(args.seed)
    cell = None
    if args.mtz:
        cell = gemmi.read_mtz_file(args.mtz).cell
    else:
        cell = gemmi.UnitCell(57.95, 57.95, 150.3, 90, 90, 90)

    # Reservoir per (shell, source) with soft caps summing ~ args.n
    quotas = {
        "low": int(args.n * 0.45),
        "mid": int(args.n * 0.25),
        "high": int(args.n * 0.15),
        "other": int(args.n * 0.15),
    }
    buckets: dict[tuple[str, str], list[dict]] = {}
    counts: dict[tuple[str, str], int] = {}
    header = None
    n_seen = 0

    with open(args.csv, newline="") as fh:
        reader = csv.DictReader(fh)
        header = reader.fieldnames
        for r in reader:
            if r.get("profile_ok") != "1":
                continue
            he = r.get("holdout_eval")
            if he is not None and he != "" and he != "1":
                continue
            n_seen += 1
            h, k, l = int(r["h"]), int(r["k"]), int(r["l"])
            d = cell.calculate_d([h, k, l])
            sh = shell_of(d)
            src = r.get("source", "global")
            key = (sh, src)
            # Per-source soft cap: 40% of shell quota
            shell_cap = quotas[sh]
            src_cap = max(200, int(shell_cap * 0.4))
            counts[key] = counts.get(key, 0) + 1
            bucket = buckets.setdefault(key, [])
            # Cap bucket size to src_cap via reservoir sampling
            if len(bucket) < src_cap:
                bucket.append(r)
            else:
                j = rng.randint(0, counts[key] - 1)
                if j < src_cap:
                    bucket[j] = r

    # Trim shells to quotas (prefer local > ring > nearest > global > seed)
    src_order = {"local": 0, "ring": 1, "nearest_ring": 2, "global": 3, "seed": 4}
    chosen: list[dict] = []
    for sh, cap in quotas.items():
        parts = [(k, v) for k, v in buckets.items() if k[0] == sh]
        parts.sort(key=lambda kv: src_order.get(kv[0][1], 9))
        take = []
        for _, rows in parts:
            take.extend(rows)
        rng.shuffle(take)
        chosen.extend(take[:cap])

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=header, extrasaction="ignore")
        w.writeheader()
        for r in chosen:
            w.writerow(r)

    print(
        f"scanned_ok≈{n_seen}  wrote={len(chosen)} → {out}  "
        f"(shell quotas {quotas})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
