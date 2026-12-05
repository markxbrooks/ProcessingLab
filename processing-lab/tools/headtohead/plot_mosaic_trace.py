#!/usr/bin/env python3
"""Plot PL mosaic_trace.csv against XDS INTEGRATE.LP mosaicity.

Usage::

  python3 plot_mosaic_trace.py \\
      --pl-csv $S/pl_lpfloor/mosaic_trace.csv \\
      --xds-lp $S/xds/INTEGRATE.LP \\
      --out $S/notes/mosaic_scanvary/compare.png \\
      [--pl-log $S/pl_lpfloor/process.log]   # fallback if no CSV yet
"""
from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path


def load_pl_csv(path: Path) -> list[dict]:
    rows = []
    with path.open() as f:
        for r in csv.DictReader(f):
            rows.append(
                {
                    "phi": float(r["phi"]),
                    "frame": int(r["frame"]),
                    "fit": float(r["fit_deg"]),
                    "ema": float(r["ema_deg"]),
                    "applied": float(r["applied_deg"]),
                    "frozen": int(r["frozen"]),
                    "newald": int(float(r["newald"])),
                }
            )
    return rows


def load_pl_log(path: Path) -> list[dict]:
    """Parse SIGMAR lines from process.log when mosaic_trace.csv is absent."""
    rows = []
    # SIGMAR: 0.070 deg (EMA 0.070) from 929 reflections → MOSAIC 0.050→0.070
    # SIGMAR: ... → MOSAIC upward frozen at 0.061 (φ=97.350° ...)
    re_step = re.compile(
        r"SIGMAR:\s+([0-9.]+)\s+deg\s+\(EMA\s+([0-9.]+)\).*?MOSAIC\s+"
        r"([0-9.]+)→([0-9.]+)"
    )
    re_frz = re.compile(
        r"SIGMAR:\s+([0-9.]+)\s+deg\s+\(EMA\s+([0-9.]+)\).*?"
        r"upward frozen at\s+([0-9.]+)\s+\(φ=([0-9.]+)"
    )
    phi_est = 0.0
    for line in path.read_text(errors="ignore").splitlines():
        m = re_frz.search(line)
        if m:
            fit, ema, applied, phi = map(float, m.groups())
            rows.append(
                {
                    "phi": phi,
                    "frame": 0,
                    "fit": fit,
                    "ema": ema,
                    "applied": applied,
                    "frozen": 1,
                    "newald": 0,
                }
            )
            phi_est = phi
            continue
        m = re_step.search(line)
        if m:
            fit, ema, _before, after = map(float, m.groups())
            # φ not on step lines; advance roughly by postrefine period × osc
            phi_est += 25 * 0.15
            rows.append(
                {
                    "phi": phi_est,
                    "frame": 0,
                    "fit": fit,
                    "ema": ema,
                    "applied": after,
                    "frozen": 0,
                    "newald": 0,
                }
            )
    return rows


def load_xds(path: Path) -> list[tuple[float, float]]:
    """Return (approx_phi_deg, mosaicity) from INTEGRATE.LP."""
    vals = []
    for line in path.read_text(errors="ignore").splitlines():
        if "CRYSTAL MOSAICITY (DEGREES)" in line:
            parts = line.split()
            vals.append(float(parts[-1]))
    n = len(vals)
    if n == 0:
        return []
    # INTEGRATE prints one value per refine batch; spread over 0–360°.
    return [(360.0 * i / max(n - 1, 1), v) for i, v in enumerate(vals)]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pl-csv", type=Path)
    ap.add_argument("--pl-log", type=Path)
    ap.add_argument("--xds-lp", type=Path, required=True)
    ap.add_argument("--dials-sigma-m", type=float, default=None)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--summary", type=Path)
    args = ap.parse_args()

    if args.pl_csv and args.pl_csv.is_file():
        pl = load_pl_csv(args.pl_csv)
        src = f"csv:{args.pl_csv}"
    elif args.pl_log and args.pl_log.is_file():
        pl = load_pl_log(args.pl_log)
        src = f"log:{args.pl_log}"
    else:
        raise SystemExit("need --pl-csv or --pl-log")

    xds = load_xds(args.xds_lp)
    args.out.parent.mkdir(parents=True, exist_ok=True)

    lines = [
        f"PL source: {src}",
        f"PL updates: {len(pl)}  frozen: {sum(r['frozen'] for r in pl)}",
    ]
    if pl:
        lines.append(
            f"PL applied: first {pl[0]['applied']:.4f}  last {pl[-1]['applied']:.4f}  "
            f"max {max(r['applied'] for r in pl):.4f}"
        )
        lines.append(
            f"PL fit:     first {pl[0]['fit']:.4f}  last {pl[-1]['fit']:.4f}  "
            f"max {max(r['fit'] for r in pl):.4f}"
        )
    if xds:
        lines.append(
            f"XDS mosaicity: first {xds[0][1]:.4f}  last {xds[-1][1]:.4f}  "
            f"min {min(v for _, v in xds):.4f}  max {max(v for _, v in xds):.4f}"
        )
    if args.dials_sigma_m is not None:
        lines.append(f"DIALS sigma_m (global): {args.dials_sigma_m:.4f}")

    summary = "\n".join(lines) + "\n"
    print(summary, end="")
    if args.summary:
        args.summary.write_text(summary)

    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        # Text-only fallback table
        args.out.with_suffix(".txt").write_text(summary)
        print(f"(no matplotlib) wrote {args.out.with_suffix('.txt')}")
        return 0

    fig, ax = plt.subplots(figsize=(8, 4.5))
    if pl:
        ax.plot(
            [r["phi"] for r in pl],
            [r["fit"] for r in pl],
            ":",
            color="0.5",
            label="PL fit",
        )
        ax.plot(
            [r["phi"] for r in pl],
            [r["ema"] for r in pl],
            "--",
            color="0.35",
            label="PL EMA",
        )
        ax.plot(
            [r["phi"] for r in pl],
            [r["applied"] for r in pl],
            "-",
            color="C0",
            label="PL applied",
        )
        fr = [r for r in pl if r["frozen"]]
        if fr:
            ax.scatter(
                [r["phi"] for r in fr],
                [r["applied"] for r in fr],
                s=12,
                c="C3",
                zorder=5,
                label="frozen",
            )
    if xds:
        ax.plot(
            [p for p, _ in xds],
            [v for _, v in xds],
            "-",
            color="C1",
            label="XDS INTEGRATE",
        )
    if args.dials_sigma_m is not None:
        ax.axhline(
            args.dials_sigma_m, color="C2", ls="-.", label="DIALS sigma_m"
        )
    ax.set_xlabel("φ (deg)")
    ax.set_ylabel("mosaicity / σ_M (deg)")
    ax.set_title("Mosaicity vs rotation")
    ax.legend(loc="best", fontsize=8)
    ax.set_xlim(0, 360)
    fig.tight_layout()
    fig.savefig(args.out, dpi=120)
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
