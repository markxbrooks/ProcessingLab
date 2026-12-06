"""Profile-against-summation scale by resolution shell, straight from an MTZ.

    ccp4-python ipr_scale.py <correct.mtz> [<correct.mtz> ...]

Prints ``ΣIPR/ΣI`` per shell for each file, side by side, with the mean
|1 − r| and the spread. A flat 1.0 is the target: ``IPR`` and ``I`` measure
the same reflection, so any resolution trend is a profile-model error, not
a property of the data.

Why it is worth a tool of its own: for a normalised profile ``P`` fitted to
a true spot shape ``Q``, the fitted intensity comes out as

    IPR / I = (Q·P) / (P·P)

which for Gaussians of width σ_q and σ_p is ``2σ_p² / (σ_q² + σ_p²)``. So
the ratio reads *directly* as a width mismatch, and its sign says which
way: above 1 the profile in use is too broad for the spot, below 1 too
narrow. On thaumatin the curve runs 1.27 at 20-6 Å to 0.85 at 1.4-1.3 Å,
and PL's own SIGMA_XY table (1.15 px near the beam, 2.07 px at the corner)
reproduces both ends from one detector-average profile of ~1.4 px
(COMPARISON_PLAN Stage 4).

Judge *usability* with this, not quality: it is what showed PL's profile
column was unusable at 0.55 and localised both of its defects, but it
saturates. On the full thaumatin sweep, going from 0.848 to 0.895 at the
edge (finer NMASKS tiling) moved outer CC1/2 0.455 to 0.452 and Rfree
0.1911 to 0.1917 -- both slightly the wrong way. Decide changes by paired
Rfree and CC1/2 once the column is good enough to combine. See the README.

Needs a CCP4 python (gemmi + numpy): /Applications/ccp4-9/bin/ccp4-python.
"""
import sys

import gemmi
import numpy as np

EDGES = [20.0, 6.0, 4.0, 3.0, 2.5, 2.2, 2.0, 1.8, 1.65, 1.5, 1.4, 1.3]
MIN_OBS = 50


def ratios(path):
    m = gemmi.read_mtz_file(path)
    idx = {c.label: i for i, c in enumerate(m.columns)}
    for need in ("I", "SIGI", "IPR", "FLAG"):
        if need not in idx:
            raise SystemExit(f"{path}: no {need} column")
    d = np.array(m, copy=False)
    res = m.make_d_array()
    I = d[:, idx["I"]]
    ok = (d[:, idx["FLAG"]].astype(int) == 0) & (d[:, idx["SIGI"]] > 0)
    pr = d[:, idx["IPR"]]
    out = []
    for lo, hi in zip(EDGES, EDGES[1:]):
        b = ok & (res <= lo) & (res > hi)
        s = I[b].sum()
        out.append(pr[b].sum() / s if b.sum() >= MIN_OBS and s else np.nan)
    return int(ok.sum()), out


def main(argv):
    if len(argv) < 2:
        raise SystemExit(__doc__)
    cols = []
    for path in argv[1:]:
        n, r = ratios(path)
        parts = [x for x in path.split("/") if x]
        label = parts[-1]
        for cand in reversed(parts[:-1]):
            if cand not in ("out", "."):
                label = cand
                break
        cols.append((label, n, r))
    print(f"{'shell':>13s} " + " ".join(f"{c[0][:9]:>9s}" for c in cols))
    print(f"{'obs':>13s} " + " ".join(f"{c[1]:>9d}" for c in cols))
    for i, (lo, hi) in enumerate(zip(EDGES, EDGES[1:])):
        vals = [c[2][i] for c in cols]
        if all(np.isnan(v) for v in vals):
            continue
        print(f"{lo:6.2f}-{hi:5.2f} " + " ".join(f"{v:9.3f}" for v in vals))
    print()
    for name, _, r in cols:
        a = np.asarray(r, dtype=float)
        a = a[~np.isnan(a)]
        print(
            f"{name[:12]:12s} mean |1-r| {np.abs(1.0 - a).mean():.3f}"
            f"   spread {a.max() - a.min():.3f}"
            f"   worst shell {a[np.argmax(np.abs(1.0 - a))]:.3f}"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
