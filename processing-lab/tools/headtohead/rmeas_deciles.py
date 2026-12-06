"""R-meas, decomposed by intensity: which reflections carry a program's
deficit.

    ccp4-python rmeas_deciles.py <mine.mtz>[:IPR] <reference.mtz>[:IPR]
                                [--dmax 20] [--dmin 1.5] [--shells]

Both files are re-merged in the same space group from their own unmerged
indices, so the comparison does not depend on either program's merging. The
statistic is R-meas's own kernel,

    sum_h sqrt(n/(n-1)) sum_i |I_i - <I>_h|   /   sum_h sum_i I_i

evaluated within a bin instead of a shell. Append ``:IPR`` to a path to use
its profile column.

**Why deciles and not shells.** R-meas is intensity-*weighted*, and a weak
reflection contributes an absolute deviation of order sigma to the numerator
while adding almost nothing to the denominator. A shell therefore mixes two
very different populations, and the unweighted median of |dI|/<I> can say
the opposite of R-meas: on thaumatin PL's median beat DIALS's in every shell
while its R-meas was worse in every shell. Deciles of the group mean
separate them.

**What it is for.** A multiplicative systematic -- absorption, a scale or
decay error, detector response -- acts on the strong reflections, which
dominate sum I. If a program matches the reference on the strongest deciles
of a *low-resolution* shell, where counting error is negligible, it does not
have an uncorrected multiplicative error of any consequence, whatever a
residual map may suggest. Run with ``--dmax 20 --dmin 6`` for that test.

On thaumatin_9_1, pl_s14 against DIALS, 20-1.5 A, summation column: ratio
2.335 at <I> = 0.1 falling monotonically to 1.010 at <I> = 65. Inside
20-6 A: 1.409 at <I> = 0.59 and 0.947 at <I> = 110 -- level or better where
a multiplicative error would show. PL's whole R-meas deficit is a
weak-reflection deficit (COMPARISON_PLAN 2.6 item 9).

Needs a CCP4 python (gemmi + numpy): /Applications/ccp4-9/bin/ccp4-python.
"""
import sys

import gemmi
import numpy as np

SHELL_EDGES = [20.0, 6.0, 4.0, 3.0, 2.5, 2.2, 2.0, 1.8, 1.65, 1.5]
MIN_MULT = 4


def opt(name, default):
    if name in sys.argv:
        return float(sys.argv[sys.argv.index(name) + 1])
    return default


def asu_keys(sg, H, K, L):
    asu = gemmi.ReciprocalAsu(sg)
    ops = sg.operations()
    cache = {}
    out = np.empty(H.size, dtype=np.int64)
    for n, hkl in enumerate(zip(H, K, L)):
        raw = (int(hkl[0]), int(hkl[1]), int(hkl[2]))
        v = cache.get(raw)
        if v is None:
            (ah, ak, al), _ = asu.to_asu(raw, ops)
            v = ((ah + 512) << 42) | ((ak + 512) << 21) | (al + 512)
            cache[raw] = v
        out[n] = v
    return out


def prep(spec, sg, dmax, dmin):
    path, _, want = spec.partition(":")
    mtz = gemmi.read_mtz_file(path)
    idx = {c.label: i for i, c in enumerate(mtz.columns)}
    a = np.array(mtz, copy=False)
    ic, sc = ("IPR", "SIGIPR") if want.upper() == "IPR" and "IPR" in idx \
        else ("I", "SIGI")
    I = a[:, idx[ic]].astype(float)
    S = a[:, idx[sc]].astype(float)
    FL = (a[:, idx["FLAG"]].astype(int) if "FLAG" in idx
          else np.zeros(a.shape[0], dtype=int))
    d = mtz.make_d_array()
    sel = (FL == 0) & (S > 0) & (d <= dmax) & (d > dmin)
    H, K, L = (a[:, idx[c]].astype(int) for c in ("H", "K", "L"))
    keys = asu_keys(sg, H[sel], K[sel], L[sel])
    Is, ds = I[sel], d[sel]
    order = np.argsort(keys, kind="stable")
    kk, vv, dd = keys[order], Is[order], ds[order]
    edges = np.r_[0, np.flatnonzero(np.diff(kk)) + 1, len(kk)]
    mult = np.diff(edges)
    means = np.add.reduceat(vv, edges[:-1]) / mult
    adev = np.zeros(len(kk))
    gmean = np.zeros(len(kk))
    keep = np.zeros(len(kk), dtype=bool)
    for b0, b1, mm, mu in zip(edges[:-1], edges[1:], mult, means):
        if mm >= MIN_MULT:
            adev[b0:b1] = np.sqrt(mm / (mm - 1.0)) * np.abs(vv[b0:b1] - mu)
            gmean[b0:b1] = mu
            keep[b0:b1] = True
    label = f"{path.rstrip('/').split('/')[-2]}({ic})"
    return label, vv[keep], adev[keep], gmean[keep], dd[keep]


def rmeas(I, adev, mask):
    s = I[mask].sum()
    return adev[mask].sum() / s if mask.sum() and s > 0 else float("nan")


def main():
    specs = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = {"--dmax", "--dmin"}
    specs, skip = [], False
    for a in sys.argv[1:]:
        if skip:
            skip = False
            continue
        if a in opts:
            skip = True
            continue
        if not a.startswith("--"):
            specs.append(a)
    if len(specs) < 2:
        raise SystemExit(__doc__)
    dmax, dmin = opt("--dmax", 20.0), opt("--dmin", 1.5)
    sg = gemmi.read_mtz_file(specs[0].partition(":")[0]).spacegroup
    print(f"merged in {sg.hm} from both files' own indices; "
          f"{dmax}-{dmin} A, multiplicity >= {MIN_MULT}")
    la, Ia, Da, Ga, da = prep(specs[0], sg, dmax, dmin)
    lb, Ib, Db, Gb, db = prep(specs[1], sg, dmax, dmin)
    print(f"{la}: {Ia.size} obs, median group mean {np.median(Ga):.2f}")
    print(f"{lb}: {Ib.size} obs, median group mean {np.median(Gb):.2f}")
    if not 0.8 < np.median(Ga) / max(np.median(Gb), 1e-9) < 1.25:
        print("  WARNING: the two intensity scales differ by more than 25%; "
              "deciles will not correspond.")

    if "--shells" in sys.argv:
        print("\nR-meas by shell (low resolution first), the control that this "
              "reproduces Aimless:")
        print("  shell " + "".join(f"{x:8.2f}" for x in SHELL_EDGES[:-1]))
        ra, rb = [], []
        for lo, hi in zip(SHELL_EDGES, SHELL_EDGES[1:]):
            ra.append(rmeas(Ia, Da, (da <= lo) & (da > hi)))
            rb.append(rmeas(Ib, Db, (db <= lo) & (db > hi)))
        print(f"  {la[:6]:6s} " + "".join(f"{x:8.4f}" for x in ra))
        print(f"  {lb[:6]:6s} " + "".join(f"{x:8.4f}" for x in rb))
        print("  ratio " + "".join(f"{x:8.3f}" for x in np.array(ra) / rb))

    q = np.percentile(Ga, np.linspace(0, 100, 11))
    print(f"\n{'decile':8s} {'<I>':>9s} {la[:9]:>9s} {lb[:9]:>9s} "
          f"{'ratio':>7s} {'n':>8s}")
    for i in range(10):
        hi_in = i == 9
        ba = (Ga >= q[i]) & ((Ga <= q[10]) if hi_in else (Ga < q[i + 1]))
        bb = (Gb >= q[i]) & ((Gb <= q[10]) if hi_in else (Gb < q[i + 1]))
        if ba.sum() < 50 or bb.sum() < 50:
            continue
        x, y = rmeas(Ia, Da, ba), rmeas(Ib, Db, bb)
        print(f"{i + 1:8d} {Ga[ba].mean():9.2f} {x:9.4f} {y:9.4f} "
              f"{x / y:7.3f} {int(ba.sum()):8d}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
