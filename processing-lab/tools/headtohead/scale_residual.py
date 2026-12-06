"""Where the post-scaling symmetry-mate residual lives: crystal frame or
detector frame.

    ccp4-python scale_residual.py <correct.mtz> [--dmax 6.0] [--dmin 2.0]
                                 [--in full.in] [--min-isigi 3] [--min-mult 4]

Geometry is read from the ``full.in`` beside the MTZ unless ``--in`` names
another; the tool then *checks* it by recomputing each reflection's
resolution from its detector position and comparing with d(hkl), and prints
that check first. A wrong geometry shows up there as a large relative error,
so nothing downstream is trusted silently.

What it measures. After scaling, symmetry mates of one reflection should
agree. The ratio ``I / <I>`` over a group is dimensionless and free of
resolution by construction -- every mate of a group has the same ``|q|`` and
so the same 2-theta. Binning those ratios and looking for between-cell
structure therefore isolates systematic error, and *which variable* the
structure follows says what kind:

  crystal-frame s1 direction  -> absorption (the path through the crystal)
  detector position           -> detector response (XDS's MODULATION)
  phi / frame                 -> already absorbed by the per-frame scale

``s1_cryst = q_cryst + R(-phi).s0``, so within one group the crystal-frame
direction varies through both the symmetry operation and phi, while the
detector position varies through ``s1_lab = s0 + R(phi).q``. They are
genuinely different variables.

Two cautions this tool handles for you:

- **The polar angle cannot discriminate.** A rotation about the spindle
  preserves the component of s1 along it, so cos(angle to spindle) is
  identical in the lab and crystal frames. Only the azimuth differs.
- **Correlated binnings both light up.** Because the two share that polar
  component, each is reported again after the other's cell means have been
  divided out. The frame that survives the other's removal is real.

Every figure is quoted against a noise floor obtained by shuffling the
ratios through the same binning, and a random binning is reported as a
control -- it should come out at about 1.0x.

On thaumatin_9_1 with pl_s14, 6-2 A: crystal frame 0.0170 sd at 8.8x the
floor, detector 0.0159 at 6.7x, and after conditioning 7.5x and 5.6x. Both
are real and independent, which is why Stage 4b asks for two corrections
(COMPARISON_PLAN 2.6b).

Needs a CCP4 python (gemmi + numpy): /Applications/ccp4-9/bin/ccp4-python.
"""
import os
import sys

import gemmi
import numpy as np

NP, NA = 6, 12
NCELL = NP * NA


def flag(name, default):
    if name in sys.argv:
        return sys.argv[sys.argv.index(name) + 1]
    return default


def read_geometry(path):
    """Wavelength (A), distance (mm), pixel (mm), beam centre (mm)."""
    g = {"wavelength": None, "distance": None, "pixel": None, "beam": None}
    with open(path) as fh:
        for line in fh:
            w = line.split()
            if not w:
                continue
            key = w[0].upper()
            if key == "WAVELENGTH" and len(w) >= 2:
                g["wavelength"] = float(w[1])
            elif key == "DISTANCE" and len(w) >= 2:
                g["distance"] = float(w[1])
            elif key == "PIXEL" and len(w) >= 3:
                g["pixel"] = (float(w[1]), float(w[2]))
            elif key == "BEAM" and len(w) >= 3:
                g["beam"] = (float(w[1]), float(w[2]))
    missing = [k for k, v in g.items() if v is None]
    if missing:
        raise SystemExit(f"{path}: missing {', '.join(missing)}")
    return g


def group_ratios(mtz, sel, H, K, L, I):
    """I / <I> per observation, NaN where multiplicity is too low."""
    asu = gemmi.ReciprocalAsu(mtz.spacegroup)
    ops = mtz.spacegroup.operations()
    cache = {}
    keys = np.empty(int(sel.sum()), dtype=np.int64)
    for n, hkl in enumerate(zip(H[sel], K[sel], L[sel])):
        raw = (int(hkl[0]), int(hkl[1]), int(hkl[2]))
        got = cache.get(raw)
        if got is None:
            (ah, ak, al), _ = asu.to_asu(raw, ops)
            got = ((ah + 512) << 42) | ((ak + 512) << 21) | (al + 512)
            cache[raw] = got
        keys[n] = got
    vals = I[sel]
    order = np.argsort(keys, kind="stable")
    kk, vv = keys[order], vals[order]
    edges = np.r_[0, np.flatnonzero(np.diff(kk)) + 1, len(kk)]
    mult = np.diff(edges)
    means = np.add.reduceat(vv, edges[:-1]) / mult
    out = np.full(len(kk), np.nan)
    min_mult = int(flag("--min-mult", 4))
    for b0, b1, mu, mm in zip(edges[:-1], edges[1:], means, mult):
        if mm >= min_mult and mu > 0:
            out[b0:b1] = vv[b0:b1] / mu
    inv = np.empty_like(order)
    inv[order] = np.arange(len(order))
    return out[inv]


def between_cell(cell, ratios, rng, label, n_shuffle=20):
    cnt = np.bincount(cell, minlength=NCELL).astype(float)
    tot = np.bincount(cell, weights=ratios, minlength=NCELL)
    use = cnt > 50
    if use.sum() < 4:
        print(f"{label:30s} too few populated cells")
        return float("nan"), float("nan")
    mean = tot[use] / cnt[use]
    w = cnt[use]
    mu = (mean * w).sum() / w.sum()
    sd = float(np.sqrt((w * (mean - mu) ** 2).sum() / w.sum()))
    floor = []
    for _ in range(n_shuffle):
        ts = np.bincount(cell, weights=rng.permutation(ratios), minlength=NCELL)
        ms = ts[use] / cnt[use]
        m0 = (ms * w).sum() / w.sum()
        floor.append(np.sqrt((w * (ms - m0) ** 2).sum() / w.sum()))
    fl = float(np.mean(floor))
    print(
        f"{label:30s} cells {int(use.sum()):3d}  sd {sd:.4f}  "
        f"floor {fl:.4f}  excess {sd / fl:5.1f}x  "
        f"peak-to-peak {mean.max() - mean.min():.3f}"
    )
    return sd, fl


def cell_means(cell, vals):
    cnt = np.bincount(cell, minlength=NCELL).astype(float)
    tot = np.bincount(cell, weights=vals, minlength=NCELL)
    return np.where(cnt > 20, tot / np.maximum(cnt, 1.0), 1.0)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    # Drop option values that landed in args.
    opts = {"--dmax", "--dmin", "--in", "--min-isigi", "--min-mult"}
    kept, skip = [], False
    for i, a in enumerate(sys.argv[1:]):
        if skip:
            skip = False
            continue
        if a in opts:
            skip = True
            continue
        if not a.startswith("--"):
            kept.append(a)
    args = kept
    if not args:
        raise SystemExit(__doc__)
    path = args[0]
    dmax = float(flag("--dmax", 6.0))
    dmin = float(flag("--dmin", 2.0))
    min_isigi = float(flag("--min-isigi", 3.0))
    gpath = flag("--in", os.path.join(os.path.dirname(path) or ".", "full.in"))
    g = read_geometry(gpath)
    lam = g["wavelength"]
    dist = g["distance"]
    px, py = g["pixel"]
    cx, cy = g["beam"][0] / px, g["beam"][1] / py
    print(f"geometry from {gpath}: lambda {lam} A, distance {dist} mm, "
          f"pixel {px}x{py} mm, beam centre {cx:.1f},{cy:.1f} px")

    mtz = gemmi.read_mtz_file(path)
    idx = {c.label: i for i, c in enumerate(mtz.columns)}
    for need in ("H", "K", "L", "I", "SIGI", "XDET", "YDET", "ROT"):
        if need not in idx:
            raise SystemExit(f"{path}: no {need} column")
    a = np.array(mtz, copy=False)
    H = a[:, idx["H"]].astype(int)
    K = a[:, idx["K"]].astype(int)
    L = a[:, idx["L"]].astype(int)
    I = a[:, idx["I"]].astype(float)
    SI = a[:, idx["SIGI"]].astype(float)
    # FLAG is ProcessingLab's; other programs' exports have no such column,
    # and what they write is already filtered.
    FL = (a[:, idx["FLAG"]].astype(int) if "FLAG" in idx
          else np.zeros(a.shape[0], dtype=int))
    X = a[:, idx["XDET"]].astype(float)
    Y = a[:, idx["YDET"]].astype(float)
    phi = np.deg2rad(a[:, idx["ROT"]].astype(float))
    res = mtz.make_d_array()

    xmm = (X - cx) * px
    ymm = (Y - cy) * py
    r_mm = np.hypot(xmm, ymm)
    d_det = lam / (2.0 * np.sin(np.arctan2(r_mm, dist) / 2.0))
    good = (FL == 0) & (SI > 0) & np.isfinite(d_det) & (res > 0)
    rel = (d_det[good] - res[good]) / res[good]
    print(
        f"geometry check on {int(good.sum())} obs: median rel. error "
        f"{np.median(rel):+.5f}, 68% within "
        f"{np.percentile(np.abs(rel), 68):.5f}, corr "
        f"{np.corrcoef(d_det[good], res[good])[0, 1]:.6f}"
    )
    if abs(np.median(rel)) > 0.02:
        print("  WARNING: geometry does not reproduce d(hkl); fix it before "
              "reading anything below.")

    # Beam +Z, spindle +X (PL: s0 = (0,0,1/lambda), axis = UnitX).
    s1 = np.stack([xmm, ymm, np.full_like(xmm, dist)], axis=1)
    s1 /= np.linalg.norm(s1, axis=1)[:, None]
    c, s = np.cos(-phi), np.sin(-phi)
    s1c = np.stack(
        [s1[:, 0], c * s1[:, 1] - s * s1[:, 2], s * s1[:, 1] + c * s1[:, 2]],
        axis=1,
    )

    sel = good & (res <= dmax) & (res > dmin) & (I > min_isigi * SI)
    print(f"\nshell {dmax}-{dmin} A, I/sigma > {min_isigi}: "
          f"{int(sel.sum())} observations")
    ratio = group_ratios(mtz, sel, H, K, L, I)
    ok = np.isfinite(ratio)
    r = ratio[ok]
    print(f"{r.size} in groups of sufficient multiplicity; "
          f"per-observation ratio sd {r.std():.3f}\n")

    vc = s1c[sel][ok]
    xd, yd = xmm[sel][ok], ymm[sel][ok]
    rng = np.random.default_rng(12345)

    pol = np.clip(((vc[:, 0] + 1) / 2 * NP).astype(int), 0, NP - 1)
    azc = np.arctan2(vc[:, 2], vc[:, 1])
    cryst = pol * NA + np.clip(((azc + np.pi) / (2 * np.pi) * NA).astype(int),
                               0, NA - 1)
    rad = np.hypot(xd, yd)
    qr = np.clip(np.searchsorted(
        np.percentile(rad, np.linspace(0, 100, NP + 1)[1:-1]), rad), 0, NP - 1)
    azd = np.clip(((np.arctan2(yd, xd) + np.pi) / (2 * np.pi) * NA).astype(int),
                  0, NA - 1)
    det = qr * NA + azd

    between_cell(cryst, r, rng, "CRYSTAL frame s1 direction")
    between_cell(det, r, rng, "detector position (lab)")
    between_cell(rng.integers(0, NCELL, r.size), r, rng, "random (control)")
    print()
    between_cell(cryst, r / cell_means(det, r)[det], rng,
                 "CRYSTAL | detector removed")
    between_cell(det, r / cell_means(cryst, r)[cryst], rng,
                 "detector | CRYSTAL removed")
    print("\nThe frame that survives removal of the other is real. Both "
          "surviving means two corrections are missing, not one.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
