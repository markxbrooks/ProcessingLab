#!/usr/bin/env python3
"""Compare a ProcessingLab ``correct.mtz`` with an XDS control.

Standard library only. Reproduces the matched-observation, centroid and
shell-reweighting numbers used to plan the ring-mask / edge-geometry work.

XDET/YDET in the MTZ are *predicted* positions (MOSFLM 0-based pixels).
Observed centroids live on the in-memory row (``xdet_obs``) and are not
written to the MTZ; high-radius prediction error is therefore measured
against XDS ``INTEGRATE.HKL`` XOBS/YOBS (1-based). Add 1 to PL XDET to
compare with XDS.

Usage::

  python3 processing-lab/tools/compare_xds_obs.py \\
      --pl ~/Downloads/thaumatin_9_1-processinglab/session_.../03-integrate-full/correct.mtz \\
      --xds-ascii ~/Downloads/thaumatin_9_1-processinglab/session_20261028_200001/03-integrate/xds/XDS_ASCII.HKL \\
      --integrate ~/Downloads/thaumatin_9_1-processinglab/session_20261028_200001/03-integrate/xds/INTEGRATE.HKL \\
      --record-tree ~/Downloads/thaumatin_9_1-processinglab/session_...
"""
from __future__ import annotations

import argparse
import array
import math
import struct
import subprocess
import sys
from collections import defaultdict
from pathlib import Path


XDS_EDGES = (1e9, 3.42, 2.44, 1.99, 1.73, 1.55, 1.41, 1.31, 1.22, 1.15)
XDS_RMEAS = (5.3, 9.1, 16.2, 28.6, 49.7, 75.7, 104.6, 127.1, 127.5)
XDS_NOBS = (94070, 167912, 212600, 250597, 280619, 256336, 158539, 65177, 13576)
FINE_EDGES = (1e9, 20, 10, 7, 5.5, 4.5, 3.9, 3.42, 3.0, 2.44, 1.99, 1.55, 1.31, 1.15)

# Default thaumatin P4 cell from PL GXPARM (overridden from the MTZ header).
DEFAULT_A = 57.9376
DEFAULT_C = 150.2676


def asu_p4(h: int, k: int, l: int) -> tuple[int, int, int]:
    c = [(h, k, l), (-k, h, l), (-h, -k, l), (k, -h, l)]
    c += [(-x, -y, -z) for x, y, z in c]
    return max(c)


def bin_of(d: float, edges: tuple[float, ...]) -> int | None:
    for j in range(len(edges) - 1):
        if edges[j + 1] <= d < edges[j]:
            return j
    return None


def dsp(h: int, k: int, l: int, a: float, c: float) -> float:
    return 1.0 / math.sqrt((h * h + k * k) / (a * a) + l * l / (c * c))


def fmt(v: float, w: int = 6, p: int = 1) -> str:
    if not math.isfinite(v):
        return f"{'—':>{w}}"
    return f"{v:{w}.{p}f}"


# ---------------------------------------------------------------------------
# MTZ
# ---------------------------------------------------------------------------

def read_mtz_header_text(path: Path) -> list[str]:
    data = path.read_bytes()
    if data[:4] != b"MTZ ":
        raise SystemExit(f"{path}: not an MTZ file")
    off = struct.unpack_from("<i", data, 4)[0]
    hdr = data[(off - 1) * 4 :]
    lines = []
    for i in range(0, len(hdr) - 79, 80):
        lines.append(hdr[i : i + 80].decode("ascii", "replace").rstrip())
    return lines


def parse_mtz(path: Path) -> tuple[array.array, dict[str, int], float, float]:
    """Return (float array of nref*ncol, column index, cell a, cell c)."""
    data = path.read_bytes()
    if data[:4] != b"MTZ ":
        raise SystemExit(f"{path}: not an MTZ file")
    off = struct.unpack_from("<i", data, 4)[0]
    hdr = data[(off - 1) * 4 :]
    ncol = nref = None
    labels: list[str] = []
    a = c = None
    for i in range(0, len(hdr) - 79, 80):
        line = hdr[i : i + 80].decode("ascii", "replace")
        tag = line[:4]
        if tag == "NCOL":
            parts = line.split()
            ncol, nref = int(parts[1]), int(parts[2])
        elif tag == "CELL":
            parts = line.split()
            a, c = float(parts[1]), float(parts[3])
        elif tag == "COLU":
            labels.append(line.split()[1])
    if ncol is None or nref is None:
        raise SystemExit(f"{path}: no NCOL header")
    raw = array.array("f")
    raw.frombytes(data[80 : 80 + 4 * ncol * nref])
    if len(raw) != ncol * nref:
        raise SystemExit(f"{path}: expected {ncol * nref} floats, got {len(raw)}")
    col = {name: i for i, name in enumerate(labels)}
    for need in ("H", "K", "L", "I", "SIGI"):
        if need not in col:
            raise SystemExit(f"{path}: missing column {need} (have {labels})")
    return raw, col, a or DEFAULT_A, c or DEFAULT_C


def mtz_rows(raw: array.array, ncol: int):
    nref = len(raw) // ncol
    for r in range(nref):
        yield raw[r * ncol : (r + 1) * ncol]


# ---------------------------------------------------------------------------
# XDS
# ---------------------------------------------------------------------------

def read_xds_ascii(path: Path):
    """Yield (h,k,l,I,sigma,xd,yd,zd_images) for accepted observations."""
    with path.open() as fh:
        for line in fh:
            if not line or line[0] == "!":
                continue
            t = line.split()
            sig = float(t[4])
            if sig < 0.0:
                continue
            yield (
                int(t[0]),
                int(t[1]),
                int(t[2]),
                float(t[3]),
                sig,
                float(t[5]),
                float(t[6]),
                float(t[7]),
            )


def read_integrate_hkl(path: Path, min_isigi: float = 3.0):
    """Yield (h,k,l,I,sig,xcal,ycal,zcal_images,xobs,yobs) for strong spots."""
    with path.open() as fh:
        for line in fh:
            if not line or line[0] == "!":
                continue
            t = line.split()
            iobs, sig = float(t[3]), float(t[4])
            xobs, yobs = float(t[12]), float(t[13])
            if xobs == 0.0 and yobs == 0.0:
                continue
            if sig <= 0.0 or iobs / sig < min_isigi:
                continue
            yield (
                int(t[0]),
                int(t[1]),
                int(t[2]),
                iobs,
                sig,
                float(t[5]),
                float(t[6]),
                float(t[7]),
                xobs,
                yobs,
            )


# ---------------------------------------------------------------------------
# Tree record
# ---------------------------------------------------------------------------

def record_tree(dir_path: Path, repo: Path) -> None:
    dir_path.mkdir(parents=True, exist_ok=True)
    head = subprocess.check_output(
        ["git", "-C", str(repo), "rev-parse", "HEAD"], text=True
    )
    (dir_path / "tree.txt").write_text(head)
    patch = subprocess.check_output(
        ["git", "-C", str(repo), "diff"], text=True
    )
    (dir_path / "tree.patch").write_text(patch)
    print(f"wrote {dir_path / 'tree.txt'}  HEAD={head.strip()}")
    print(f"wrote {dir_path / 'tree.patch'}  ({len(patch.splitlines())} lines)")


# ---------------------------------------------------------------------------
# Reports
# ---------------------------------------------------------------------------

def report_xdet_convention(raw, col, ncol) -> None:
    """First check: XDET/YDET look like predicted positions, not observed."""
    print("\n== XDET/YDET convention ==")
    if "XDET" not in col or "YDET" not in col:
        print("  MTZ has no XDET/YDET columns")
        return
    xi, yi = col["XDET"], col["YDET"]
    n = n0 = 0
    xmin = ymin = 1e9
    xmax = ymax = -1e9
    for row in mtz_rows(raw, ncol):
        x, y = row[xi], row[yi]
        if not (math.isfinite(x) and math.isfinite(y)):
            continue
        n += 1
        xmin, xmax = min(xmin, x), max(xmax, x)
        ymin, ymax = min(ymin, y), max(ymax, y)
        if 0.0 <= x < 1.0 or 0.0 <= y < 1.0:
            n0 += 1
    print(
        f"  n={n}  XDET [{xmin:.2f},{xmax:.2f}]  YDET [{ymin:.2f},{ymax:.2f}]"
    )
    print(
        "  values in [0,1) px: "
        f"{n0}  — MOSFLM 0-based predicted pixels (XDS XOBS is 1-based)"
    )
    print(
        "  Observed centroids are not in this MTZ; compare PL XDET+1 against"
        " INTEGRATE.HKL XOBS/YOBS."
    )


def signed_rmeas(groups, a, c, i_idx=0, s_idx=1):
    """Per-XDS-shell signed-ΣI R-meas, nobs, I/σ, χ² from (I,σ[,...]) lists."""
    nb = len(XDS_EDGES) - 1
    num = [0.0] * nb
    den = [0.0] * nb
    n = [0] * nb
    nall = [0] * nb
    isg = [0.0] * nb
    chi = [0.0] * nb
    for hkl, obs in groups.items():
        d = dsp(*hkl, a, c)
        b = bin_of(d, XDS_EDGES)
        if b is None:
            continue
        nall[b] += len(obs)
        for o in obs:
            s = o[s_idx]
            if s > 0:
                isg[b] += o[i_idx] / s
        if len(obs) < 2:
            continue
        k = len(obs)
        mean = sum(o[i_idx] for o in obs) / k
        f = math.sqrt(k / (k - 1))
        num[b] += f * sum(abs(o[i_idx] - mean) for o in obs)
        den[b] += mean * k
        n[b] += k
        chi[b] += sum(
            (o[i_idx] - mean) ** 2 / max(o[s_idx], 1e-12) ** 2 for o in obs
        ) * k / (k - 1)
    return num, den, n, nall, isg, chi


def report_shells(pl_groups, a, c) -> None:
    print("\n== Signed R-meas in XDS shells (I vs IPR) ==")
    num, den, n, nall, isg, chi = signed_rmeas(pl_groups, a, c, 0, 1)
    nump, denp, np_, nallp, isgp, chip = signed_rmeas(pl_groups, a, c, 2, 3)
    print(
        " dhi    nobs   Rm(I)  Rm(IPR)  XDS   <I/s> <IPR/s>  chi2I  chi2P"
        "  tinyσ%  ΣIshare"
    )
    tiny = [0] * (len(XDS_EDGES) - 1)
    for hkl, obs in pl_groups.items():
        b = bin_of(dsp(*hkl, a, c), XDS_EDGES)
        if b is None:
            continue
        for o in obs:
            s, sp = o[1], o[3]
            if s > 0 and sp < 0.25 * s:
                tiny[b] += 1
    sn, sd = sum(num), sum(den)
    for j in range(len(XDS_EDGES) - 1):
        rm = 100 * num[j] / den[j] if den[j] else float("nan")
        rmp = 100 * nump[j] / denp[j] if denp[j] else float("nan")
        print(
            f"{XDS_EDGES[j + 1]:5.2f} {nall[j]:7d} {fmt(rm)} {fmt(rmp, 7)}"
            f" {XDS_RMEAS[j]:6.1f} {fmt(isg[j] / max(nall[j], 1), 6, 2)}"
            f" {fmt(isgp[j] / max(nall[j], 1), 7, 2)}"
            f" {fmt(chi[j] / max(n[j], 1), 6, 2)}"
            f" {fmt(chip[j] / max(np_[j], 1), 6, 2)}"
            f" {fmt(100 * tiny[j] / max(nall[j], 1), 6, 2)}"
            f" {fmt(100 * den[j] / sd if sd else 0, 7, 1)}"
        )
    print(
        f"total Rm(I)={100 * sn / sd:.2f}  "
        f"Rm(IPR)={100 * sum(nump) / sum(denp):.2f}  nobs={sum(nall)}"
    )
    # Counterfactuals: what the headline would be if a subset matched XDS.
    def tot(nm, dn):
        return 100 * sum(nm) / sum(dn)

    pl = [num[j] / den[j] * 100 if den[j] else float("nan") for j in range(len(num))]
    cf = list(num)
    for j in range(5, len(num)):
        if pl[j] > 0:
            cf[j] = num[j] * XDS_RMEAS[j] / pl[j]
    print(f"CF weak shells (d<1.55) at XDS R-meas: {tot(cf, den):.2f}")
    cf2 = list(cf)
    if pl[4] > 0:
        cf2[4] = num[4] * XDS_RMEAS[4] / pl[4]
    print(f"CF d<1.73 at XDS: {tot(cf2, den):.2f}")
    cf3 = [
        num[j] * XDS_RMEAS[j] / pl[j] if pl[j] > 0 else num[j]
        for j in range(len(num))
    ]
    print(f"CF all shells at XDS R-meas, PL obs weights: {tot(cf3, den):.2f}")
    n3, d3 = list(num), list(den)
    s = XDS_NOBS[0] / max(nall[0], 1)
    n3[0] *= s
    d3[0] *= s
    print(f"CF 3.42 shell obs count at XDS (same R): {tot(n3, d3):.2f}")
    n4 = [
        cf3[j] * XDS_NOBS[j] / max(nall[j], 1) for j in range(len(num))
    ]
    d4 = [den[j] * XDS_NOBS[j] / max(nall[j], 1) for j in range(len(num))]
    print(f"CF all shells at XDS R and XDS obs counts: {tot(n4, d4):.2f}")


def report_obs_ratio(pl_n, xds_n, edges) -> None:
    print("\n== Observation count PL / XDS ==")
    print(" dlo    dhi    PL_n   XDS_n  PL/XDS")
    for j in range(len(edges) - 1):
        ratio = pl_n[j] / xds_n[j] if xds_n[j] else float("nan")
        print(
            f"{min(edges[j], 999):6.1f} {edges[j + 1]:5.2f} {pl_n[j]:7d}"
            f" {xds_n[j]:7d} {fmt(ratio, 6, 2)}"
        )


def report_matched(pl_groups, xds_groups, a, c, osc_deg: float) -> None:
    print("\n== Matched-observation ΣI(PL)/ΣI(XDS) (ref = 10–5.5 Å) ==")
    edges = (1e9, 10, 5.5, 4.5, 3.42, 2.44, 1.99, 1.73, 1.55, 1.41, 1.31, 1.22, 1.15)
    nb = len(edges) - 1
    sx = [[0.0] * 4 for _ in range(nb)]
    sp = [[0.0] * 4 for _ in range(nb)]
    spr = [[0.0] * 4 for _ in range(nb)]
    nm = [0] * nb
    npl = [0] * nb
    sxx = [0.0] * nb
    spp = [0.0] * nb
    sxp = [0.0] * nb
    sxr = [0.0] * nb
    srr = [0.0] * nb
    dphi = [0.0] * nb
    ddx = [0.0] * nb
    ddy = [0.0] * nb
    for hkl, obs in pl_groups.items():
        b = bin_of(dsp(*hkl, a, c), edges)
        if b is None:
            continue
        xlist = xds_groups.get(hkl, ())
        for I, s, ip, sp_, phi, xd, yd in obs:
            npl[b] += 1
            best = None
            for xphi, xx, xy, xi, xs in xlist:
                if abs(xphi - phi) < 0.5 and abs(xx - xd) < 6 and abs(xy - yd) < 6:
                    best = (xphi, xx, xy, xi, xs)
                    break
            if best is None:
                continue
            q = min(3, int(phi / 90.0))
            xi = best[3]
            nm[b] += 1
            sx[b][q] += xi
            sp[b][q] += I
            spr[b][q] += ip
            sxx[b] += xi * xi
            spp[b] += I * I
            sxp[b] += xi * I
            sxr[b] += xi * ip
            srr[b] += ip * ip
            dphi[b] += phi - best[0]
            ddx[b] += xd - best[1]
            ddy[b] += yd - best[2]
    ref_b = 1  # 10–5.5
    tx_ref = sum(sx[ref_b])
    tp_ref = sum(sp[ref_b])
    ref = tp_ref / tx_ref if tx_ref else 1.0
    print(f"reference ratio ΣI_PL/ΣI_XDS in 10–5.5 Å = {ref:.4f}")
    print(
        " dhi   PLobs matched%  I/XDS  IPR/XDS | I/XDS by φ quarter"
        "            | cc(I,X)  <dφ>   <dx>  <dy>"
    )
    for j in range(nb):
        if nm[j] == 0:
            continue
        tx = sum(sx[j])
        n = nm[j]
        qs = " ".join(
            f"{sp[j][q] / sx[j][q] / ref:5.2f}" if sx[j][q] else "   — "
            for q in range(4)
        )
        mx, mp_ = tx / n, sum(sp[j]) / n
        cov = sxp[j] / n - mx * mp_
        va = sxx[j] / n - mx * mx
        vb = spp[j] / n - mp_ * mp_
        cc = cov / math.sqrt(va * vb) if va > 0 and vb > 0 else float("nan")
        print(
            f"{edges[j + 1]:5.2f} {npl[j]:7d} {100 * n / npl[j]:6.1f}"
            f"  {sum(sp[j]) / tx / ref:6.3f} {sum(spr[j]) / tx / ref:7.3f}"
            f" | {qs} | {cc:6.3f}  {dphi[j] / n:6.3f}"
            f" {ddx[j] / n:6.2f} {ddy[j] / n:5.2f}"
        )


def report_loo_slope(pl_groups, xds_groups, a, c) -> None:
    print("\n== PL intensity vs leave-one-out XDS mean (slope / intercept) ==")
    edges = (3.42, 2.44, 1.99, 1.73, 1.55, 1.41, 1.31, 1.22, 1.15)
    nb = len(edges) - 1
    xs_sum = defaultdict(float)
    xs_n = defaultdict(int)
    for hkl, lst in xds_groups.items():
        for _phi, _x, _y, xi, _s in lst:
            xs_sum[hkl] += xi
            xs_n[hkl] += 1
    acc = [[0.0] * 9 for _ in range(nb)]
    for hkl, obs in pl_groups.items():
        b = bin_of(dsp(*hkl, a, c), edges)
        if b is None or xs_n[hkl] < 4:
            continue
        xlist = xds_groups.get(hkl, ())
        for I, s, ip, sp, phi, xd, yd in obs:
            for xphi, xx, xy, xi, xs in xlist:
                if abs(xphi - phi) < 0.5 and abs(xx - xd) < 6 and abs(xy - yd) < 6:
                    pred = (xs_sum[hkl] - xi) / (xs_n[hkl] - 1)
                    c_ = acc[b]
                    c_[0] += 1
                    c_[1] += pred
                    c_[2] += pred * pred
                    c_[3] += I
                    c_[4] += pred * I
                    c_[5] += xi
                    c_[6] += pred * xi
                    c_[7] += ip
                    c_[8] += pred * ip
                    break

    def fit(n, sp, spp, sy, spy):
        vx = spp / n - (sp / n) ** 2
        cov = spy / n - (sp / n) * (sy / n)
        slope = cov / vx if vx > 0 else float("nan")
        return slope, sy / n - slope * sp / n

    print(
        " dhi       n   <Ixds_loo>  XDS slope icpt | PL I slope  icpt"
        "  slope/XDS  icpt/<I>"
    )
    for j in range(nb):
        c_ = acc[j]
        n = c_[0]
        if n < 500:
            print(f"{edges[j + 1]:5.2f} {int(n):7d}")
            continue
        sx, ix = fit(n, c_[1], c_[2], c_[5], c_[6])
        sp_, ip_ = fit(n, c_[1], c_[2], c_[3], c_[4])
        print(
            f"{edges[j + 1]:5.2f} {int(n):7d} {c_[1] / n:9.3f}"
            f"     {sx:6.3f} {ix:6.3f} |"
            f"      {sp_:6.3f} {ip_:6.3f}   {sp_ / sx:8.3f}"
            f"     {ip_ / (c_[1] / n):7.3f}"
        )


def report_centroids(pl_pred, integrate_path: Path, a, c, osc: float = 0.15, zd_max: float | None = None) -> None:
    print("\n== PL predicted vs XDS observed centroids (I/σ ≥ 3) ==")
    X = defaultdict(list)
    with integrate_path.open() as fh:
        for line in fh:
            if not line or line[0] == "!":
                continue
            t = line.split()
            iobs, sig = float(t[3]), float(t[4])
            xo, yo = float(t[12]), float(t[13])
            zd = float(t[7])
            if zd_max is not None and zd > zd_max:
                continue
            if (xo == 0.0 and yo == 0.0) or sig <= 0.0 or iobs / sig < 3.0:
                continue
            X[asu_p4(int(t[0]), int(t[1]), int(t[2]))].append(
                (zd * osc, float(t[5]), float(t[6]), xo, yo)
            )
    nb = len(XDS_EDGES) - 1
    acc = [[[0.0] * 8 for _ in range(5)] for _ in range(nb)]
    for hkl, lst in pl_pred.items():
        b = bin_of(dsp(*hkl, a, c), XDS_EDGES)
        if b is None:
            continue
        for phi, xd, yd in lst:
            for xphi, xc, yc, xo, yo in X.get(hkl, ()):
                if abs(xphi - phi) < 0.5 and abs(xc - xd) < 8 and abs(yc - yd) < 8:
                    ex, ey = xd + 1.0 - xo, yd + 1.0 - yo
                    if abs(ex) > 6 or abs(ey) > 6:
                        break
                    q = (0 if xd < 2215 else 1) + (0 if yd < 2306 else 2)
                    for g in (4, q):
                        c_ = acc[b][g]
                        c_[0] += 1
                        c_[1] += ex
                        c_[2] += ey
                        c_[3] += ex * ex + ey * ey
                        c_[4] += xc - xo
                        c_[5] += yc - yo
                        c_[6] += (xc - xo) ** 2 + (yc - yo) ** 2
                    break
    print(
        " dhi       n | PL_pred-XOBS: <dx>  <dy>  rms |"
        " XCAL-XOBS: <dx>  <dy>  rms |"
        " PL <dx>,<dy> by quadrant"
    )
    for j in range(nb):
        c_ = acc[j][4]
        n = c_[0]
        if n < 30:
            print(f"{XDS_EDGES[j + 1]:5.2f} {int(n):7d}")
            continue
        q = " ".join(
            f"({acc[j][g][1] / max(acc[j][g][0], 1):5.2f},"
            f"{acc[j][g][2] / max(acc[j][g][0], 1):5.2f})"
            for g in range(4)
        )
        print(
            f"{XDS_EDGES[j + 1]:5.2f} {int(n):7d} |"
            f"            {c_[1] / n:6.2f} {c_[2] / n:5.2f}"
            f" {math.sqrt(c_[3] / n):5.2f} |"
            f"         {c_[4] / n:6.2f} {c_[5] / n:5.2f}"
            f" {math.sqrt(c_[6] / n):5.2f} | {q}"
        )


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pl", type=Path, help="ProcessingLab correct.mtz")
    ap.add_argument("--xds-ascii", type=Path, help="XDS_ASCII.HKL")
    ap.add_argument("--integrate", type=Path, help="INTEGRATE.HKL")
    ap.add_argument(
        "--record-tree",
        type=Path,
        help="Write tree.txt (HEAD) and tree.patch (git diff) into this directory",
    )
    ap.add_argument(
        "--repo",
        type=Path,
        default=Path(__file__).resolve().parents[2],
        help="Git repo root for --record-tree (default: ProcessingLab/)",
    )
    ap.add_argument("--osc", type=float, default=0.15, help="Oscillation (deg) for ZD→φ")
    ap.add_argument(
        "--zd-max",
        type=float,
        default=None,
        help="Keep only XDS observations with ZD ≤ this image number (e.g. 400.5 for a 1–400 wedge)",
    )
    args = ap.parse_args()

    if args.record_tree:
        record_tree(args.record_tree, args.repo)
        if args.pl is None:
            return 0

    if args.pl is None:
        ap.error("--pl is required unless only --record-tree is given")

    raw, col, a, c = parse_mtz(args.pl)
    ncol = len(col)
    print(f"PL MTZ {args.pl}")
    print(f"  columns {list(col)}  cell a={a:.4f} c={c:.4f}  nref={len(raw) // ncol}")
    report_xdet_convention(raw, col, ncol)

    ih, ik, il = col["H"], col["K"], col["L"]
    iI, iS = col["I"], col["SIGI"]
    iIP = col.get("IPR", iI)
    iSP = col.get("SIGIPR", iS)
    iFl = col.get("FLAG")
    iXd = col.get("XDET")
    iYd = col.get("YDET")
    iRot = col.get("ROT")

    pl_groups = defaultdict(list)
    pl_n_fine = [0] * (len(FINE_EDGES) - 1)
    pl_pred = defaultdict(list)
    for row in mtz_rows(raw, ncol):
        if iFl is not None and row[iFl] != 0:
            continue
        h, k, l = int(row[ih]), int(row[ik]), int(row[il])
        key = asu_p4(h, k, l)
        I, s = row[iI], row[iS]
        ip = row[iIP]
        sp = row[iSP]
        phi = row[iRot] if iRot is not None else 0.0
        xd = row[iXd] if iXd is not None else 0.0
        yd = row[iYd] if iYd is not None else 0.0
        if not (s > 0):
            continue
        pl_groups[key].append((I, s, ip, sp, phi, xd, yd))
        b = bin_of(dsp(h, k, l, a, c), FINE_EDGES)
        if b is not None:
            pl_n_fine[b] += 1
        pl_pred[key].append((phi, xd, yd))

    report_shells(pl_groups, a, c)

    xds_groups = defaultdict(list)
    xds_n_fine = [0] * (len(FINE_EDGES) - 1)
    if args.xds_ascii:
        for h, k, l, I, s, xd, yd, zd in read_xds_ascii(args.xds_ascii):
            if args.zd_max is not None and zd > args.zd_max:
                continue
            key = asu_p4(h, k, l)
            xds_groups[key].append((zd * args.osc, xd, yd, I, s))
            b = bin_of(dsp(h, k, l, a, c), FINE_EDGES)
            if b is not None:
                xds_n_fine[b] += 1
        report_obs_ratio(pl_n_fine, xds_n_fine, FINE_EDGES)
        report_matched(pl_groups, xds_groups, a, c, args.osc)
        report_loo_slope(pl_groups, xds_groups, a, c)

    if args.integrate:
        report_centroids(pl_pred, args.integrate, a, c, args.osc, args.zd_max)

    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except BrokenPipeError:
        sys.exit(0)
