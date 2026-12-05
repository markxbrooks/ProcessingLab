"""Head-to-head summary: Aimless statistics, DIMPLE/REFMAC R and Rfree, and
the relative intensity fall-off.

    summarize.py <session> <tag> [reference] [name ...]

<session>    directory holding merge/ and dimple/.
<tag>        resolution tag used when merging, e.g. r150 or r130.
<reference>  program the intensity-ratio table is relative to; default
             dials, or the first discovered name if dials is absent.
[name ...]   restrict and order the columns; default is every merge that
             has both an Aimless log and a DIMPLE run for this tag.

Needs gemmi and numpy. Run it with CCP4's python if that is where they live:
    /Applications/ccp4-9/bin/ccp4-python summarize.py <session> <tag>
"""
import glob
import os
import re
import sys

import gemmi
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import aimless_stats as A  # noqa: E402

from headtohead_util import discover_names, label  # noqa: E402

if len(sys.argv) < 3:
    print(__doc__, file=sys.stderr)
    raise SystemExit(2)

session, tag = sys.argv[1], sys.argv[2]
rest = sys.argv[3:]
ref = rest[0] if rest else None
names = rest[1:]

if not names:
    names = [n for n in discover_names(session, tag)
             if os.path.exists(os.path.join(session, "dimple", f"{n}_{tag}.out"))]
if not names:
    raise SystemExit(f"no merge+dimple pairs found under {session} for tag {tag}")
if ref is None:
    ref = "dials" if "dials" in names else names[0]
if ref not in names:
    raise SystemExit(f"reference {ref!r} is not among {names}")


def dimple(name):
    """R, Rfree and the per-shell table from one DIMPLE run."""
    d = os.path.join(session, "dimple", f"{name}_{tag}")
    with open(d + ".out") as fh:
        out = fh.read()
    restr = re.search(
        r"refmac5 restr.*?R/Rfree\s+(\S+)/(\S+)\s+->\s+(\S+)/(\S+)", out)
    rms = re.findall(r"RMS:\s+bond \S+ -> (\S+)\s+angle \S+ -> (\S+)", out)[-1]
    rigid = re.search(r"refmac5 rigid.*?R\s+(\S+)\s+->\s+(\S+)", out)
    b = re.search(r"truncate.*?B=(\S+)", out).group(1)
    logs = glob.glob(os.path.join(d, "*-refmac5_restr.log"))
    if not logs:
        raise SystemExit(f"no refmac5_restr log in {d}")
    with open(logs[0]) as fh:
        log = fh.read()
    blocks = re.findall(
        r"\$TABLE: Cycle\s+\d+\. Rfactor analysis, F distribution v resln\s*:"
        r".*?\$\$\s*\n(.*?)\$\$.*?\$\$\s*\n(.*?)\$\$", log, re.S)
    head, body = blocks[-1]
    head = head.split()
    rows = [l.split() for l in body.strip().splitlines() if l.strip()]
    nw = sum(int(r[head.index("NR_used")]) for r in rows)
    nf = sum(int(r[head.index("NR_free")]) for r in rows)
    sh = [(1 / float(r[head.index("M(4SSQ/LL)")]) ** 0.5,
           float(r[head.index("Rf_used")]),
           float(r[head.index("Rf_free")])) for r in rows]
    return {"r": float(restr.group(3)), "rfree": float(restr.group(4)),
            "rigid": float(rigid.group(2)), "bond": float(rms[0]),
            "angle": float(rms[1]), "wilsonB": float(b),
            "nwork": nw, "nfree": nf, "shells": sh}


S, D = {}, {}
for n in names:
    with open(os.path.join(session, "merge", n, tag, "aimless.log")) as fh:
        log = fh.read()
    S[n] = (A.summary(log), A.shells(log))
    D[n] = dimple(n)

s0 = S[names[0]][0]
print(f"=== 2400 frames, common range {s0['d_max'][0]:.1f}-{s0['d_min'][0]:.2f} A "
      f"(tag {tag}, session {os.path.basename(os.path.normpath(session))}) ===\n")
print("Merging statistics (Aimless, identical step for every program)")
print(f"{'':22s} {'obs':>8s} {'unique':>7s} {'compl%':>7s} {'mult':>5s} "
      f"{'Rmeas':>6s} {'Rpim':>6s} {'I/sd':>5s} {'CC1/2':>6s} | "
      f"{'outer shell: Rmeas':>18s} {'I/sd':>5s} {'CC1/2':>6s} {'compl%':>7s}")
for n in names:
    s = S[n][0]
    print(f"{label(n):22s} {int(s['nobs'][0]):8d} {int(s['nuniq'][0]):7d} "
          f"{s['compl'][0]:7.1f} {s['mult'][0]:5.1f} {s['rmeas'][0]:6.3f} "
          f"{s['rpim'][0]:6.3f} {s['isig'][0]:5.1f} {s['cchalf'][0]:6.3f} | "
          f"{s['rmeas'][2]:18.3f} {s['isig'][2]:5.1f} {s['cchalf'][2]:6.3f} "
          f"{s['compl'][2]:7.1f}")

print("\nDIMPLE defaults, shared model and free-R set")
print(f"{'':22s} {'R':>7s} {'Rfree':>7s} {'gap':>6s} {'Nwork':>6s} "
      f"{'Nfree':>6s} {'rigid R':>8s} {'Wilson B':>9s} {'bond':>6s} {'angle':>6s}")
for n in names:
    d = D[n]
    print(f"{label(n):22s} {d['r']:7.4f} {d['rfree']:7.4f} "
          f"{d['rfree'] - d['r']:6.4f} {d['nwork']:6d} {d['nfree']:6d} "
          f"{d['rigid']:8.4f} {d['wilsonB']:9.1f} {d['bond']:6.3f} {d['angle']:6.2f}")
print("\nRanking by Rfree: " + " < ".join(
    f"{label(n)} {D[n]['rfree']:.4f}" for n in sorted(names, key=lambda n: D[n]['rfree'])))

print("\nREFMAC final cycle by shell: Rwork / Rfree")
print("  d(A)  " + "".join(f"{n:>16s}" for n in names))
for i, (d, _, _) in enumerate(D[names[0]]["shells"]):
    print(f"  {d:5.2f} " + "".join(
        f"   {D[n]['shells'][i][1]:5.3f} / {D[n]['shells'][i][2]:5.3f}" for n in names))

# Intensity fall-off: sum of merged IMEAN over reflections common to every
# program, per shell, relative to the reference and normalised over 6-3 A.
I = {}
cell = None
for n in names:
    m = gemmi.read_mtz_file(os.path.join(session, "merge", n, tag, "aimless.mtz"))
    a = np.array(m, copy=False)
    lab = [c.label for c in m.columns]
    hkl = [tuple(int(x) for x in r[:3]) for r in a]
    I[n] = dict(zip(hkl, a[:, lab.index("IMEAN")]))
    cell = m.cell
common = set.intersection(*(set(k for k, v in I[n].items() if np.isfinite(v))
                            for n in names))
hk = np.array(sorted(common))
d = np.array([cell.calculate_d(list(map(int, h))) for h in hk])
V = {n: np.array([I[n][tuple(h)] for h in hk]) for n in names}
mid = (d < 6) & (d > 3)
norm = {n: V[n][mid].sum() / V[ref][mid].sum() for n in names}
edges = [19.7, 6, 4, 3, 2.5, 2.2, 2.0, 1.85, 1.7, 1.6, 1.5, 1.45, 1.4, 1.35, 1.3]
edges = [e for e in edges if e >= s0['d_min'][0] - 1e-6]
print(f"\nSum of merged I relative to {label(ref)}, common reflections "
      f"({len(hk)}), normalised over 6-3 A")
print("  shell (A)     " + "".join(f"{n:>12s}" for n in names if n != ref) + "   n")
for hi, lo in zip(edges[:-1], edges[1:]):
    sel = (d <= hi) & (d > lo)
    print(f"  {hi:5.2f}-{lo:4.2f}  " + "".join(
        f"{V[n][sel].sum() / V[ref][sel].sum() / norm[n]:12.3f}"
        for n in names if n != ref) + f"   {int(sel.sum())}")
print(f"\nPearson correlation of merged I with {label(ref)}: " + ", ".join(
    f"{label(n)} {np.corrcoef(V[n], V[ref])[0, 1]:.4f}" for n in names if n != ref))
