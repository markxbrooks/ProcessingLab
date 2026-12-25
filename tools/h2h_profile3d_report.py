#!/usr/bin/env python3
"""Collect a head-to-head run into a markdown report.

Reads only files the driver wrote. Anything missing is reported as missing
rather than guessed at, and a figure that could not be parsed prints as "--"
so a hole in the table is visible instead of silently absent.

Run with python3 -I: it parses program output, which is untrusted input.
"""
import argparse
import os
import re
import sys

ARM_LABEL = {
    "xds": "XDS",
    "pl2d": "PL 2D profile",
    "pl3d": "PL 3D profile",
}


def read(path):
    try:
        with open(path, "r", errors="replace") as fh:
            return fh.read()
    except OSError:
        return ""


def rfree(path):
    """Final R-work / R-free from dimple stdout or a refmac log.

    dimple prints one line per refinement step as

        R/Rfree  0.1861/0.1973  ->  0.1714/0.1896

    where the pair AFTER the arrow is the result of that step. Taking the
    pair before it, or the first match instead of the last, silently reports
    a mid-refinement value -- so match the arrow explicitly and take the
    final line.
    """
    txt = read(path)
    hits = re.findall(
        r"R/Rfree\s+[0-9.]+/[0-9.]+\s*->\s*([0-9.]+)/([0-9.]+)", txt
    )
    if not hits:
        # refmac's own log, when dimple's stdout was not captured.
        hits = re.findall(
            r"Final +R +values?[^0-9\-]*([0-9.]+)[ \t]+([0-9.]+)", txt
        )
    if not hits:
        return None
    try:
        return float(hits[-1][0]), float(hits[-1][1])
    except ValueError:
        return None


def find_refine_log(outdir, arm, tag, free):
    """Look wherever dimple may have left the numbers.

    The driver redirects dimple's stdout to dimple.log inside the output
    directory, but a run made by hand leaves it in <dir>.out alongside, and
    dimple itself numbers its refmac logs (07-refmac5_restr.log). Try all
    three rather than assume one layout.
    """
    base = os.path.join(outdir, "dimple", f"{arm}_r{tag}_{free}")
    candidates = [
        os.path.join(base, "dimple.log"),
        base + ".out",
    ]
    try:
        for name in sorted(os.listdir(base)):
            if name.endswith("refmac5_restr.log"):
                candidates.append(os.path.join(base, name))
    except OSError:
        pass
    for p in candidates:
        if os.path.exists(p):
            got = rfree(p)
            if got:
                return got
    return None


def aimless_overall(outdir, arm, tag):
    """Overall and outer-shell merging statistics from an aimless log."""
    txt = read(os.path.join(outdir, "merge", arm, f"r{tag}", "aimless.log"))
    if not txt:
        return {}
    want = {
        "rmeas": r"Rmeas \(all I\+ & I-\)\s+(-?[0-9.]+)\s+(-?[0-9.]+)\s+(-?[0-9.]+)",
        "rpim": r"Rpim \(all I\+ & I-\)\s+(-?[0-9.]+)\s+(-?[0-9.]+)\s+(-?[0-9.]+)",
        "cchalf": r"Mn\(I\) half-set correlation CC\(1/2\)\s+"
                  r"([0-9.-]+)\s+([0-9.-]+)\s+([0-9.-]+)",
        "completeness": r"Completeness\s+(-?[0-9.]+)\s+(-?[0-9.]+)\s+(-?[0-9.]+)",
        "multiplicity": r"Multiplicity\s+(-?[0-9.]+)\s+(-?[0-9.]+)\s+(-?[0-9.]+)",
        "isigma": r"Mean\(\(I\)/sd\(I\)\)\s+(-?[0-9.]+)\s+(-?[0-9.]+)\s+(-?[0-9.]+)",
    }
    out = {}
    for key, pat in want.items():
        m = re.search(pat, txt)
        if m:
            # aimless prints overall, inner, outer.
            out[key] = (float(m.group(1)), float(m.group(3)))
    m = re.search(r"Total number of observations\s+(\d+)", txt)
    if m:
        out["nobs"] = (int(m.group(1)), 0)
    m = re.search(r"Total number unique\s+(\d+)", txt)
    if m:
        out["nuniq"] = (int(m.group(1)), 0)
    return out


def counts(outdir, arm):
    txt = read(os.path.join(outdir, arm, "counts.txt"))
    preds = integrated = wall = None
    m = re.search(r"preds=(\d+) integrated=(\d+)", txt)
    if m:
        preds, integrated = int(m.group(1)), int(m.group(2))
    m = re.search(r"([0-9.]+) real", txt)
    if m:
        wall = float(m.group(1))
    return preds, integrated, wall


def fmt(v, nd=4):
    return "--" if v is None else f"{v:.{nd}f}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--arms", required=True)
    ap.add_argument("--cuts", required=True)
    ap.add_argument("--last", required=True)
    ap.add_argument("--free", required=True)
    a = ap.parse_args()

    arms = a.arms.split(",")
    cuts = a.cuts.split(",")
    free = a.free.split(",")
    o = a.out

    print("# XDS vs PL 2D vs PL 3D profile fitting\n")
    print(f"Frames 1-{a.last}. Free sets: {', '.join(free)}. "
          f"Merged with `pointless` SETTING SYMMETRY-BASED then `aimless` "
          f"INTENSITIES COMBINE; refined with `dimple` against one reference "
          f"model.\n")

    # --- the metric that decides -------------------------------------
    print("## Paired four-set R-free\n")
    print("The only metric this project ranks on. Four shared free sets, so "
          "a difference cannot be one lucky partition.\n")
    for cut in cuts:
        tag = cut.replace(".", "")
        print(f"### {cut} A\n")
        head = "| arm | " + " | ".join(free) + " | mean R-free | mean R-work |"
        print(head)
        print("|" + "---|" * (len(free) + 3))
        means = {}
        for arm in arms:
            vals, works = [], []
            cells = []
            for f in free:
                got = find_refine_log(o, arm, tag, f)
                if got:
                    works.append(got[0])
                    vals.append(got[1])
                    cells.append(fmt(got[1]))
                else:
                    cells.append("--")
            mean_free = sum(vals) / len(vals) if vals else None
            mean_work = sum(works) / len(works) if works else None
            means[arm] = (mean_free, vals)
            print(f"| {ARM_LABEL.get(arm, arm)} | " + " | ".join(cells) +
                  f" | **{fmt(mean_free)}** | {fmt(mean_work)} |")
        print()
        # Pairwise, set by set: the sign in every set is what matters, not
        # the mean alone.
        done = set()
        for i, x in enumerate(arms):
            for y in arms[i + 1:]:
                mx, vx = means[x]
                my, vy = means[y]
                if mx is None or my is None or len(vx) != len(vy) or not vx:
                    continue
                d = [p - q for p, q in zip(vx, vy)]
                better = sum(1 for v in d if v < 0)
                key = (x, y)
                if key in done:
                    continue
                done.add(key)
                mean_d = sum(d) / len(d)
                worst = max(abs(v) for v in d)
                print(f"- **{ARM_LABEL.get(x, x)} - {ARM_LABEL.get(y, y)}** = "
                      f"{mean_d:+.4f} mean; "
                      f"{ARM_LABEL.get(x, x)} better in {better}/{len(d)} sets; "
                      f"largest single-set gap {worst:.4f}")
        print()

    # --- merging statistics, deliberately not ranked -------------------
    print("## Merging statistics\n")
    print("Printed for completeness and **not** used to rank. On this "
          "dataset R-meas puts XDS ahead of PL while R-free puts it last of "
          "four: PL's R-meas is better in every shell beyond about 2.0 A and "
          "worse in the strong low-resolution shells that dominate the "
          "overall figure. See doc/PL_XDS_PAIRED_PLAN_20261206.md.\n")
    rows = [
        ("R-meas (all I+ & I-)", "rmeas", 3),
        ("R-pim (all I+ & I-)", "rpim", 3),
        ("CC(1/2)", "cchalf", 3),
        ("Mean(I)/sd(I)", "isigma", 2),
        ("Completeness %", "completeness", 1),
        ("Multiplicity", "multiplicity", 1),
    ]
    for cut in cuts:
        tag = cut.replace(".", "")
        stats = {arm: aimless_overall(o, arm, tag) for arm in arms}
        print(f"### {cut} A (overall / outer shell)\n")
        print("| statistic | " + " | ".join(ARM_LABEL.get(x, x) for x in arms) + " |")
        print("|" + "---|" * (len(arms) + 1))
        for label, key, nd in rows:
            cells = []
            for arm in arms:
                v = stats[arm].get(key)
                cells.append("--" if not v else
                             f"{v[0]:.{nd}f} / {v[1]:.{nd}f}")
            print(f"| {label} | " + " | ".join(cells) + " |")
        for arm in arms:
            v = stats[arm].get("rmeas")
            if v and (v[0] < 0 or v[1] < 0):
                print(f"| **{ARM_LABEL.get(arm, arm)}: negative R-meas** | "
                      + " | ".join(
                          ["net-negative mean intensity in that shell"]
                          + [""] * (len(arms) - 1)) + " |")
        for label, key in (("observations", "nobs"), ("unique", "nuniq")):
            cells = []
            for arm in arms:
                v = stats[arm].get(key)
                cells.append("--" if not v else f"{v[0]:,}")
            print(f"| {label} | " + " | ".join(cells) + " |")
        print()

    # --- integration cost ---------------------------------------------
    print("## Integration\n")
    print("| arm | predictions | integrated | wall (s) |")
    print("|---|---|---|---|")
    for arm in arms:
        p, i, w = counts(o, arm)
        print(f"| {ARM_LABEL.get(arm, arm)} | "
              f"{'--' if p is None else format(p, ',')} | "
              f"{'--' if i is None else format(i, ',')} | "
              f"{'--' if w is None else format(w, '.1f')} |")
    print()
    print("PL's 3D path integrates one shoebox per unique HKL where the 2D "
          "path integrates one slice per frame, so its prediction count is "
          "not comparable to the 2D arm's. Compare `integrated`, and read "
          "multiplicity above to check the 3D arm did not collapse "
          "symmetry-equivalent observations.\n")

    missing = []
    for arm in arms:
        for cut in cuts:
            tag = cut.replace(".", "")
            if not os.path.exists(
                os.path.join(o, "merge", arm, f"r{tag}", "scaled.mtz")
            ):
                missing.append(f"{arm} at {cut} A did not merge")
            for f in free:
                if find_refine_log(o, arm, tag, f) is None:
                    missing.append(f"{arm} at {cut} A, free set {f}, no R-free")
    if missing:
        print("## Incomplete\n")
        for m in missing:
            print(f"- {m}")
        print()
        return 0
    return 0


if __name__ == "__main__":
    sys.exit(main())
