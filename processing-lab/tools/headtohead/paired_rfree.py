"""Paired Rfree across the free-R sets: the sharp form of the comparison.

    paired_rfree.py <session> <tag> <baseline> <name> [<name> ...] [--seeds 101 202 303]

Reads <session>/dimple/<name>_<tag>.out for the original free set and
<name>_<tag>_s<seed>.out for each seed, then reports, for every <name>,
the per-set difference against <baseline> with the standard error of the
mean difference and its significance.

Why paired, and why this rather than collect_rfree_noise.py: which
reflections land in the free set is the dominant noise in Rfree, and it is
*common* to every program merged against the same free.mtz, so it cancels
in a per-set difference. Stage 0 measured the single-set Rfree sd at
0.0015-0.0031, so one free set cannot resolve a difference below about
0.007 -- yet the paired four-set difference resolves ~0.002, and Stage 4's
decisions turned on differences of 0.0008. collect_rfree_noise.py computes
an *unpaired* standard error from each program's own sd, which is the
right tool for measuring the noise floor and the wrong one for comparing
two merges.

A positive difference means <baseline> has the higher Rfree, i.e. <name>
is better.

Make the extra sets with make_free_sets.py; run the refinements with
dimple_sweep.sh, whose <name> <tag> are the same ones used here.

Needs no third-party modules; plain python3 is enough.
"""
import re
import statistics
import sys


def rfree(session, outname):
    with open(f"{session}/dimple/{outname}.out") as fh:
        text = fh.read()
    m = re.search(
        r"refmac5 restr.*?R/Rfree\s+(\S+)/(\S+)\s+->\s+(\S+)/(\S+)", text
    )
    if m is None:
        raise SystemExit(f"{outname}.out: no refmac5 R/Rfree line")
    return float(m.group(4))


def main(argv):
    argv = argv[1:]
    seeds = ["101", "202", "303"]
    if "--seeds" in argv:
        i = argv.index("--seeds")
        j = i + 1
        got = []
        while j < len(argv) and not argv[j].startswith("--"):
            got.append(argv[j])
            j += 1
        del argv[i:j]
        if got:
            seeds = got
    if len(argv) < 3:
        raise SystemExit(__doc__)
    session, tag, names = argv[0], argv[1], argv[2:]
    sets = ["orig"] + [f"s{s}" for s in seeds]

    data = {}
    for n in names:
        try:
            data[n] = [
                rfree(session, f"{n}_{tag}" if s == "orig" else f"{n}_{tag}_{s}")
                for s in sets
            ]
        except (OSError, SystemExit) as exc:
            print(f"  {n}: missing ({exc})", file=sys.stderr)
    if not data:
        raise SystemExit("no refinements found")

    print(f"=== {tag} ===")
    print(f"{'program':16s} " + " ".join(f"{s:>8s}" for s in sets) + f" {'mean':>8s}")
    for n, v in data.items():
        print(
            f"{n:16s} " + " ".join(f"{x:8.4f}" for x in v)
            + f" {statistics.mean(v):8.4f}"
        )

    base_name = names[0]
    if base_name not in data:
        raise SystemExit(f"baseline {base_name} has no refinements")
    base = data[base_name]
    print(
        f"\n{base_name + ' minus':16s} " + " ".join(f"{s:>8s}" for s in sets)
        + f" {'mean':>8s} {'se':>7s} {'sigma':>6s}"
    )
    for n, v in data.items():
        if n == base_name:
            continue
        d = [a - b for a, b in zip(base, v)]
        mu = statistics.mean(d)
        se = statistics.stdev(d) / len(d) ** 0.5 if len(d) > 1 else 0.0
        print(
            f"{n:16s} " + " ".join(f"{x:+8.4f}" for x in d)
            + f" {mu:+8.4f} {se:7.4f} {abs(mu) / se if se else 0.0:6.1f}"
        )
    print("\nPositive = baseline is worse (higher Rfree).")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
