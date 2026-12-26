"""Rfree noise floor across several free-R sets (COMPARISON_PLAN Stage 0.4).

    collect_rfree_noise.py <session> [seed ...] [--names pl dials] [--tags r150 r130]

Reads <session>/dimple/<name>_<tag>.out for the original free set and
<name>_<tag>_s<seed>.out for each seed, and reports mean, sd and range of
R and Rfree. Make the extra sets with make_free_sets.py and run them with
run_dimple.sh's <outname> argument.

Needs no third-party modules; plain python3 is enough.
"""
import glob
import re
import statistics
import sys

argv = sys.argv[1:]
if not argv:
    print(__doc__, file=sys.stderr)
    raise SystemExit(2)


def take(flag, default):
    if flag in argv:
        i = argv.index(flag)
        j = i + 1
        vals = []
        while j < len(argv) and not argv[j].startswith("--"):
            vals.append(argv[j])
            j += 1
        del argv[i:j]
        return vals
    return default


names = take("--names", ["pl", "dials"])
tags = take("--tags", ["r150", "r130"])
S = argv[0]
seeds = [int(x) for x in argv[1:]] or [101, 202, 303]

def rr(outname):
    with open(f"{S}/dimple/{outname}.out") as fh:
        out = fh.read()
    m = re.search(r"refmac5 restr.*?R/Rfree\s+(\S+)/(\S+)\s+->\s+(\S+)/(\S+)", out)
    log = glob.glob(f"{S}/dimple/{outname}/*-refmac5_restr.log")
    nf = None
    if log:
        with open(log[0]) as fh:
            t = fh.read()
        b = re.findall(r"\$TABLE: Cycle\s+\d+\. Rfactor analysis, F distribution v resln\s*:"
                       r".*?\$\$\s*\n(.*?)\$\$.*?\$\$\s*\n(.*?)\$\$", t, re.S)
        if b:
            head, body = b[-1]; head = head.split()
            rows = [l.split() for l in body.strip().splitlines() if l.strip()]
            nf = sum(int(r[head.index("NR_free")]) for r in rows)
    return float(m.group(3)), float(m.group(4)), nf

print(f"{'set':16s} {'free-R':>8s} {'R':>8s} {'Rfree':>8s} {'gap':>7s} {'Nfree':>6s}")
summary = {}
for name in names:
    for tag in tags:
        rows = []
        for seed, outname in [("orig", f"{name}_{tag}")] + \
                             [(f"s{x}", f"{name}_{tag}_s{x}") for x in seeds]:
            r, f, nf = rr(outname)
            rows.append((seed, r, f, nf))
            print(f"{name+' '+tag:16s} {seed:>8s} {r:8.4f} {f:8.4f} {f-r:7.4f} {str(nf):>6s}")
        R = [x[1] for x in rows]; F = [x[2] for x in rows]
        summary[(name, tag)] = (R, F)
        print(f"{'':16s} {'spread':>8s} {max(R)-min(R):8.4f} {max(F)-min(F):8.4f}")
        print(f"{'':16s} {'sd':>8s} {statistics.stdev(R):8.4f} {statistics.stdev(F):8.4f}")
        print(f"{'':16s} {'mean':>8s} {statistics.mean(R):8.4f} {statistics.mean(F):8.4f}\n")

print("=== noise floor, pooled over both programs ===")
for tag in tags:
    for n in names:
        F = summary[(n, tag)][1]
        print(f"{tag} {n:8s}: Rfree sd {statistics.stdev(F):.4f}  "
              f"range {max(F) - min(F):.4f}  "
              f"se of mean {statistics.stdev(F) / len(F) ** 0.5:.4f}")
    if len(names) == 2:
        a, b = (statistics.mean(summary[(n, tag)][1]) for n in names)
        sa, sb = (statistics.stdev(summary[(n, tag)][1]) for n in names)
        k = len(summary[(names[0], tag)][1])
        se = (sa * sa / k + sb * sb / k) ** 0.5
        print(f"      mean {names[0]} - {names[1]} = {a - b:+.4f}  "
              f"(se {se:.4f}, {abs(a - b) / se:.1f} sigma)")
