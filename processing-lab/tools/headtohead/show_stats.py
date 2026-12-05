"""Print Aimless statistics for one or more merges side by side.

    show_stats.py <session> <tag> [name ...]

Reads <session>/merge/<name>/<tag>/aimless.log and writes stats.json beside
each one. With no names, every merge that has a log for this tag is shown.
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import aimless_stats as A  # noqa: E402

from headtohead_util import discover_names  # noqa: E402

if len(sys.argv) < 3:
    print(__doc__, file=sys.stderr)
    raise SystemExit(2)

session, tag = sys.argv[1], sys.argv[2]
names = sys.argv[3:] or discover_names(session, tag)
if not names:
    raise SystemExit(f"no merges found under {session}/merge/*/{tag}/aimless.log")

D = {}
for n in names:
    path = os.path.join(session, "merge", n, tag, "aimless.log")
    with open(path) as fh:
        log = fh.read()
    D[n] = {"summary": A.summary(log), "shells": A.shells(log)}
    with open(os.path.join(session, "merge", n, tag, "stats.json"), "w") as fh:
        json.dump(D[n], fh, indent=1)

for n in names:
    s = D[n]["summary"]
    print(
        f"{n:12s} {s['d_max'][0]:6.2f}-{s['d_min'][0]:.2f} A  "
        f"obs {int(s['nobs'][0]):8d}  unique {int(s['nuniq'][0]):6d}  "
        f"compl {s['compl'][0]:5.1f}  mult {s['mult'][0]:4.1f}  "
        f"Rmeas {s['rmeas'][0]:.3f}  Rpim {s['rpim'][0]:.3f}  "
        f"I/sd {s['isig'][0]:5.1f}  CC1/2 {s['cchalf'][0]:.3f}  | outer: "
        f"Rmeas {s['rmeas'][2]:.3f} I/sd {s['isig'][2]:.1f} "
        f"CC1/2 {s['cchalf'][2]:.3f} compl {s['compl'][2]:.1f}"
    )

for key, fmt in (("rmeas", "%7.3f"), ("isig", "%7.1f"), ("cchalf", "%7.3f"),
                 ("compl", "%7.1f"), ("mult", "%7.1f")):
    print(f"\n{key} by shell (d_mid):")
    print("  d_mid " + "".join("%7.2f" % s["d_mid"] for s in D[names[0]]["shells"]))
    for n in names:
        print(f"  {n:10s} " + "".join(fmt % s[key] for s in D[n]["shells"]))
