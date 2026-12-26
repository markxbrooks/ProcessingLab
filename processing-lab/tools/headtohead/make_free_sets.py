"""Write free-R sets that differ, for measuring the noise floor in Rfree.

    make_free_sets.py <base.mtz> <out-prefix> <seed> [seed ...]

CCP4 ``freerflag`` 2.2 has no seed keyword and is deterministic: running it
repeatedly on the same input returns the identical selection, so it cannot
produce the independent sets COMPARISON_PLAN Stage 0 item 4 asks for. This
takes an MTZ that already carries a ``FreeR_flag`` column (a freerflag
output) and rewrites that column with a seeded uniform draw of the same
fraction, leaving everything else in the file alone.

A uniform draw matches what freerflag does. Measured on the thaumatin set,
freerflag's own 5.07% selection varies 4.67-5.35% across equal-count
resolution deciles, which is within binomial noise for p = 0.05 at
n = 10,462 per decile -- i.e. it is not stratified by resolution.

Writes <out-prefix><seed>.mtz for each seed and prints the overlap between
each new set and the original, as a check that they really differ.

Run with CCP4's python (needs gemmi and numpy):
    /Applications/ccp4-9/bin/ccp4-python make_free_sets.py ...
"""
import sys

import gemmi
import numpy as np

if len(sys.argv) < 4:
    print(__doc__, file=sys.stderr)
    raise SystemExit(2)

base, prefix, seeds = sys.argv[1], sys.argv[2], [int(s) for s in sys.argv[3:]]

mtz = gemmi.read_mtz_file(base)
labels = [c.label for c in mtz.columns]
if "FreeR_flag" not in labels:
    raise SystemExit(f"{base} has no FreeR_flag column (columns: {labels})")
col = labels.index("FreeR_flag")

data = np.array(mtz, copy=True)
original = data[:, col] == 0
n = data.shape[0]
n_free = int(original.sum())
print(f"{base}: {n} reflections, {n_free} free ({100.0 * n_free / n:.3f}%)")

for seed in seeds:
    rng = np.random.default_rng(seed)
    pick = rng.choice(n, size=n_free, replace=False)
    flags = np.ones(n, dtype=data.dtype)
    flags[pick] = 0.0
    out = data.copy()
    out[:, col] = flags
    m = gemmi.read_mtz_file(base)
    m.set_data(out)
    path = f"{prefix}{seed}.mtz"
    m.write_to_file(path)
    new = flags == 0
    print(f"  seed {seed:>4d} -> {path}  free {int(new.sum())}  "
          f"overlap with original {int((new & original).sum())} "
          f"({100.0 * (new & original).sum() / n_free:.1f}%, "
          f"expected ~{100.0 * n_free / n:.1f}% by chance)")
