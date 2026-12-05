"""Pull overall and per-shell statistics out of an Aimless log (same table for every program)."""
import re, sys, json

def tables(log):
    out = {}
    for m in re.finditer(r"\$TABLE:\s*(.*?):\s*\n\$GRAPHS.*?\$\$\s*\n(.*?)\$\$.*?\$\$\s*\n(.*?)\$\$", log, re.S):
        title, head, body = m.group(1).strip(), m.group(2).split(), m.group(3)
        rows = [l.split() for l in body.strip().splitlines() if l.strip()]
        out[title] = (head, rows)
    return out

def find(tabs, key):
    return next(v for k, v in tabs.items() if k.startswith(key) and "with & without" not in k)

def summary(log):
    s = log[log.rindex("Summary data for"):]
    def row(label):
        m = re.search(re.escape(label) + r"\s+(\S+)\s+(\S+)\s+(\S+)", s)
        return [float(x) for x in m.groups()]
    keys = {"d_max": "Low resolution limit", "d_min": "High resolution limit",
            "rmeas": "Rmeas (all I+ & I-)", "rpim": "Rpim (all I+ & I-)",
            "nobs": "Total number of observations", "nuniq": "Total number unique",
            "isig": "Mean((I)/sd(I))", "cchalf": "Mn(I) half-set correlation CC(1/2)",
            "compl": "Completeness", "mult": "Multiplicity"}
    return {k: row(v) for k, v in keys.items()}

def shells(log):
    tabs = tables(log)
    h, r = find(tabs, "Analysis against resolution")
    hc, rc = find(tabs, "Completeness & multiplicity v. resolution")
    hh, rh = find(tabs, "Correlations CC(1/2) within dataset")
    res = []
    for a, c, x in zip(r, rc, rh):
        res.append({"d_mid": float(a[h.index("Dmid")]),
                    "rmeas": float(a[h.index("Rmeas")]), "isig": float(a[h.index("Mn(I/sd)")]),
                    "nmeas": int(c[hc.index("Nmeas")]), "nref": int(c[hc.index("Nref")]),
                    "compl": float(c[hc.index("%poss")]), "mult": float(c[hc.index("Mlplct")]),
                    "cchalf": float(x[hh.index("CC1/2")])})
    return res

if __name__ == "__main__":
    log = open(sys.argv[1]).read()
    print(json.dumps({"summary": summary(log), "shells": shells(log)}, indent=1))
