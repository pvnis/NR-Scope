"""Table of grid_timeout.py results on simulator runs (e.g. the 3 cerisaie seeds). Per seed (test) and setup (fused / 1 / 2), per tracker:
  default    its default settings
  held-out   the point (default + 3 x 3 grid) with the highest mean coverage over the OTHER seeds among those with mean false tracks / map
             <= --ft-budget (none: lowest mean GOSPA), applied to the test seed (the rule of the real runs, results/field_29nov/trackers)
Cells: track coverage within 3 m (fair), all targets pooled (weighted by maps in view) / false tracks per map; per class in the csv.
Each seed on its own (no mean). DNF: job past the time limit.

  python tracking_baselines/held_out_table.py OUT_PREFIX RUN1 RUN2 RUN3 [--ft-budget 4]   -> OUT_PREFIX.md, OUT_PREFIX.csv"""
import collections, csv, glob, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); LOGS = os.path.join(HERE, "..", "logs")
a = sys.argv[1:]; FTB = float(a[a.index("--ft-budget") + 1]) if "--ft-budget" in a else 4.0
a = [x for i, x in enumerate(a) if not x.startswith("--") and (i == 0 or not a[i - 1].startswith("--"))]; out, runs = a[0], a[1:]
CLS = ("car", "van", "truck", "bike", "person")
R = collections.defaultdict(dict); CL = {}
for run in runs:
    CL[run] = json.load(open(os.path.join(LOGS, run, "agents.json")))["cls"]
    for f in glob.glob(os.path.join(HERE, "results", run, "*__*__*.json")):
        name, pt, setup = os.path.basename(f)[:-5].split("__")
        p = json.load(open(f))["position"]
        if p:
            R[(run, setup, name)][pt] = p
def cov(run, p, cls=None):
    v = [(c["fair_coverage"] or 0, c["maps_in_view"]) for c in p.get("cars", []) if c["maps_in_view"] and (cls is None or CL[run][c["car"] - 1] == cls)]
    m = sum(x for _, x in v)
    return 100 * sum(c * x for c, x in v) / m if m else None
def pick(run, setup, name):
    T = R.get((run, setup, name), {}); others = [r for r in runs if r != run]
    if not T:
        return None, None
    common = [p for p in T if all(p in R.get((o, setup, name), {}) for o in others)]
    mean = lambda p, f: sum(f(o, R[(o, setup, name)][p]) for o in others) / len(others)
    ok = [p for p in common if mean(p, lambda o, q: q.get("false_per_map") or 0) <= FTB]
    if ok:
        return max(ok, key=lambda p: mean(p, lambda o, q: cov(o, q) or 0)), T
    return (min(common, key=lambda p: mean(p, lambda o, q: q.get("gospa_m") or 1e9)) if common else None), T
names = sorted({k[2] for k in R}, key=lambda n: (n != "OURS_full", n))
L = ["# Trackers on simulated runs: %s" % ", ".join(runs), "", "Cells: coverage within 3 m (fair, all targets pooled) / false tracks per map. Held-out: tuned on the other seeds "
     "(highest coverage with <= %g false tracks / map), applied to the test seed. Each seed on its own." % FTB, ""]
rows = []
for setup in ("fused", "1", "2"):
    for run in runs:
        L += ["## %s, setup %s" % (run, setup), "", "| Tracker | Default | Held-out (point) |", "|---|---|---|"]
        for n in names:
            hp, T = pick(run, setup, n)
            if T is None:
                continue
            c = lambda p: "%.0f %% / %.2f" % (cov(run, T[p]) or 0, T[p].get("false_per_map") or 0) if p in T else "DNF"
            L.append("| %s | %s | %s |" % (n, c("default"), (c(hp) + " (%s)" % hp) if hp else "DNF"))
            for sel, p in (("default", "default"), ("heldout", hp)):
                if p in T:
                    rows.append(dict(run=run, setup=setup, tracker=n, select=sel, point=p, coverage=cov(run, T[p]), false_per_map=T[p].get("false_per_map"),
                                     gospa_m=T[p].get("gospa_m"), **{"cov_" + k: cov(run, T[p], k) for k in CLS}))
        L.append("")
open(out + ".md", "w").write("\n".join(L) + "\n")
with open(out + ".csv", "w") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("wrote", out + ".md", len(rows), "rows")
