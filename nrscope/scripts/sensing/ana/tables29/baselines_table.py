#!/usr/bin/env python3
"""Table of baselines.py results. Per tracker and receiver setup (rx1 / rx2 / fused) on the TEST run:
  default    the tracker's published / default settings
  held-out   the grid point (default included) with the lowest mean GOSPA over the TUNING runs (same field, other runs), applied to the test run
  oracle     the grid point with the lowest GOSPA on the test run itself (optimistic bound, same for every tracker)
  coverage   the grid point with the highest mean coverage over the TUNING runs among those with mean false tracks / map <= --ft-budget
             (GOSPA with one target and several false tracks rewards tracking nothing; this rule follows the paper's headline metric)
Cells: track coverage within 3 m (fair; the target's own, one target per run) / false tracks per map / GOSPA (m). Final tracker scoring of the 29 Nov tables.

  python3 baselines_table.py SCORES.jsonl OUT.md --test car_tab --tune car_notab,car_tab_low"""
import collections, json, sys
a = sys.argv[1:]; opt = lambda k, d: a[a.index(k) + 1] if k in a else d
test, tune = opt("--test", "car_tab"), opt("--tune", "car_notab,car_tab_low").split(","); FTB = float(opt("--ft-budget", "4"))
R = collections.defaultdict(dict)
for l in open(a[0]):
    r = json.loads(l)
    if "error" not in r and r.get("gospa_m") is not None:
        R[(r["tag"], r["rx"], r["tracker"])][r["point"]] = r
def cov(r):
    m = sum(t["maps_in_view"] for t in r["targets"])
    return 100 * sum((t["track_cov_3m"] or 0) * t["maps_in_view"] for t in r["targets"]) / m if m else float("nan")
cell = lambda r: "%.0f %% / %.2f / %.1f" % (cov(r), r["false_per_map"] or 0, r["gospa_m"]) if r else "DNF"
TR = sorted({k[2] for k in R}, key=lambda n: (n != "OURS_full", n))
L = ["# Trackers on the real run %s (final scoring of the 29 Nov tables; TRS + anchored DM-RS, 4 streams)" % test, "",
     "Cells: track coverage within 3 m (fair) / false tracks per map / GOSPA (m). Same tuning budget for every tracker: default + 3 x 3 grid (tune.py GRIDS).",
     "Held-out: grid point with the lowest mean GOSPA over %s (same field, other runs), applied to %s. Oracle: lowest GOSPA on %s itself." % (", ".join(tune), test, test), ""]
for rx in ("fused", "rx1", "rx2"):
    L += ["## %s" % rx, "", "| Tracker | Default | Held-out, GOSPA (point) | Held-out, coverage with <= %g false tracks / map (point) | Oracle, GOSPA (point) |" % FTB, "|---|---|---|---|---|"]
    for n in TR:
        T = R.get((test, rx, n), {})
        if not T:
            continue
        common = [p for p in T if all(p in R.get((u, rx, n), {}) for u in tune)]
        ho = min(common, key=lambda p: sum(R[(u, rx, n)][p]["gospa_m"] for u in tune)) if common else None
        orc = min(T, key=lambda p: T[p]["gospa_m"])
        ok = [p for p in common if sum(R[(u, rx, n)][p]["false_per_map"] or 0 for u in tune) / len(tune) <= FTB]
        hc = max(ok, key=lambda p: sum(cov(R[(u, rx, n)][p]) for u in tune)) if ok else None
        gp = lambda p: "default" if p == "default" else ", ".join("%s=%g" % kv for kv in T[p]["grid_params"].items())
        L.append("| %s | %s | %s | %s | %s |" % (n, cell(T.get("default")), cell(T[ho]) + " (%s)" % gp(ho) if ho else "n/a", cell(T[hc]) + " (%s)" % gp(hc) if hc else "none within budget", cell(T[orc]) + " (%s)" % gp(orc)))
    L.append("")
open(a[1], "w").write("\n".join(L) + "\n"); print("\n".join(L))
