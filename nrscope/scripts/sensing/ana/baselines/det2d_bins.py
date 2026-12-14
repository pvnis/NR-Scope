"""Per-receiver 2D detection rate of a scored real run, comparable across methods with one or several streams per receiver:
  det2d_bins.py RUN_NAME RX_STREAMS_JSON [CONFIG WINDOW_JSON]   e.g.  t29_car_tab_main_both_fused  "{\"rx1\": [1, 2], \"rx2\": [3, 4]}"
The scored windows are cut into BIN_S intervals; an interval counts when the car is in view of that receiver (a map of it has the car in
view) and is detected when any map of that receiver (any of its streams) in the interval has a located detection (2D, its own geometry)
within HIT_M of the car. Runs through score.main (its UTC map timing and truth window), one process per run. Prints one JSON line."""
import sys, os, json, numpy as np
S = os.path.expanduser("~/GIOVANNI/NR-Scope/nrscope/scripts/sensing"); REAL = os.path.join(S, "real")
sys.path.insert(0, REAL); os.chdir(REAL); import cfg as C
name, rxs = sys.argv[1], json.loads(sys.argv[2])
cf = sys.argv[3] if len(sys.argv) > 3 else "configs/lidar_2rx_walk2_car_tab.json"
win = json.loads(sys.argv[4]) if len(sys.argv) > 4 else [[1795965935.5, 1795965956.9], [1795965966.0, 1795965989.6]]
BIN_S, HIT_M = 0.2, 3.0
c = C.load(cf, ["tracker.t_window_unix=%s" % json.dumps(win), "recording.truth_interp_s=15"])
os.chdir(os.path.join(S, "tracker")); sys.path[:0] = ["sim", "tracking_baselines", REAL]
import analyze, score
CAP = []; _s = analyze.summary
def wrap(*a, **k):
    out = _s(*a, **k); CAP.append((k.get("rx", 1), out)); return out
analyze.summary = wrap
d = os.path.join(os.path.expanduser("~/isac_data/paper_prec/logs"), name); sp = os.path.join(d, "scores.json"); orig = open(sp).read()
n = max(max(v) for v in rxs.values())
A_ = dict(c["tracker"], replay_setup="none", setups=[str(k) for k in range(1, n + 1)]); A_["params"] = dict(A_["params"], stream_sigma_theta_deg=[6] * n)
score.main(d, A_); open(sp, "w").write(orig)
rows = {rx: out["rows"] for rx, out in CAP if isinstance(out, dict) and "rows" in out and isinstance(rx, int)}
res = dict(run=name)
for rname, streams in rxs.items():
    view, hit = set(), set()
    for k in streams:
        for r in rows.get(k, []):
            tg = [g for g in r.get("targets", []) if g.get("in_view")]
            if not tg or r.get("car") is None: continue
            b = int(r["t"] // BIN_S); view.add(b)
            cx, cy = r["car"]; P = r.get("pos") or []
            if isinstance(P, str): P = json.loads(P)
            if any(np.hypot(p[0] - cx, p[1] - cy) <= HIT_M for p in P): hit.add(b)
    res[rname] = dict(intervals=len(view), detected=len(hit & view), rate=round(len(hit & view) / max(len(view), 1), 3))
print(json.dumps(res))
