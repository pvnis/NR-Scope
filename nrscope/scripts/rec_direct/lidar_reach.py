"""lidar_reach.py <session> <lidar_rec> [--reach M]: the movers of a lidar recording (the webapp's method, gui/rec_label.py,
with the session's rx1 lidar levelling), saved as <rec>/movers.json so the Real page shows them at once, and a report of how
far people are tracked: the time with a person track per distance band, each person track's distances and where it ended.
--reach (default env REACH_M or 100 m) replaces the page's 70 m limit, to see where the lidar stops seeing a walker."""
import json, math, os, sys
import numpy as np
G = os.path.expanduser("~/GIOVANNI"); sys.path[:0] = [os.path.join(G, "gui"), os.path.join(G, "sim"), os.path.join(G, "tools")]
args = [a for a in sys.argv[1:] if not a.startswith("--")]; test, rec = args[0], args[1]
REACH = float(sys.argv[sys.argv.index("--reach") + 1]) if "--reach" in sys.argv else float(os.environ.get("REACH_M", 100))
import lidar_truth as LT
import rec_label as RL
LT.R_MAX = REACH; RL.R = REACH; RL.SHAPE = (int(2 * REACH / LT.CELL) + 2,) * 2; RL.ORG = np.array([-REACH - LT.CELL] * 2)
L = json.load(open(os.path.join(G, "real", test, "session.json")))["lidar"]
d = RL._dir(test, rec); key = (test, rec); RL.JOBS[key] = dict(state="running")
RL._run(key, d, float(L.get("rx", 0)), float(L.get("ry", 0)), float(L.get("h", 1.8)))
if RL.JOBS[key].get("state") != "done":
    sys.exit("movers failed: %s" % RL.JOBS[key].get("error"))
M = json.load(open(os.path.join(d, "movers.json"))); T = M["t1"] - M["t0"]
P = [t for t in M["tracks"] if t["cls"] == "person" and t["path"][-1][0] - t["path"][0][0] >= 2.0]
print("\n%s: %.0f s, %d frames, %d tracks (%d people tracked >= 2 s), reach limit %.0f m" % (rec, T, len(M["frames"]), len(M["tracks"]), len(P), REACH))
band = 10.0; nb = int(math.ceil(REACH / band)); secs = np.zeros(nb)
for t in P:
    p = np.array(t["path"]); r = np.hypot(p[:, 1], p[:, 2]); dt = np.diff(p[:, 0], append=p[-1, 0])
    np.add.at(secs, np.minimum((r // band).astype(int), nb - 1), np.minimum(dt, 0.5))
print("\ntime with a person track, by distance from the lidar:")
for b in range(nb):
    if secs[b] > 0 or b * band < 70: print("  %3.0f-%3.0f m  %5.1f s  %s" % (b * band, (b + 1) * band, secs[b], "#" * int(round(secs[b]))))
print("\nperson tracks (>= 2 s): id, start-end time, duration, distance first / min / max / last, median speed")
for t in sorted(P, key=lambda t: t["path"][0][0]):
    p = np.array(t["path"]); r = np.hypot(p[:, 1], p[:, 2])
    print("  %4d  %5.1f-%5.1f s  %5.1f s   %5.1f / %5.1f / %5.1f / %5.1f m   %.1f m/s" % (t["id"], p[0, 0] - M["t0"], p[-1, 0] - M["t0"], p[-1, 0] - p[0, 0], r[0], r.min(), r.max(), r[-1], t["speed"]))
if P:
    print("\nfarthest person tracked: %.1f m; tracks lost at: %s m" % (max(np.hypot(*np.array(t["path"])[:, 1:].T).max() for t in P),
          ", ".join("%.0f" % np.hypot(*t["path"][-1][1:]) for t in sorted(P, key=lambda t: t["path"][0][0]))))
print("\nOn the webapp: Real page, session %s, recording %s (movers already computed; label the walker's tracks there)." % (test, rec))
