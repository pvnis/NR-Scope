#!/usr/bin/env python3
"""False-track breakdown of one scored real run (final tracker, paper EKF): what the false tracks are, where, when, from which stream.

  cd sensing/real && python3 ../ana/falsetracks/ft_analyze.py <config.json> <logdir> <window json> <stream sigmas json> <out.json> [hit_m]

Runs score.py with a replay of the tracker (every map's detections and stream, every confirmed track's state), then:
 per track and map, the track is
   on_target   within hit_m (+ car half length) of a labelled target and the nearest track to it
   duplicate   that close too, but another track is nearer to that target
   near_target within 10 m of a labelled target
   unlabelled  within 5 m of a lidar mover that is NOT a target (labelled ignore, or never labelled), +-0.3 s
   nowhere     none of these; split into in_view / out_of_view (both receivers +-60 deg) and slow (< 0.5 m/s) / moving
 per track: life (maps, s), birth time / place / stream, share of maps per class; FALSE = on target < half its life (as the scorer);
 a false track's TYPE = its most frequent class among duplicate / near_target / unlabelled / nowhere_*.
 per map: confirmed tracks by class. Only maps inside the scored windows.
Lidar movers: movers.json tracks -> east/north by the session heading (as capture.py), then the run frame (geometry_origin)."""
import json, math, os, pickle, subprocess, sys, collections
import numpy as np
REAL = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "real")); sys.path.insert(0, REAL)
import cfg as C
cfgf, d, win, sig, out = sys.argv[1:6]; HIT = float(sys.argv[6]) if len(sys.argv) > 6 else 3.0
win = json.loads(win); win = [win] if not isinstance(win[0], list) else win; sig = json.loads(sig)
c = C.load(cfgf, ["tracker.t_window_unix=%s" % json.dumps(win), "recording.truth_interp_s=15"])
A = dict(c["tracker"], replay_setup="fused" if len(sig) > 1 else "1", hit_m=HIT); A["params"] = dict(A["params"], stream_sigma_theta_deg=sig)
if len(sig) > 1:
    A["params"]["pd_learn_streams"] = list(range(2, len(sig) + 1))
A["setups"] = [A["replay_setup"]]
r = subprocess.run([c["paths"]["python"], "score.py", d, json.dumps(A)], capture_output=True, text=True, cwd=REAL)
if r.returncode:
    sys.exit("score.py failed: " + r.stderr[-500:])
S = json.loads(r.stdout.strip().splitlines()[-1])[A["setups"][0]]["position"]
R = pickle.load(open(os.path.join(d, "replay.pkl"), "rb")); st = json.load(open(os.path.join(d, "settings.json"))); t0 = st["t0_unix"]
W = [(a - t0, b - t0) for a, b in win]
inw = lambda t: any(a <= t <= b for a, b in W)
# truth: labelled targets in the run frame
T = collections.defaultdict(list)
for line in open(os.path.join(d, "ground_truth_cars.csv")).read().splitlines()[1:]:
    f = line.split(",")
    if f[2] != "nan":
        T[int(f[1])].append((float(f[0]), float(f[2]), float(f[3])))
T = {k: np.array(sorted(v)) for k, v in T.items()}
acls = json.load(open(os.path.join(d, "agents.json")))["cls"] if os.path.exists(os.path.join(d, "agents.json")) else []
half = {k: (2.25 if (acls[k - 1] if k - 1 < len(acls) else "car") in ("car", "van", "truck") else 0.0) for k in T}


def truth_at(t):
    o = {}
    for k, v in T.items():
        j = np.searchsorted(v[:, 0], t)
        if 0 < j < len(v) and v[j, 0] - v[j - 1, 0] < 0.6:
            w = (t - v[j - 1, 0]) / (v[j, 0] - v[j - 1, 0]); o[k] = v[j - 1, 1:] + w * (v[j, 1:] - v[j - 1, 1:])
    return o


# every lidar mover that is NOT a target (labelled ignore, or never labelled), in the run frame
rec = c["recording"]; L = json.load(open(rec["session"]))["lidar"]; h = math.radians(L["heading"])
org = json.load(open(os.path.join(d, "geometry_origin.json")))["origin"]; RE = 6378137.0
lp = os.path.join(rec["lidar"], "labels.json")
lab = json.load(open(lp)).get("tracks", {}) if os.path.exists(lp) else {}
tgt_ids = {int(k) for k, v in lab.items() if v.get("cls") != "ignore" and v.get("name", "").strip()}
oe = RE * math.cos(math.radians(org[0])) * math.radians(L["lon"] - org[1]); on = RE * math.radians(L["lat"] - org[0])
U = []
for tr in json.load(open(os.path.join(rec["lidar"], "movers.json")))["tracks"]:
    if tr["id"] in tgt_ids:
        continue
    for t, x, y in tr["path"]:
        if y < 0:
            continue
        U.append((t - t0, x * math.cos(h) + y * math.sin(h) + oe, -x * math.sin(h) + y * math.cos(h) + on))
U = np.array(U) if U else np.zeros((0, 3))
rx = [(np.array(st["rx"][:2]), st["boresight_deg"])] + ([(np.array(st["rx3"][:2]), st["boresight3_deg"])] if "rx3" in st else [])


def in_view(p):
    return any(abs((math.degrees(math.atan2(p[1] - q[1], p[0] - q[0])) - b + 180) % 360 - 180) <= 60 for q, b in rx)


life = collections.defaultdict(lambda: dict(n=0, t=[], cl=collections.Counter(), xy=[], stream=None, v=[]))
per_map = []
for fr, trks in zip(R["frames"], R["out"]):
    t = fr[0]
    if not inw(t):
        continue
    tg = truth_at(t); near_u = U[np.abs(U[:, 0] - t) <= 0.3] if len(U) else U
    D = {k: [math.hypot(q[1] - p[0], q[2] - p[1]) for q in trks] for k, p in tg.items()}
    best = {k: int(np.argmin(v)) for k, v in D.items() if v}
    cnt = collections.Counter()
    for i, q in enumerate(trks):
        tid, x, y, vx, vy = q[:5]; Lt = life[tid]
        if Lt["n"] == 0:
            Lt["stream"] = int(fr[5]); Lt["birth"] = (t, x, y)
        Lt["n"] += 1; Lt["t"].append(t); Lt["xy"].append((round(x, 2), round(y, 2))); Lt["v"].append(math.hypot(vx, vy))
        c_ = None
        for k, v in D.items():
            if v[i] <= HIT + half[k]:
                c_ = "on_target" if best[k] == i else "duplicate"; break
        if c_ is None and any(v[i] <= 10 for v in D.values()):
            c_ = "near_target"
        if c_ is None and len(near_u) and np.min(np.hypot(near_u[:, 1] - x, near_u[:, 2] - y)) <= 5:
            c_ = "unlabelled"
        if c_ is None:
            c_ = "nowhere_%s_%s" % ("in_view" if in_view((x, y)) else "out_of_view", "slow" if math.hypot(vx, vy) < 0.5 else "moving")
        Lt["cl"][c_] += 1; cnt[c_] += 1
    per_map.append(dict(t=t, stream=int(fr[5]), n_tracks=len(trks), **cnt))
tracks = []
for tid, Lt in life.items():
    false = Lt["cl"]["on_target"] < Lt["n"] / 2
    off = {k: v for k, v in Lt["cl"].items() if k != "on_target"}
    typ = max(off, key=off.get) if (false and off) else ("on_target" if not false else "?")
    tracks.append(dict(id=int(tid), false=bool(false), type=typ, maps=Lt["n"], t_first=min(Lt["t"]), t_last=max(Lt["t"]), life_s=max(Lt["t"]) - min(Lt["t"]),
                       birth_stream=Lt["stream"], birth_xy=[round(v, 2) for v in Lt["birth"][1:]], mean_speed=float(np.mean(Lt["v"])), classes=dict(Lt["cl"]), xy=Lt["xy"]))
F = [x for x in tracks if x["false"]]; nm = max(len(per_map), 1)
classes = sorted({k for m in per_map for k in m if k not in ("t", "stream", "n_tracks")})
smry = dict(run=os.path.basename(d.rstrip("/")), setup=A["setups"][0], hit_m=HIT, maps=len(per_map),
            scorer_false_per_map=S.get("false_per_map"), scorer_n_tracks=S.get("n_tracks"), scorer_false_tracks=S.get("false_tracks"),
            n_tracks=len(tracks), n_false=len(F), false_by_type=dict(collections.Counter(x["type"] for x in F)),
            tracks_per_map_by_class={k: round(sum(m.get(k, 0) for m in per_map) / nm, 3) for k in classes},
            false_birth_stream=dict(collections.Counter(x["birth_stream"] for x in F)),
            false_life_s=dict(zip(("p10", "median", "p90"), np.percentile([x["life_s"] for x in F], [10, 50, 90]).round(2).tolist())) if F else None,
            false_life_maps_median=float(np.median([x["maps"] for x in F])) if F else None,
            false_mean_speed_median=float(np.median([x["mean_speed"] for x in F])) if F else None,
            n_unlabelled_lidar_positions=len(U))
json.dump(dict(summary=smry, tracks=tracks, per_map=per_map), open(out, "w"))
print(json.dumps(smry, indent=1))
