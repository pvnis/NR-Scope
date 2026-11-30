#!/usr/bin/env python3
"""Are the false tracks ghosts of a real target? Uses the replay.pkl and the ft_analyze.py output of one run.
For every map where a FALSE track is confirmed (not on target), take the detection of that map that supports it (nearest in
bistatic excess range / speed to the track's own predicted range / speed at that map's receiver) and compare it with every labelled
target's bistatic range / speed at the same receiver:
  angle_ghost   the detection matches a target in range AND speed (<= 2 range bins, <= 2 speed cells), but the track is far from it:
                the target's own echo, placed at a wrong angle
  range_ghost   same speed as a target (<= 2 speed cells) but another range: a delayed copy (multipath via a wall / object)
  speed_alias   same range as a target but another speed (Doppler folding / sidelobe)
  independent   matches no target in range or speed (clutter, noise, another reflector)
  no_detection  no detection within 2 bins / 2 speed cells of the track in that map (the track coasts on its prediction)
  usage: cd sensing/real && python3 ft_ghost.py <logdir> <ft_analyze out.json>"""
import json, math, os, pickle, sys, collections
import numpy as np
REAL = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "real")); sys.path.insert(0, REAL)
sys.path.insert(0, os.path.join(REAL, "..", "tracker", "sim"))
import track as TK
d, fta = sys.argv[1:3]
R = pickle.load(open(os.path.join(d, "replay.pkl"), "rb")); A = json.load(open(fta)); st = json.load(open(os.path.join(d, "settings.json")))
false_ids = {t["id"] for t in A["tracks"] if t["false"]}
T = collections.defaultdict(list)
for line in open(os.path.join(d, "ground_truth_cars.csv")).read().splitlines()[1:]:
    f = line.split(",")
    if f[2] != "nan":
        T[int(f[1])].append((float(f[0]), float(f[2]), float(f[3])))
T = {k: np.array(sorted(v)) for k, v in T.items()}


def state_at(v, t):   # position and velocity of a target at t (linear between truth samples)
    j = np.searchsorted(v[:, 0], t)
    if not (0 < j < len(v)) or v[j, 0] - v[j - 1, 0] > 0.6:
        return None
    w = (t - v[j - 1, 0]) / (v[j, 0] - v[j - 1, 0]); p = v[j - 1, 1:] + w * (v[j, 1:] - v[j - 1, 1:])
    j0, j1 = max(0, j - 5), min(len(v) - 1, j + 5); dt = v[j1, 0] - v[j0, 0]
    vel = (v[j1, 1:] - v[j0, 1:]) / dt if dt > 0 else np.zeros(2)
    return np.array([p[0], p[1], vel[0], vel[1]])


W = [tuple(x) for x in A["summary"].get("windows", [])]
times = {round(m["t"], 6) for m in A["per_map"]}
cnt = collections.Counter(); per_stream = collections.defaultdict(collections.Counter)
true_ids = {t["id"] for t in A["tracks"] if not t["false"]}
sup = collections.defaultdict(lambda: collections.Counter())   # (false|true, own-birth-stream|other) -> maps with / without a supporting detection
birth = {t["id"]: t["birth_stream"] for t in A["tracks"]}
NSTREAM = len({int(fr[5]) for fr in R["frames"]}); ptr = collections.defaultdict(collections.Counter)
for fr, trks in zip(R["frames"], R["out"]):
    t = fr[0]
    if round(t, 6) not in times:
        continue
    dets, rb, sc, geo, stream = fr[1], fr[2], fr[3], fr[4], int(fr[5]); Tg, Rx, Lh, bore = geo
    sc = max(sc, TK.SPEED_FLOOR_MS)
    tgt = [h for h in (TK.bistatic_h(s, Tg, Rx, Lh, bore)[0] for s in (state_at(v, t) for v in T.values()) if s is not None)]
    for q in trks:
        hq = TK.bistatic_h(np.array(q[1:5]), Tg, Rx, Lh, bore)[0]
        near = [m for m in dets if abs(m["e"] - hq[0]) <= 2 * rb and abs(m["v"] - hq[1]) <= 2 * sc]
        kind = "false" if q[0] in false_ids else ("true" if q[0] in true_ids else None)
        if kind:
            sup[(kind, "birth_stream" if birth.get(q[0]) == stream else "other_streams")]["supported" if near else "coasting"] += 1
        if kind:   # per track: support from the OTHER receiver (streams of the receiver that did not create the track)
            rx_of = lambda st_: 1 if (st_ <= 2 if NSTREAM == 4 else st_ == 1) else 2
            if rx_of(stream) != rx_of(birth.get(q[0], stream)):
                ptr[q[0]]["other_rx_maps"] += 1; ptr[q[0]]["other_rx_sup"] += bool(near)
        if q[0] not in false_ids:
            continue
        if not near:
            c = "no_detection"
        else:
            m = min(near, key=lambda m: ((m["e"] - hq[0]) / rb) ** 2 + ((m["v"] - hq[1]) / sc) ** 2)
            re = any(abs(m["e"] - h[0]) <= 2 * rb for h in tgt); sp = any(abs(m["v"] - h[1]) <= 2 * sc for h in tgt)
            both = any(abs(m["e"] - h[0]) <= 2 * rb and abs(m["v"] - h[1]) <= 2 * sc for h in tgt)
            c = "angle_ghost" if both else ("range_ghost" if sp else ("speed_alias" if re else "independent"))
        cnt[c] += 1; per_stream[stream][c] += 1
n = sum(cnt.values())
res = dict(run=os.path.basename(d.rstrip("/")), false_track_maps=n, share={k: round(v / n, 3) for k, v in cnt.most_common()},
           per_stream={s: dict(c) for s, c in sorted(per_stream.items())},
           support={"%s/%s" % k: round(c["supported"] / max(1, sum(c.values())), 3) for k, c in sorted(sup.items())},
           other_rx_rule={})
for thr in (0.1, 0.2, 0.3):   # a rule "keep a track only if the other receiver supports >= thr of its maps": what it removes
    kf = [i for i in false_ids if ptr[i]["other_rx_maps"] and ptr[i]["other_rx_sup"] / ptr[i]["other_rx_maps"] < thr]
    kt = [i for i in true_ids if ptr[i]["other_rx_maps"] and ptr[i]["other_rx_sup"] / ptr[i]["other_rx_maps"] < thr]
    res["other_rx_rule"]["%.1f" % thr] = dict(false_removed=len(kf), false_total=len(false_ids), true_removed=len(kt), true_total=len(true_ids))
print(json.dumps(res))
