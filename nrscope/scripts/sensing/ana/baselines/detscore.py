import sys, os, json, numpy as np
S = os.path.expanduser("~/GIOVANNI/NR-Scope/nrscope/scripts/sensing"); REAL = os.path.join(S, "real")
sys.path.insert(0, REAL); os.chdir(REAL); import cfg as C
CF = {"ct": ("configs/lidar_2rx_walk2_car_tab.json", [[1795965935.5, 1795965956.9], [1795965966.0, 1795965989.6]]),
      "lw": ("configs/lidar_2rx_walk3_car_tab_low.json", [[1795969823.2, 1795969847.3], [1795969855.3, 1795969881.2]])}
os.chdir(os.path.join(S, "tracker")); sys.path[:0] = ["sim", "tracking_baselines", REAL]
import analyze, score
CAP = []; _sum = analyze.summary
def wrap(*a, **k):
    out = _sum(*a, **k); CAP.append((k.get("rx", a[6] if len(a) > 6 else 1), out)); return out
analyze.summary = wrap
L = os.path.expanduser("~/isac_data/paper_prec/logs"); RUNS = []
for rn in ("ct", "lw"):
    RUNS += [(rn, 20, "Wypich", "wyp_%s_pair" % rn), (rn, 20, "LaSen", "las_%s_pair" % rn), (rn, 20, "ours", "fft_%s_ref_pair" % rn)]
    for e, ms in ((2, 40), (4, 80)):
        RUNS += [(rn, ms, "Wypich", "wypich_%s_e%d_pair" % (rn, e)), (rn, ms, "LaSen", "lasen_%s_e%d_pair" % (rn, e)), (rn, ms, "ours", "ref_%s_e%d_pair" % (rn, e))]
res = []
ONE = sys.argv[1] if len(sys.argv) > 1 else None
for rn, ms, meth, nm in RUNS:
    if ONE and nm != ONE: continue
    d = os.path.join(L, "real_%s_trs" % nm); cf, win = CF[rn]
    os.chdir(REAL); c = C.load(cf, ["tracker.t_window_unix=%s" % json.dumps(win), "recording.truth_interp_s=15"]); os.chdir(os.path.join(S, "tracker"))
    A_ = dict(c["tracker"], replay_setup="none", setups=["1", "2"]); A_["params"] = dict(A_["params"], stream_sigma_theta_deg=[6, 6])
    sp = os.path.join(d, "scores.json"); orig = open(sp).read(); sc = json.loads(orig)
    if "fused" not in sc: A_["setups"] = ["1", "2", "fused"]   # restore a scores.json that lost its fused entry
    CAP.clear(); score.main(d, A_)
    if "fused" in sc: open(sp, "w").write(orig)                  # keep the stored scores untouched
    else: sc = json.load(open(sp)); print("restored fused", nm, sc["fused"]["position"]["cars"][0]["fair_coverage"], flush=True)
    rec = dict(run=rn, period_ms=ms, method=meth)
    for k in ("1", "2", "fused"):
        cc = sc[k]["position"]["cars"][0]; rec["det2d_" + k] = cc.get("det_coverage"); rec["trk_" + k] = cc.get("fair_coverage")
    for rx, out in CAP:
        if rx not in (1, 2): continue
        if not isinstance(out, dict) or "rows" not in out: continue
        n = hit = 0; err = []; nd = []
        for r in out["rows"]:
            tg = [g for g in r.get("targets", []) if g.get("in_view")]
            if not tg: continue
            g = tg[0]; n += 1; det = r["det"]; nd.append(len(det))
            near = [q for q in det if abs(q[0] - g["excess"]) <= 3.0]
            if near:
                hit += 1; q = min(near, key=lambda q: abs(q[0] - g["excess"])); err.append(abs(q[1] - g["speed"]))
        rec["rx%d" % rx] = dict(maps=n, det1d=round(hit / max(n, 1), 3), ndet=round(float(np.mean(nd)), 1) if nd else 0,
                                verr_med=round(float(np.median(err)), 2) if err else None, verr_p90=round(float(np.percentile(err, 90)), 2) if err else None,
                                v05=round(float(np.mean(np.array(err) <= 0.5)), 3) if err else None)
    res.append(rec); print(json.dumps(rec), flush=True)
open("/tmp/detscore.jsonl", "a").write("".join(json.dumps(r) + "\n" for r in res))
