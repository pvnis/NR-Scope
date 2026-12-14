"""Speed error of the detection on the target, per map, for the speed-error CDF figures (results/evaluation/fig_29nov/make_fig_speed_cdf.py):
  speed_dump.py RUN OUT.csv            RUN = car_tab | car_tab_low | bike1
For every map with the car in view of a receiver: the detection nearest to the true bistatic (excess) range of the car, if within HIT_M, and
its speed error (detection speed - true bistatic speed at that receiver). Pure sensing, no tracker. Runs score.main per logdir in a fresh
process (its UTC map timing and truth window; the stored scores.json is kept). Rows: period_ms, stream, receiver, t_s, speed_err_ms, true_speed_ms.
Streams: trs / dmrs (ours, each stream alone), raw (DM-RS as received, period 0), w25 (Wypich 2025 adapted, TRS), w26 (Wypich 2026 adapted,
TRS + raw DM-RS) -- the last two from their two-receiver runs (real_w25/w26_<tag>_e<k>_pair_trs: setup 1 = rx1, 2 = rx2)."""
import sys, os, json, csv, subprocess
HIT_M = 3.0
L = os.path.expanduser("~/isac_data/paper_prec/logs")
RUNS = {
 "car_tab": dict(cfg="configs/lidar_2rx_walk2_car_tab.json", win=[[1795965935.5, 1795965956.9], [1795965966.0, 1795965989.6]], sets=[],
                 single=[(20, "main"), (40, "r40"), (80, "r80")], prefix="t29_car_tab", raw="t29_car_tab_raw_dmrs", tag="ct"),
 "car_tab_low": dict(cfg="configs/lidar_2rx_walk3_car_tab_low.json", win=[[1795969823.2, 1795969847.3], [1795969855.3, 1795969881.2]], sets=[],
                     single=[(20, "main"), (40, "v40"), (80, "v80")], prefix="t29_car_tab_low", raw=None, tag="lw"),
 "bike1": dict(cfg="configs/lidar_bike1.json", win=[[1796232817.0, 1796232877.0]], sets=["recording.truth_interp_vmax=10", "sensing.aoa_cal_max_spread_deg=16"],
               single=[(20, "20"), (40, "40"), (80, "80")], prefix="bk1s", raw=None, raw_pair="real_raw_bk_pair_dmrs", tag="bk")}
def jobs(run):
    R = RUNS[run]; J = []
    for p, s in R["single"]:
        for st in ("trs", "dmrs"):
            for rx in ("rx1", "rx2"):
                J.append((p, st, "%s_%s_%s_%s" % (R["prefix"], s, st, rx), {"1": rx}))
    if R["raw"]:
        for rx in ("rx1", "rx2"): J.append((0, "raw", "%s_%s" % (R["raw"], rx), {"1": rx}))
    if R.get("raw_pair"):   # raw DM-RS stream as a two-receiver logdir (setup 1 = rx1, 2 = rx2)
        J.append((0, "raw", R["raw_pair"], {"1": "rx1", "2": "rx2"}))
    for pre in ("w25", "w26"):
        for e, p in ((1, 20), (2, 40), (4, 80)):
            J.append((p, pre, "real_%s_%s_e%d_pair_trs" % (pre, R["tag"], e), {"1": "rx1", "2": "rx2"}))
    return J
if len(sys.argv) > 3 and sys.argv[1] == "--one":   # worker: one logdir in this process
    run, ld, setups = sys.argv[2], sys.argv[3], json.loads(sys.argv[4]); R = RUNS[run]
    S = os.path.expanduser("~/GIOVANNI/NR-Scope/nrscope/scripts/sensing"); REAL = os.path.join(S, "real"); sys.path.insert(0, REAL); os.chdir(REAL); import cfg as C
    c = C.load(R["cfg"], ["tracker.t_window_unix=%s" % json.dumps(R["win"]), "recording.truth_interp_s=15"] + R["sets"])
    os.chdir(os.path.join(S, "tracker")); sys.path[:0] = ["sim", "tracking_baselines", REAL]
    import analyze, score
    CAP = []; _s = analyze.summary
    def wrap(*a, **k):
        out = _s(*a, **k); CAP.append((k.get("rx", 1), out)); return out
    analyze.summary = wrap
    d = os.path.join(L, ld); sp = os.path.join(d, "scores.json"); orig = open(sp).read() if os.path.exists(sp) else None
    A_ = dict(c["tracker"], replay_setup="none", setups=sorted(setups)); A_["params"] = dict(A_["params"], stream_sigma_theta_deg=[6] * len(setups))
    score.main(d, A_)
    if orig is not None: open(sp, "w").write(orig)
    for rx, out in CAP:
        if not (isinstance(out, dict) and "rows" in out) or str(rx) not in setups: continue
        for r in out["rows"]:
            tg = [g for g in r.get("targets", []) if g.get("in_view")]
            if not tg: continue
            g = tg[0]; near = [q for q in r["det"] if abs(q[0] - g["excess"]) <= HIT_M]
            if near:
                q = min(near, key=lambda q: abs(q[0] - g["excess"]))
                print("ROW", setups[str(rx)], "%.3f" % r["t"], "%.3f" % (q[1] - g["speed"]), "%.3f" % g["speed"])
    sys.exit(0)
run, outp = sys.argv[1], sys.argv[2]
w = csv.writer(open(outp, "w", newline="")); w.writerow(["period_ms", "stream", "receiver", "t_s", "speed_err_ms", "true_speed_ms"])
for p, st, ld, setups in jobs(run):
    if not os.path.isdir(os.path.join(L, ld)): print("missing", ld, flush=True); continue
    o = subprocess.run([sys.executable, os.path.abspath(__file__), "--one", run, ld, json.dumps(setups)], capture_output=True, text=True)
    n = 0
    for line in o.stdout.splitlines():
        if line.startswith("ROW "):
            _, rx, t, e, v = line.split(); w.writerow([p, st, rx, t, e, v]); n += 1
    print("%-8s %2d ms %-4s %-34s %4d rows" % (run, p, st, ld, n), flush=True)
