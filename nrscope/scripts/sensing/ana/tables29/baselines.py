#!/usr/bin/env python3
"""The 10 baseline trackers (sensing/tracker/tracking_baselines) and ours on the real two-receiver runs, scored by real/score.py
exactly as the 29 Nov tables (same imported logdirs t29_<tag>_<set>_<group>_<rx>, windows, truth, hit radius 3 m).
Every tracker gets the same tuning budget: its default plus the 3 x 3 grid of tune.py (GRIDS) over its two most influential
parameters, ours included. Selection (baselines_table.py): the grid point with the lowest mean GOSPA over the TUNING runs
(held out from the test run), then reported on the test run; the point tuned on the test run itself is the optimistic bound.
P1 (Bauhofer, single sensor) runs on each logdir's first stream only (the TRS of rx1 / rx2, sens8's TRS for fused).
A job longer than TIMEOUT_S (20 min; JIPDA and MHT: SLOW, 10 min) is recorded as DNF.
Ours keeps the tables' per-stream settings (angle accuracy TRS 6 / DM-RS 15 deg, p_d learned for streams 2..N).

  python3 ../ana/tables29/baselines.py SPEC.json OUT.jsonl --tags car_tab,car_notab,car_tab_low [--set main] [--group both] [--jobs 8] [--trackers A,B]
Gunes (P4) pairs exactly two receivers: run it on --group trs / dmrs (one stream per receiver), e.g. --group trs --trackers P4_Gunes2025_plotfusion-GNN
(run from sensing/real; resumes: points already in OUT.jsonl are skipped)"""
import concurrent.futures as CF, itertools, json, os, subprocess, sys, time
REAL = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "real")); sys.path.insert(0, REAL)
TB = os.path.abspath(os.path.join(REAL, "..", "tracker", "tracking_baselines"))
import cfg as C
sys.path.insert(0, TB); sys.path.insert(0, os.path.join(TB, "..", "sim"))
from tune import GRIDS
from trackers import REGISTRY, SINGLE_SENSOR

SIG = dict(T=6, D=15)
TIMEOUT_S = 1200   # per tracker job
SLOW = {"C3_JIPDA-Musicki2004": 600, "C4_MHT-CoxHingorani1996": 600}   # own limit (s): exact joint enumeration (JIPDA) and k-best
# hypotheses (MHT) blow up on dense clutter at low p_d; past it: DNF (1 Dec, user: stop them earlier)
KEYS = dict(trs=dict(rx1=["T8"], rx2=["T9"], fused=["T8", "T9"]), dmrs=dict(rx1=["D8"], rx2=["D9"], fused=["D8", "D9"]),
            both=dict(rx1=["T8", "D8"], rx2=["T9", "D9"], fused=["T8", "D8", "T9", "D9"]))


def main(spec, out, tags, sname, grp, jobs, only=None):
    done = set()
    if os.path.exists(out):
        for l in open(out):
            r = json.loads(l); done.add((r["tag"], r["rx"], r["tracker"], r["point"]))
    todo = []
    for R in json.load(open(spec))["runs"]:
        if R["tag"] not in tags:
            continue
        base = ["tracker.t_window_unix=%s" % json.dumps(R["window"]), "recording.truth_interp_s=15"] + R.get("set", [])
        c = C.load(R["config"], base)
        for rx, keys in KEYS[grp].items():
            d = os.path.join(REAL, "..", "tracker", "logs", "t29_%s_%s_%s_%s" % (R["tag"], sname, grp, rx))
            if not os.path.isdir(d):
                print("missing", d); continue
            for name in [n for n in REGISTRY if not only or n in only]:
                g = GRIDS[name]; pts = [("default", {})] + [("grid%d" % k, dict(zip(g, v))) for k, v in enumerate(itertools.product(*g.values()))]
                for pt, gp in pts:
                    if (R["tag"], rx, name, pt) in done:
                        continue
                    if name == "OURS_full":
                        P = dict(c["tracker"]["params"], stream_sigma_theta_deg=[SIG[k[0]] for k in keys], **gp)
                        if len(keys) > 1:
                            P["pd_learn_streams"] = list(range(2, len(keys) + 1))
                    else:
                        P = gp
                    setup = "1" if (name in SINGLE_SENSOR or len(keys) == 1) else "fused"
                    A = dict(c["tracker"], replay_setup="none", hit_m=3.0, tracker_name=name, params=P, setups=[setup])
                    todo.append((R["tag"], rx, name, pt, gp, d, A, c["paths"]["python"]))
    print("%d jobs" % len(todo), flush=True)

    def one(j):
        tag, rx, name, pt, gp, d, A, py = j; t0 = time.time()
        base = dict(tag=tag, rx=rx, tracker=name, point=pt, grid_params=gp, setup=A["setups"][0])
        try:
            r = subprocess.run([py, os.path.join(REAL, "score.py"), os.path.abspath(d), json.dumps(A)], capture_output=True, text=True, timeout=SLOW.get(name, TIMEOUT_S))
        except subprocess.TimeoutExpired:   # did not finish (as the DNF of the sim comparison): JIPDA joint association explodes on dense clutter
            return dict(base, error="DNF (> %d s)" % SLOW.get(name, TIMEOUT_S), seconds=SLOW.get(name, TIMEOUT_S))
        base["seconds"] = round(time.time() - t0, 1)
        if r.returncode != 0:
            return dict(base, error=r.stderr[-400:])
        p = json.loads(r.stdout.strip().splitlines()[-1])[A["setups"][0]]["position"]
        tg = [dict(target=a["car"], maps_in_view=a["maps_in_view"], track_cov_3m=a["fair_coverage"], track_cov_3m_strict=a["coverage"],
                   trk_err_med_3m=a.get("track_median_m")) for a in p.get("cars", []) if a["maps_in_view"]]
        return dict(base, targets=tg, gospa_m=p.get("gospa_m"), missed_per_map=p.get("missed_per_map"), false_per_map=p.get("false_per_map"),
                    n_tracks=p.get("n_tracks"), false_tracks=p.get("false_tracks"))

    with CF.ThreadPoolExecutor(jobs) as ex, open(out, "a") as f:
        for r in ex.map(one, todo):
            f.write(json.dumps(r) + "\n"); f.flush()
            print(time.strftime("%H:%M:%S"), r["tag"], r["rx"], r["tracker"], r["point"], r.get("error") or "GOSPA %s cov %s FT/map %s (%ss)" % (
                r["gospa_m"], [round(100 * (t["track_cov_3m"] or 0)) for t in r["targets"]], r["false_per_map"], r["seconds"]), flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]; opt = lambda k, d: a[a.index(k) + 1] if k in a else d
    main(a[0], a[1], opt("--tags", "car_tab").split(","), opt("--set", "main"), opt("--group", "both"), int(opt("--jobs", "8")), [n for n in opt("--trackers", "").split(",") if n])
