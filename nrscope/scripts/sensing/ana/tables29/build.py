#!/usr/bin/env python3
"""Result tables of the two-receiver field runs: every stream combination imported once (importer.run_multi) and scored
with the final tracker (paper EKF) under one rule set.

  python3 build.py SPEC.json OUT.jsonl [--jobs 6]

SPEC: {"runs": [{"tag", "config", "window", "rx2_session", "sets": {SET: {"T8", "D8", "T9", "D9"}}, "set": [extra cfg.load overrides]}]}
with cap paths (a missing key: that stream does not exist; "groups": only those groups). Per set, the receivers rx1 / rx2 / fused of the stream groups
  trs  (T),  dmrs (D),  both (T + D)
Scores per target: track coverage within 3 m and 6 m (fair and strict), detection coverage within 3 m and 6 m (share of
the maps in view whose nearest located detection lies within the radius), false tracks per map (GOSPA false count, 3 m run),
track counts; fused groups also the chance level (truth shifted 12 / 23 / 35 s, 3 m).
Tracker settings per stream type: angle accuracy TRS 6 deg, DM-RS 15 deg; p_d learned online for every stream but the first."""
import concurrent.futures as CF, json, os, subprocess, sys, time
REAL = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "real"); sys.path.insert(0, os.path.abspath(REAL))
import cfg as C, importer

SIG = dict(T=6, D=15)
GROUPS = dict(trs=dict(rx1=["T8"], rx2=["T9"], fused=["T8", "T9"]),
              dmrs=dict(rx1=["D8"], rx2=["D9"], fused=["D8", "D9"]),
              both=dict(rx1=["T8", "D8"], rx2=["T9", "D9"], fused=["T8", "D8", "T9", "D9"]))


def main(spec, out, jobs):
    jobs_imp, jobs_sc = [], []
    for R in json.load(open(spec))["runs"]:
        base = ["tracker.t_window_unix=%s" % json.dumps(R["window"]), "recording.truth_interp_s=15"] + R.get("set", [])
        c = C.load(R["config"], base); D = C.recording_dir(c); truth = c["recording"]["truth"] or os.path.join(D, "truth_lidar.csv")
        g8 = C.geometry(c); g9 = C.geometry(C.load(R["config"], base + ['recording.session="%s"' % R["rx2_session"]]))
        for sname, S in R["sets"].items():
            for grp, rxs in GROUPS.items():
                for rx, keys in rxs.items():
                    if grp not in S.get("groups", GROUPS) or not all(k in S for k in keys):
                        continue
                    name = "t29_%s_%s_%s_%s" % (R["tag"], sname, grp, rx)
                    caps = [(S[k], g8 if k.endswith("8") else g9) for k in keys]
                    P = dict(stream_sigma_theta_deg=[SIG[k[0]] for k in keys])
                    if len(keys) > 1:
                        P["pd_learn_streams"] = list(range(2, len(keys) + 1))
                    meta = dict(tag=R["tag"], set=sname, group=grp, rx=rx, streams=[os.path.basename(p) for p, _ in caps])
                    jobs_imp.append((c, caps, truth, name, meta, P, len(keys)))
    print("%d logdirs to import" % len(jobs_imp), flush=True)

    def imp(j):
        c, caps, truth, name, meta, P, n = j
        try:
            d, _ = importer.run_multi(c, caps, truth, name); return j, d, None
        except Exception as e:
            return j, None, str(e)[-400:]

    def score(c, d, P, n, hit, sh=0):
        A = dict(c["tracker"], replay_setup="none", hit_m=hit, truth_shift_s=sh); A["params"] = dict(A["params"], **P)
        A["setups"] = ["fused" if n > 1 else "1"]
        r = subprocess.run([c["paths"]["python"], os.path.join(REAL, "score.py"), d, json.dumps(A)], capture_output=True, text=True)
        if r.returncode != 0:
            return dict(error=r.stderr[-400:])
        return json.loads(r.stdout.strip().splitlines()[-1])[A["setups"][0]]["position"]

    with CF.ThreadPoolExecutor(jobs) as ex, open(out, "w") as f:
        imported = list(ex.map(imp, jobs_imp))
        def one(x):
            (c, caps, truth, name, meta, P, n), d, err = x
            if err:
                return dict(meta, error="import: " + err)
            p3, p6 = score(c, d, P, n, 3.0), score(c, d, P, n, 6.0)
            if "error" in p3 or "error" in p6:
                return dict(meta, error=p3.get("error") or p6.get("error"))
            tg = []
            for a, b in zip(p3["cars"], p6["cars"]):
                if not a["maps_in_view"]:
                    continue
                tg.append(dict(target=a["car"], maps_in_view=a["maps_in_view"], track_cov_3m=a["fair_coverage"], track_cov_3m_strict=a["coverage"],
                               track_cov_6m=b["fair_coverage"], track_cov_6m_strict=b["coverage"], det_cov_3m=a.get("det_coverage"), det_cov_6m=b.get("det_coverage")))
            res = dict(meta, logdir=d, params=P, targets=tg, false_per_map=p3["false_per_map"], n_tracks=p3["n_tracks"], false_tracks=p3["false_tracks"])
            if meta["rx"] == "fused":
                ch = {}
                for sh in (12, 23, 35):
                    q = score(c, d, P, n, 3.0, sh)
                    for cr in q.get("cars", []):
                        if cr["maps_in_view"]:
                            ch.setdefault(cr["car"], []).append(cr["fair_coverage"])
                res["chance_3m"] = {str(k): v for k, v in ch.items()}
            return res
        for r in ex.map(one, imported):
            f.write(json.dumps(r) + "\n"); f.flush()
            print(time.strftime("%H:%M:%S"), r["tag"], r["set"], r["group"], r["rx"], r.get("error") or " ".join(
                "#%d %.0f/%.0f%%" % (t["target"], 100 * (t["track_cov_3m"] or 0), 100 * (t["track_cov_6m"] or 0)) for t in r["targets"]), flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]; jobs = int(a[a.index("--jobs") + 1]) if "--jobs" in a else 6
    main(a[0], a[1], jobs)
