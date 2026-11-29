#!/usr/bin/env python3
"""Two receivers, one stream type at a time: receiver 1 = this host's stream (the maps of a real_fuse.py run of the
recording), receiver 2 = the same stream of a second receiver (its maps from real_fuse.py --maps-only on its host, copied
here), each with its own geometry, ground truth and line-of-sight map; then the paper tracker and the score.

  python3 two_rx.py --config configs/<recording>.json --base NAME --rx2-session S.json --rx2-caps DIR --rx2-name NAME2
         [--name OUT] [--streams trs,dmrs] [--set key=value ...]
NAME: the real_fuse.py run on this host (its cap_NAME_<stream> and truth_lidar.csv in the recording's data folder);
S.json: the session with "lidar" = the second receiver's pose; DIR/cap_NAME2_<stream>: its maps.
Results: real_<OUT>_<stream> runs, appended to the recording's results.jsonl."""
import argparse, json, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import cfg as C, importer, real_fuse

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--config", required=True); ap.add_argument("--base", required=True); ap.add_argument("--rx2-session", required=True)
ap.add_argument("--rx2-caps", required=True); ap.add_argument("--rx2-name", required=True); ap.add_argument("--name", default="2rx")
ap.add_argument("--streams", default="trs,dmrs"); ap.add_argument("--set", nargs="+", action="extend", default=[])
ap.add_argument("--four", action="store_true", help="central fusion of all four streams in one run: 1 this host TRS, 2 its DM-RS, 3 receiver 2 TRS, 4 its DM-RS")
a = ap.parse_args(); c = C.load(a.config, a.set); D = C.recording_dir(c)
geo = C.geometry(c); c2 = C.load(a.config, a.set + ['recording.session="%s"' % a.rx2_session]); geo2 = C.geometry(c2)
truth = c["recording"]["truth"] or os.path.join(D, "truth_lidar.csv")
if a.four:
    name = a.name + "_4s"; caps = [(os.path.join(D, "cap_%s_%s" % (a.base, s)), geo) for s in ("trs", "dmrs")] + \
        [(os.path.join(a.rx2_caps, "cap_%s_%s" % (a.rx2_name, s)), geo2) for s in ("trs", "dmrs")]
    res = dict(name=name, kind="four_streams", time=time.strftime("%Y-%m-%d %H:%M:%S"), config=c, geometry=geo, geometry_rx2=geo2, streams=[q for q, _ in caps])
    try:
        run_dir, seen = importer.run_multi(c, caps, truth, "real_" + name); res["run"] = run_dir; res["los_seen_share"] = seen
        A = dict(c["tracker"], replay_setup="fused"); A["setups"] = ["1", "2", "3", "4", "fused"]
        r = subprocess.run([c["paths"]["python"], os.path.join(HERE, "score.py"), run_dir, json.dumps(A)], capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError("scoring failed:\n" + r.stderr[-1500:])
        res["scores"] = json.loads(r.stdout.strip().splitlines()[-1])
    except Exception as e:
        res["FAILED"] = str(e)[-1500:]
    with open(os.path.join(D, "results.jsonl"), "a") as f:
        f.write(json.dumps(res) + "\n")
    print(res.get("FAILED") or real_fuse.summary(res).replace("  replay: None", "  (1 %s TRS, 2 %s DM-RS, 3 %s TRS, 4 %s DM-RS)" % (os.uname()[1], os.uname()[1], a.rx2_name, a.rx2_name)))
    sys.exit(0)
for s in a.streams.split(","):
    name = "%s_%s" % (a.name, s)
    res = dict(name=name, kind="two_rx", stream=s, time=time.strftime("%Y-%m-%d %H:%M:%S"), config=c, geometry=geo, geometry_rx2=geo2,
               base=a.base, rx2_caps=os.path.join(a.rx2_caps, "cap_%s_%s" % (a.rx2_name, s)))
    try:
        run_dir, seen = importer.run(c, geo, os.path.join(D, "cap_%s_%s" % (a.base, s)), res["rx2_caps"], truth, "real_" + name, geo2=geo2)
        res["run"] = run_dir; res["los_seen_share"] = seen
        r = subprocess.run([c["paths"]["python"], os.path.join(HERE, "score.py"), run_dir, json.dumps(dict(c["tracker"], replay_setup=c["replay"]["setup"]))],
                           capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError("scoring failed:\n" + r.stderr[-1500:])
        res["scores"] = json.loads(r.stdout.strip().splitlines()[-1])
    except Exception as e:
        res["FAILED"] = str(e)[-1500:]
    with open(os.path.join(D, "results.jsonl"), "a") as f:
        f.write(json.dumps(res) + "\n")
    print(res.get("FAILED") or real_fuse.summary(res).replace("  replay: None", "  (receiver 1 = %s, receiver 2 = %s, stream %s)" % (os.uname()[1], a.rx2_name, s)))
