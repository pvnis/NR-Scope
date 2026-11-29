"""Import the two streams' captures as one run of the paper chain: the TRS capture as receiver 1 and the DM-RS capture
as receiver 2 at the same place (sim/import_capture.py, then map2d_rx2 / ground_truth_rx2 / rx2 settings), the origin
saved (geometry_origin.json), and the line-of-sight map (los.py) written into the run as the tracker's cache.

  python3 importer.py [--config ...] TRS_CAPTURE DMRS_CAPTURE TRUTH.csv RUN_NAME"""
import argparse, json, os, shutil, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cfg as C, los



def copy_truth(src_dir, dst, kind, t0_dst):
    """Copy a stream's ground_truth[_cars].csv into the merged run, re-timed to the run's clock: each import writes its truth
    relative to ITS OWN first map (t0_unix), while the merged run times every stream's maps by UTC against the first
    stream's t0_unix. Without this the truth of streams 2..N is shifted by the difference of the first-map times."""
    dt = float(json.load(open(os.path.join(src_dir, "settings.json")))["t0_unix"]) - t0_dst
    with open(os.path.join(src_dir, kind)) as f, open(dst, "w") as g:
        g.write(f.readline())
        for line in f:
            t, rest = line.split(",", 1); g.write("%.6f,%s" % (float(t) + dt, rest))

def run(cfg, geo, cap_trs, cap_dmrs, truth, name, geo2=None):
    """Two captures as the tracker's receivers 1 and 2: the same receiver (geo, its TRS and DM-RS streams), or with geo2
    a second receiver elsewhere (its own position and boresight, ground truth and line-of-sight map pd_grids_rx2.npz)."""
    P = cfg["paths"]; out = os.path.join(P["paper"], "logs", name); tmp = out + "_rx2tmp"
    def args(g):   # one import frame for both: the first receiver's origin
        return ["--origin", "%.8f,%.8f" % geo["origin"], "--gnb", "%.8f,%.8f" % g["gnb"], "--rx", "%.8f,%.8f" % g["rx"],
                "--boresight", "%.3f" % g["boresight"], "--gnb-h", "%g" % g["gnb_h"], "--rx-h", "%g" % g["rx_h"], "--scene", "site:" + cfg["recording"]["site"]]
    for d, cap, G in ((out, cap_trs, args(geo)), (tmp, cap_dmrs, args(geo2 or geo))):
        shutil.rmtree(d, ignore_errors=True)
        r = subprocess.run([P["python"], "sim/import_capture.py", cap, "--truth", truth, *G, "--name", name, "--out", d], cwd=P["paper"], capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError("import_capture failed for %s:\n%s" % (cap, (r.stdout + r.stderr)[-1500:]))
    for a, b in (("map2d.csv", "map2d_rx2.csv"), ("map2d.csv.time.csv", "map2d_rx2.csv.time.csv")):
        shutil.copy(os.path.join(tmp, a), os.path.join(out, b))
    t0_1 = float(json.load(open(os.path.join(out, "settings.json")))["t0_unix"])
    for a, b in (("ground_truth.csv", "ground_truth_rx2.csv"), ("ground_truth_cars.csv", "ground_truth_rx2_cars.csv")):
        copy_truth(tmp, os.path.join(out, b), a, t0_1)
    t = json.load(open(os.path.join(tmp, "settings.json")))
    if geo2:   # the second receiver's line-of-sight map, from its own import folder
        json.dump(dict(origin=list(geo["origin"]), geometry=geo2), open(os.path.join(tmp, "geometry_origin.json"), "w"), indent=1)
        los.write(cfg, tmp); shutil.copy(os.path.join(tmp, "pd_grids.npz"), os.path.join(out, "pd_grids_rx2.npz"))
    shutil.rmtree(tmp)
    s = json.load(open(os.path.join(out, "settings.json"))); s["rx2"] = t["rx"]; s["boresight2_deg"] = t["boresight_deg"]
    json.dump(s, open(os.path.join(out, "settings.json"), "w"), indent=1)
    json.dump(dict(origin=list(geo["origin"]), geometry=geo), open(os.path.join(out, "geometry_origin.json"), "w"), indent=1)
    g = los.write(cfg, out)
    return out, float(g.mean())


def run_multi(cfg, streams, truth, name):
    """N captures as the tracker's streams 1..N (central fusion): streams = [(cap, geo), ...], each with its receiver's
    position and boresight; stream k >= 2 -> map2d_rxk.csv, ground_truth_rxk.csv, pd_grids_rxk.npz (its line of sight),
    settings rxk / boresightk_deg. One import frame: the first stream's origin."""
    P = cfg["paths"]; out = os.path.join(P["paper"], "logs", name); geo0 = streams[0][1]
    def args(g):
        return ["--origin", "%.8f,%.8f" % geo0["origin"], "--gnb", "%.8f,%.8f" % g["gnb"], "--rx", "%.8f,%.8f" % g["rx"],
                "--boresight", "%.3f" % g["boresight"], "--gnb-h", "%g" % g["gnb_h"], "--rx-h", "%g" % g["rx_h"], "--scene", "site:" + cfg["recording"]["site"]]
    S = None
    for k, (cap, g) in enumerate(streams, 1):
        d = out if k == 1 else out + "_s%dtmp" % k; shutil.rmtree(d, ignore_errors=True)
        r = subprocess.run([P["python"], "sim/import_capture.py", cap, "--truth", truth, *args(g), "--name", name, "--out", d], cwd=P["paper"], capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError("import_capture failed for %s:\n%s" % (cap, (r.stdout + r.stderr)[-1500:]))
        json.dump(dict(origin=list(geo0["origin"]), geometry=g), open(os.path.join(d, "geometry_origin.json"), "w"), indent=1)
        g_los = los.write(cfg, d)
        if k == 1:
            S = json.load(open(os.path.join(out, "settings.json"))); seen = float(g_los.mean()); continue
        for a, b in (("map2d.csv", "map2d_rx%d.csv"), ("map2d.csv.time.csv", "map2d_rx%d.csv.time.csv"), ("pd_grids.npz", "pd_grids_rx%d.npz")):
            shutil.copy(os.path.join(d, a), os.path.join(out, b % k))
        for a, b in (("ground_truth.csv", "ground_truth_rx%d.csv"), ("ground_truth_cars.csv", "ground_truth_rx%d_cars.csv")):
            copy_truth(d, os.path.join(out, b % k), a, float(S["t0_unix"]))
        t = json.load(open(os.path.join(d, "settings.json"))); S["rx%d" % k] = t["rx"]; S["boresight%d_deg" % k] = t["boresight_deg"]; shutil.rmtree(d)
    json.dump(S, open(os.path.join(out, "settings.json"), "w"), indent=1)
    json.dump(dict(origin=list(geo0["origin"]), geometry=geo0, streams=[g for _, g in streams]), open(os.path.join(out, "geometry_origin.json"), "w"), indent=1)
    return out, seen


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("cap_trs"); ap.add_argument("cap_dmrs"); ap.add_argument("truth"); ap.add_argument("name")
    ap.add_argument("--config"); ap.add_argument("--set", nargs="+", action="extend", default=[]); a = ap.parse_args(); c = C.load(a.config, a.set)
    out, seen = run(c, C.geometry(c), a.cap_trs, a.cap_dmrs, a.truth, a.name); print("%s (line of sight %.1f %% of the grid)" % (out, 100 * seen))
