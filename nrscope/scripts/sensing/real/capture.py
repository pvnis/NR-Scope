"""Captures and ground truth for the import:
- capture: every chunk's maps of a sensing folder in time order (map2d.csv) with their UTC end times
  (map2d.csv.time.csv): t_rec + iq_offset_s + k * 2.5 s + ((slot - a0_k) mod 20480) * 0.5 ms, a0_k from the
  recording's occupancy grid (grid/b<k>.json);
- truth: the lidar movers (movers.json) as a CSV unix_s,id,lat,lon,cls (lidar frame -> east/north by the heading); labels.json applied; only the lidar front half (azimuth within +-90 deg).

  python3 capture.py [--config ...] maps SENSE_DIR OUT_DIR      python3 capture.py [--config ...] truth OUT.csv"""
import argparse, datetime, glob, json, os, re, shutil, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cfg as C


def t_rec(cfg):
    return datetime.datetime.strptime(cfg["recording"]["t_rec"], "%Y-%m-%d %H:%M:%S.%f").replace(tzinfo=datetime.timezone.utc).timestamp()


def maps(cfg, sense_dir, out):
    rec = cfg["recording"]; t0 = t_rec(cfg) + rec["iq_offset_s"]; rows, head = [], None
    for f in glob.glob(os.path.join(sense_dir, "b*.map2d.csv")):
        k = int(re.match(r"b(\d+)", os.path.basename(f)).group(1)); a0 = json.load(open(os.path.join(rec["lidar"], "grid", "b%d.json" % k)))["a0"]
        for line in open(f):
            if line.startswith("#"):
                head = head or line; continue
            c = line.split(",", 2); a = int(c[0]) * 20 + int(c[1])
            rows.append((t0 + k * 2.5 + ((a - a0) % 20480) * 5e-4, line))
    rows.sort(); shutil.rmtree(out, ignore_errors=True); os.makedirs(out)
    with open(os.path.join(out, "map2d.csv"), "w") as f:
        f.write(head or "")
        for _, l in rows:
            f.write(l)
    with open(os.path.join(out, "map2d.csv.time.csv"), "w") as f:
        f.write("unix_s\n")
        for t, _ in rows:
            f.write("%.4f\n" % t)
    y = os.path.join(sense_dir, "sensing.yaml")
    if os.path.exists(y):
        shutil.copy(y, os.path.join(out, "nrscope_config.yaml"))
    return len(rows)


def truth(cfg, out):
    rec = cfg["recording"]; L = json.load(open(rec["session"]))["lidar"]
    KY = 6378137 * np.pi / 180; KX = KY * np.cos(np.radians(L["lat"])); h = np.radians(L["heading"]); n_ = 0
    with open(out, "w") as f:
        f.write("unix_s,id,lat,lon,cls\n")
        # the user's labels (Real tab, labels.json): tracks labelled ignore are left out, a label's class replaces the
        # movers' one, and tracks with the same name (a trailing number or "(n)" stripped: "GIO", "GIO 2") are one target
        lab = os.path.join(rec["lidar"], "labels.json"); lab = json.load(open(lab)).get("tracks", {}) if os.path.exists(lab) else {}
        base = lambda nm: re.sub(r"[\s(]*\d+\)?\s*$", "", nm.strip()).lower()
        # a name with "+" ("gio + raph"): people walking together, one lidar track -> it belongs to each of them
        persons_of = {}
        for k, v in lab.items():
            if v.get("cls") != "ignore" and v.get("name", "").strip():
                persons_of[int(k)] = sorted({base(q) for q in re.split(r"\+", v["name"]) if q.strip()})
        own, alln = {}, {}
        for k, ps in persons_of.items():
            for q in ps:
                alln.setdefault(q, []).append(k)
                if len(ps) == 1: own.setdefault(q, []).append(k)
        tid_of, used = {}, set()
        nxt = max([int(k) for k in lab] + [0]) + 1
        for q in sorted(alln):   # each person: the smallest id among their own tracks (unique), else a new id
            c = min(own.get(q, []), default=None)
            if c is None or c in used:
                c = nxt; nxt += 1
            tid_of[q] = c; used.add(c)
        tgt = {}   # target id -> [class, [(t, x, y) in the lidar frame]]
        for tr in json.load(open(os.path.join(rec["lidar"], "movers.json")))["tracks"]:
            lv = lab.get(str(tr["id"]), {})
            if lv.get("cls") == "ignore":
                continue
            cls = lv.get("cls") or tr.get("cls") or "person"
            for tid in ([tid_of[q] for q in persons_of[tr["id"]]] if tr["id"] in persons_of else [tr["id"]]):
                tgt.setdefault(tid, [cls, []])[1].extend((float(t), float(x), float(y)) for t, x, y in tr["path"])
        # gaps between the pieces of one labelled target (lidar lost it, e.g. far away): straight-line positions every
        # 0.1 s, for gaps up to recording.truth_interp_s seconds at a walking speed <= truth_interp_vmax (0: off)
        gmax, n_fill = float(rec.get("truth_interp_s", 0) or 0), 0
        vmax_of = lambda cls: float(rec.get("truth_interp_vmax_car", 15.0)) if cls in ("car", "bus", "truck", "vehicle") else float(rec.get("truth_interp_vmax", 3.0))
        for tid, (cls, P) in sorted(tgt.items()):
            P.sort(); out = []; vmax = vmax_of(cls)
            for i, (t, x, y) in enumerate(P):
                out.append((t, x, y))
                if gmax > 0 and i + 1 < len(P):
                    t2, x2, y2 = P[i + 1]; dt = t2 - t
                    if 0.5 < dt <= gmax and np.hypot(x2 - x, y2 - y) / dt <= vmax:
                        for tt in np.arange(t + 0.1, t2 - 0.05, 0.1):
                            w = (tt - t) / dt; out.append((tt, x + w * (x2 - x), y + w * (y2 - y))); n_fill += 1
            for t, x, y in out:
                if y < 0:   # only the lidar's front half (azimuth 0 = +y, within +-90 deg): points behind it are not truth
                    continue
                e, n = x * np.cos(h) + y * np.sin(h), -x * np.sin(h) + y * np.cos(h)
                f.write("%.3f,%d,%.8f,%.8f,%s\n" % (t, tid, L["lat"] + n / KY, L["lon"] + e / KX, cls)); n_ += 1
        if gmax > 0:
            print("truth: %d positions interpolated in gaps <= %g s (people <= %g m/s, vehicles <= %g m/s)" % (n_fill, gmax, vmax_of("person"), vmax_of("car")))
    return n_


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("what", choices=["maps", "truth"]); ap.add_argument("paths", nargs="+")
    ap.add_argument("--config"); ap.add_argument("--set", nargs="+", action="extend", default=[]); a = ap.parse_args(); c = C.load(a.config, a.set)
    if a.what == "maps":
        print("%d maps -> %s" % (maps(c, a.paths[0], a.paths[1]), a.paths[1]))
    else:
        print("%d truth rows -> %s" % (truth(c, a.paths[0]), a.paths[0]))
