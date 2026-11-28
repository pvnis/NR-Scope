"""walk1_2rx (28 Nov): Per receiver/stream: share of maps (walker in view, in the walk window) with a detection on the walker's bistatic
range and speed, and the angle error of those detections; plus the same with the truth shifted in time (chance)."""
import csv, json, sys, numpy as np
L = "/home/sens/isac_data/paper_prec/logs/"; W0, W1 = 1795879200, 1795879276
def dets(run, mf):
    unix = [float(q["unix_s"]) for q in csv.DictReader(open(run + "/" + mf + ".time.csv"))]; out = []
    for l, u in zip([l for l in open(run + "/" + mf) if not l.startswith("#")], unix):
        v = l.strip().split(","); nb, nf, nm, na = int(v[12]), int(v[13]), int(v[14]), int(v[15]); t = u - float(v[8]) / 2
        if not W0 <= t <= W1: continue
        off = 21 + nb * nf; A = np.array(v[off + nm * 4: off + nm * 4 + na * 5], float).reshape(-1, 5)
        out.append((t, A))
    return out
def truth(run, gf, t0):
    rows = list(csv.DictReader(open(run + "/" + gf))); los = float([r for r in rows if r["path"] == "0"][0]["bistatic_range_m"])
    w = [r for r in rows if r["via_car"] == "1" and r["car_x"] != "nan"]; lam = 299792458 / 3.75e9
    return (np.array([float(r["t_s"]) for r in w]) + t0, np.array([float(r["bistatic_range_m"]) - los for r in w]),
            np.array([float(r["doppler_hz"]) * lam / 2 for r in w]), np.array([float(r["aoa_deg"]) for r in w]))
def check(run, mf, gf, shift=0.0):
    st = json.load(open(run + "/settings.json")); T, E, S, A = truth(run, gf, float(st["t0_unix"])); n = hit = 0; err = []
    for t, D in dets(run, mf):
        ts = W0 + ((t + shift - W0) % (W1 - W0)); k = np.argmin(abs(T - ts))
        if abs(T[k] - ts) > 0.3 or abs(A[k]) > 60 or abs(S[k]) < 0.3: continue
        n += 1
        if len(D):
            m = (abs(D[:, 0] - E[k]) <= 3) & (abs(abs(D[:, 1]) - abs(S[k])) <= 0.5)
            if m.any(): hit += 1; err.append(np.min(abs((D[m, 2] - A[k] + 180) % 360 - 180)))
    return n, hit, err
for s in ("trs", "dmrs"):
    run = L + "real_w1_2rx_" + s
    for rx, mf, gf in (("sens8", "map2d.csv", "ground_truth.csv"), ("sens9", "map2d_rx2.csv", "ground_truth_rx2.csv")):
        n, hit, err = check(run, mf, gf); ch = [check(run, mf, gf, sh)[1] / max(check(run, mf, gf, sh)[0], 1) for sh in (15, 30, 45)]
        print("%-5s %-4s: walker in view & moving in %3d maps; detected on its range+speed in %3.0f %% (chance %3.0f %%); angle error median %s deg" % (
            rx, s, n, 100 * hit / max(n, 1), 100 * np.mean(ch), "%.0f" % np.median(err) if err else "-"))
