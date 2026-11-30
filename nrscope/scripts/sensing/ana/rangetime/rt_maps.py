#!/usr/bin/env python3
"""Range-time view from the sensing's own range-Doppler maps (cap_*/map2d.csv, what the detector works on): per map, the strongest MOVING
Doppler (|v| >= vmin, v = f lambda / 2) in each range bin, in dB above the map's median power; time from map2d.csv.time.csv.
The map's range axis is n_bins x m_per_bin (50 x 2.44 m ~ 122 m excess range: a compile-time size of NR-Scope's sensing).
  python3 rt_maps.py <out.npz> <name>=<cap dir> [<name>=<cap dir> ...] [--vmin 0.3]"""
import os, sys
import numpy as np
LAM = 299792458.0 / 3.75e9
args = sys.argv[1:]; vmin = float(args[args.index("--vmin") + 1]) if "--vmin" in args else 0.3
if "--vmin" in args:
    i = args.index("--vmin"); args = args[:i] + args[i + 2:]
out, specs = args[0], args[1:]; res = {}
for spec in specs:
    nm, cap = spec.split("=", 1); f = os.path.join(cap, "map2d.csv")
    hdr = [h.strip() for h in open(f).readline().lstrip("# ").split(",")]; ix = {k: i for i, k in enumerate(hdr)}
    times = [float(x) for x in open(f + ".time.csv").read().split()[1:]]
    T, IMG = [], []
    rows = [l for l in open(f) if l.strip() and not l.startswith("#")]
    for row, t in zip(rows, times):
        v = row.split(","); nb, nf = int(v[ix["n_bins"]]), int(v[ix["n_freq"]]); fmax = float(v[ix["f_max_hz"]]); mpb = float(v[ix["m_per_bin"]])
        p0 = ix["power[n_bins*n_freq]"]; P = np.array(v[p0:p0 + nb * nf], float).reshape(nb, nf)   # bin-major
        sp = np.linspace(-fmax, fmax, nf) * LAM / 2; mv = np.abs(sp) >= vmin
        med = np.median(P[:, mv]); IMG.append(10 * np.log10(P[:, mv].max(1) / med + 1e-12)); T.append(t)
    res["t_" + nm] = np.array(T); res["img_" + nm] = np.array(IMG, np.float32); res["range_m"] = np.arange(nb) * mpb
    print(nm, len(T), "maps, bins", nb, "x", nf, "m/bin %.3f" % mpb, "f_max %.0f Hz" % fmax)
np.savez_compressed(out, **res); print("wrote", out)
