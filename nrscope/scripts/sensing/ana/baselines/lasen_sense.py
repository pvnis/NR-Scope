#!/home/sens/GIOVANNI/.venv/bin/python
"""Drop-in replacement of sensing_offline for the LaSen baseline (Yang et al., SenSys'26), sensing part only, then our tracker:
  lasen_sense.py SENSING.yaml ESTIMATES.bin --dump OUT.map2d.csv
Port of sens2 GIOVANNI_prec/tools/precoding_sim/runs/scripts/lasen.py (Sec. 4 of the paper) to the so_light estimates (est_read.py):
  4.1.1 static background suppression: per antenna and subcarrier, the mean of the measured REs over the window is subtracted
  4.1.2 range-Doppler reconstruction: 2D-OMP on the (range, Doppler) grid, atoms on the measured REs only, least squares over
        the selected atoms (shared support, one gain per antenna), stop when the residual ratio improves by less than EPS (or KMAX)
  4.2.2 global 2D-OMP in EVERY window (the paper's best case; its ID score, local search and Kalman filter are its tracking,
        replaced here by our tracker), atoms in the low-speed / short-range sector (|v| < 1 m/s or R < 3 m) excluded.
Optional (env LASEN_SYNC=1): each symbol synchronised on the direct path (one common phase per symbol, from the direct-path tap of
chain 0). Off by default: LaSen is monostatic (one clock), and on precoded DM-RS this per-symbol phase would remove part of the precoder
(part of our anchoring).
Added for 2D tracking only: each selected atom's angle from its per-antenna LS gains, by NR-Scope's beam scan (nr_ue_aoa.c:
ULA d = 0.5 lambda, sensing.aoa_cal_deg removed, 181-point grid). Grid: 2048-point delay transform over the measured positions
(2.44 m), Doppler step 1 / window, |v| <= max_speed. Window from sensing.target_dv (lambda / (2 dv)), back to back."""
import re, sys, os
import numpy as np
sys.path.insert(0, os.path.expanduser("~/GIOVANNI/NR-Scope/nrscope/scripts/sensing/real")); import est_read as E
C0, FC = 299792458.0, 3.75e9; LAM = C0 / FC; NFFT = 2048; NBINS = 50; KMAX = 10; EPS = 1.5e-4
y, est, out = sys.argv[1], sys.argv[2], sys.argv[sys.argv.index("--dump") + 1]
Y_ = open(y).read()
dv = float(re.search(r"^\s*target_dv:\s*([0-9.eE+-]+)", Y_, re.M).group(1))
cal = np.radians([float(x) for x in re.search(r"^\s*aoa_cal_deg:\s*\[([^\]]*)\]", Y_, re.M).group(1).split(",")])
mv = re.search(r"^\s*max_speed:\s*([0-9.]+)", Y_, re.M); VMAX = float(mv.group(1)) if mv else 10.0
TW = LAM / (2 * dv)
d = E.read(est); nsc = d["nsc"]; T, X = [], []
for a in sorted(d["slots"]):
    for l in sorted(d["slots"][a]):
        T.append(a * 5e-4 + l / 28e3); X.append(d["slots"][a][l])
T = np.array(T); X = np.array(X); nant = X.shape[1]
valid_any = ~np.isnan(X).all(axis=(0, 1)); STEP = 2 if not valid_any[1::2].any() else 1
POS = np.arange(0, nsc, STEP); NP = len(POS); MPB = C0 / (NFFT * STEP * 30e3)
VRES = (1.0 / TW) * LAM / 2; NV = int(round(VMAX / VRES)); vgrid = np.arange(-NV, NV + 1) * VRES; fd = vgrid * 2 / LAM
rgrid = np.arange(NBINS) * MPB
excl = (np.abs(vgrid)[None, :] < 1.0) | (rgrid[:, None] < 3.0)
SIN = np.linspace(-1, 1, 181); STEER = np.exp(-2j * np.pi * 0.5 * np.arange(nant)[None, :] * SIN[:, None])
def correlate(R, t):
    Xr = np.fft.ifft(R, NFFT, axis=2)[:, :, :NBINS] * NFFT
    return np.einsum("vi,aim->amv", np.exp(-2j * np.pi * np.outer(fd, t - t[0])), Xr)
def atom(m, n, t, M):
    ph_r = np.exp(-2j * np.pi * np.arange(NP) * m / NFFT); ph_d = np.exp(2j * np.pi * fd[n] * (t - t[0]))
    return (ph_d[:, None] * ph_r[None, :])[M]
lines = []; w = T.min()
while w + TW <= T.max() + 1e-9:
    sel_t = (T >= w) & (T < w + TW)
    if sel_t.sum() >= 4:
        t = T[sel_t]; Xw = X[sel_t][:, :, POS]                          # (n, nant, NP)
        M = ~np.isnan(Xw).any(axis=1)                                  # measured on every antenna
        Yw = np.where(M[:, None, :], np.nan_to_num(Xw), 0).transpose(1, 0, 2)   # (nant, n, NP)
        if os.environ.get("LASEN_SYNC", "0") == "1":
          c1 = np.fft.ifft(Yw[0], NFFT, axis=1); l1 = int(np.argmax(np.mean(np.abs(c1[:, :NFFT // 8]) ** 2, axis=0)))
          ph = c1[:, l1] / np.maximum(np.abs(c1[:, l1]), 1e-30); Yw = Yw * np.conj(ph)[None, :, None]   # per-symbol direct-path sync
        cnt = M.sum(0); mean = np.where(cnt > 0, Yw.sum(1) / np.maximum(cnt, 1), 0)
        Yw = np.where(M[None], Yw - mean[:, None, :], 0)               # 4.1.1 static suppression
        Pw = np.sum(np.abs(correlate(Yw, t)) ** 2, 0); noise = max(float(np.median(Pw)), 1e-30)
        yv = Yw[:, M]; nrm = np.linalg.norm(yv); Rr = yv.copy(); sel = []; prev = 1.0; Phi = None; Z = None
        for it in range(KMAX):                                         # 4.1.2 / 4.2.2 global masked 2D-OMP
            Rf = np.zeros_like(Yw); Rf[:, M] = Rr
            P = np.sum(np.abs(correlate(Rf, t)) ** 2, 0); P[excl] = 0
            for m_, n_ in sel: P[m_, n_] = 0
            m, n = np.unravel_index(int(np.argmax(P)), P.shape)
            a_ = atom(m, n, t, M)[:, None]; Ph = a_ if Phi is None else np.hstack([Phi, a_])
            Zn, *_ = np.linalg.lstsq(Ph, yv.T, rcond=None); Rn = yv - (Ph @ Zn).T
            ratio = np.linalg.norm(Rn) / nrm
            if prev - ratio < EPS: break
            sel.append((m, n)); Phi = Ph; Rr = Rn; prev = ratio; Z = Zn
        mk, ao = [], []
        for k, (m, n) in enumerate(sel):
            snr = 10 * np.log10(max(Pw[m, n], 1e-30) / noise)
            x = Z[k, :] * np.exp(-1j * cal[:nant]); p = np.abs(STEER @ x) ** 2; g = int(np.argmax(p))
            mk += [rgrid[m], vgrid[n], snr, 0]; ao += [rgrid[m], vgrid[n], np.degrees(np.arcsin(SIN[g])), snr, 10 * np.log10(p[g] / p.mean())]
        a_end = int(round((w + TW) / 5e-4)); pw = 10 * np.log10(Pw / noise + 1e-12)
        meta = [(a_end // 20) % 1024, a_end % 20, -1, 1, 0, STEP, 0, int(sel_t.sum()), "%.9f" % TW, "%.6f" % MPB, "%.6f" % fd[-1], int(FC), NBINS, len(vgrid),
                len(sel), len(sel), "0.0000", int(M.sum(1).min()), int(M.sum(1).max()), 1, "%.6f" % noise]
        lines.append(",".join(str(v) for v in meta) + "," + ",".join("%.2f" % v for v in pw.ravel()) + ("," if mk else "") + ",".join("%.4f" % v for v in mk + ao))
    w += TW
with open(out, "w") as fo:
    fo.write("# frame,slot,aarx,ports,layer,k_step,k_offset,n_snapshots,t_span_s,m_per_bin,f_max_hz,carrier_hz,n_bins,n_freq,n_marker,n_aoa,bin_los,n_pilots_min,n_pilots_max,n_positions,noise_ref,power[n_bins*n_freq],marker[n_marker*4: range_m,speed_ms,snr_dB,verdict],aoa[n_aoa*5: range_m,speed_ms,angle_deg,power_dB,quality_dB]\n")
    fo.write("\n".join(lines) + ("\n" if lines else ""))
print("maps", len(lines))
