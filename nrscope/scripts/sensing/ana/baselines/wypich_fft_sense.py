#!/home/sens/GIOVANNI/.venv/bin/python
"""Drop-in replacement of sensing_offline for the Wypich et al. baseline (CFR/CIR-based OFDM radar, Sensors 2026 / IEEE TRS 2025):
  wypich_fft_sense.py SENSING.yaml ESTIMATES.bin --dump OUT.map2d.csv
on the so_light channel estimates (est_read.py) of one chunk, per map window:
  1) CFR at the pilots, linearly interpolated over the missing subcarriers (per symbol and chain), each symbol synchronised on
     the direct path (one common phase per symbol, from the direct-path tap of chain 0: what a passive receiver's per-burst sync does),
  2) linearly interpolated in time onto a uniform grid of DT_S (one value per slot), across the gaps between pilot bursts,
  3) IFFT over subcarriers -> CIR; range bins from the direct path (strongest mean bin), N_BINS kept,
  4) zero-Doppler removal (mean over slow time per range bin and chain),
  5) Hann-windowed FFT over slow time -> range-velocity map, power summed over the chains,
  6) 2D cell-averaging CFAR (PFA), local maxima, V_NOTCH <= |v| <= max_speed (zero-Doppler notch), at most MAX_DET per map,
  7) angle of each detection: NR-Scope beam scan (nr_ue_aoa.c: ULA d = 0.5 lambda, sensing.aoa_cal_deg removed, 181-point grid).
Modes (env WYP_MODE):
  2026 (default): the steps above = Wypich et al., Sensors 2026 (2D linear interpolation of the non-uniform samples, then the
        range-velocity FFTs); clutter removal as their ECA+, i.e. the slow-Doppler band |v| < V_NOTCH removed (their band is
        +-3.14 m/s, set for a highway; here 0.5 m/s, else the slow car itself is removed), CA-CFAR training [4 6], guard [2 8],
        PFA 1e-3 (their Table 4).
  2025: Wypich et al., IEEE TRS 2025: no time interpolation, the Doppler transform evaluated over the pilot symbols' own times
        (RVM = FT of h(l, n_p) over the pilot times n_p), the CIR from the pilot subcarriers only; same CFAR.
Direct-path sync (step 1): from the TRS symbols only when the estimate also holds other symbols (env WYP_TRS_EST = the TRS-only
estimate folder of the same chunks: the phase at the TRS symbols, interpolated in time to every symbol), so that the precoder phase of
DM-RS symbols is not touched; otherwise from every symbol.
Written in the NR-Scope map2d format (markers = the CFAR detections, verdict 0; aoa = the same cells with their angle), so the real
chain (capture.maps, importer, tracker) runs unchanged. Window length from sensing.target_dv (lambda / (2 dv)), hop = window."""
import re, sys, os
import numpy as np
sys.path.insert(0, os.path.expanduser("~/GIOVANNI/NR-Scope/nrscope/scripts/sensing/real")); import est_read as E
C0, FS, FC, NFFT = 299792458.0, 122.88e6, 3.75e9, 4096
LAM = C0 / FC; DT_S = 5e-4; N_BINS = 50; N_DOP = 256; PFA = 1e-3; GUARD = (2, 8); TRAIN = (4, 6); MAX_DET = 10; V_NOTCH = 0.5
MODE = os.environ.get("WYP_MODE", "2026")
y, est, out = sys.argv[1], sys.argv[2], sys.argv[sys.argv.index("--dump") + 1]
Y = open(y).read()
dv = float(re.search(r"^\s*target_dv:\s*([0-9.eE+-]+)", Y, re.M).group(1))
cal = np.radians([float(x) for x in re.search(r"^\s*aoa_cal_deg:\s*\[([^\]]*)\]", Y, re.M).group(1).split(",")])
mv = re.search(r"^\s*max_speed:\s*([0-9.]+)", Y, re.M); vmax = float(mv.group(1)) if mv else 10.0
TW = LAM / (2 * dv)
d = E.read(est); nsc = d["nsc"]; T, X = [], []
for a in sorted(d["slots"]):
    for l in sorted(d["slots"][a]):
        T.append(a * 5e-4 + l / 28e3); X.append(d["slots"][a][l])
T = np.array(T); X = np.array(X)
TRS_T = None
if os.environ.get("WYP_TRS_EST"):   # times of the TRS symbols of this chunk (sync from them only)
    dt_ = E.read(os.path.join(os.environ["WYP_TRS_EST"], os.path.basename(est)))
    TRS_T = np.array(sorted(a * 5e-4 + l / 28e3 for a in dt_["slots"] for l in dt_["slots"][a]))
nch = X.shape[1]; sc = np.arange(nsc); k0 = -nsc // 2
SIN = np.linspace(-1, 1, 181); STEER = np.exp(-2j * np.pi * 0.5 * np.arange(nch)[None, :] * SIN[:, None])
def fint(x):
    v = ~np.isnan(x)
    if v.sum() < 2: return None
    return np.interp(sc, sc[v], x[v].real) + 1j * np.interp(sc, sc[v], x[v].imag)
def cfar(P):
    gr, gd = GUARD; tr, td = TRAIN; nb, nf = P.shape
    Ntr = (2 * (gr + tr) + 1) * (2 * (gd + td) + 1) - (2 * gr + 1) * (2 * gd + 1); alpha = Ntr * (PFA ** (-1.0 / Ntr) - 1)
    # sums over the training + guard windows via 2D cumulative sums (range: clipped; Doppler: circular)
    Pp = np.concatenate([P[:, -(gd + td):], P, P[:, :gd + td]], axis=1)
    def boxsum(A, hr, hd):
        Q = np.pad(A, ((hr, hr), (0, 0))); cs = np.cumsum(np.cumsum(np.pad(Q, ((1, 0), (1, 0))), 0), 1)
        nb_, nf_ = A.shape[0], A.shape[1] - 2 * (gd + td)
        r = np.arange(nb_)[:, None]; c = np.arange(nf_)[None, :] + (gd + td)
        return cs[r + 2 * hr + 1, c + hd + 1] - cs[r, c + hd + 1] - cs[r + 2 * hr + 1, c - hd] + cs[r, c - hd]
    tot = boxsum(Pp, gr + tr, gd + td); grd = boxsum(Pp, gr, gd)
    noise = (tot - grd) / Ntr
    from scipy.ndimage import maximum_filter
    loc = P >= maximum_filter(P, size=(3, 5), mode=("nearest", "wrap"))
    ii, jj = np.where((P > alpha * noise) & loc)
    det = sorted(((P[i, j] / noise[i, j], i, j, noise[i, j]) for i, j in zip(ii, jj)), reverse=True)
    return det
lines = []; mpb = C0 / FS; fmax = 1 / (2 * DT_S); vax = np.linspace(-fmax, fmax, N_DOP, endpoint=False) * LAM / 2
w = T.min()
while w + TW <= T.max() + 1e-9:
    m = (T >= w) & (T < w + TW)
    if m.sum() >= 4:
        Ti, Xi = T[m], X[m]; H = np.zeros((len(Ti), nch, nsc), complex); keep = np.ones(len(Ti), bool)
        for i in range(len(Ti)):
            for c in range(nch):
                h = fint(Xi[i, c])
                if h is None: keep[i] = False; break
                H[i, c] = h
        Ti, Xi, H = Ti[keep], Xi[keep], H[keep]   # a symbol with too few measured subcarriers on some chain is dropped
        if len(Ti) >= 4:
            F1 = np.zeros((len(Ti), NFFT), complex); F1[:, (sc + k0) % NFFT] = H[:, 0]; c1 = np.fft.ifft(F1, axis=1)
            l1 = int(np.argmax(np.mean(np.abs(c1[:, :NFFT // 8]) ** 2, axis=0))); ph = c1[:, l1] / np.abs(c1[:, l1])
            if TRS_T is not None:   # phase from the TRS symbols only, interpolated (unwrapped) to every symbol of the window
                it = np.array([np.min(np.abs(TRS_T - x)) < 1e-5 for x in Ti])
                if it.sum() >= 2:
                    a_ = np.unwrap(np.angle(ph[it])); ph = np.exp(1j * np.interp(Ti, Ti[it], a_))
            H = H * np.conj(ph)[:, None, None]                                 # per-symbol direct-path phase sync
            if MODE == "2025":   # no interpolation: CIR from the measured subcarriers, Doppler DFT over the pilot times
                Hm = np.where(np.isnan(Xi), 0, Xi) * np.conj(ph)[:, None, None]
                F = np.zeros((len(Ti), nch, NFFT), complex); F[:, :, (sc + k0) % NFFT] = Hm
                cir = np.fft.ifft(F, axis=2)
                los = int(np.argmax(np.mean(np.abs(cir[:, :, :NFFT // 8]) ** 2, axis=(0, 1))))
                R = np.roll(cir, -los, axis=2)[:, :, :N_BINS]; R = R - R.mean(axis=0, keepdims=True)
                fax = np.linspace(-1 / (2 * DT_S), 1 / (2 * DT_S), N_DOP, endpoint=False)
                Wd = np.exp(-2j * np.pi * np.outer(fax, Ti - Ti[0])) * np.hanning(len(Ti))[None, :]
                S = np.einsum("fi,iam->fam", Wd, R)
                P = (np.abs(S) ** 2).sum(axis=1).T
                tg = Ti
            if MODE != "2025":
              tg = np.arange(w, w + TW, DT_S)
              j1 = np.clip(np.searchsorted(Ti, tg), 1, len(Ti) - 1); j0 = j1 - 1
              f = np.clip((tg - Ti[j0]) / (Ti[j1] - Ti[j0]), 0, 1)[:, None, None]
              G = H[j0] * (1 - f) + H[j1] * f                                   # linear interpolation in time
              F = np.zeros((len(tg), nch, NFFT), complex); F[:, :, (sc + k0) % NFFT] = G
              cir = np.fft.ifft(F, axis=2)
              los = int(np.argmax(np.mean(np.abs(cir[:, :, :NFFT // 8]) ** 2, axis=(0, 1))))
              R = np.roll(cir, -los, axis=2)[:, :, :N_BINS]
              R = R - R.mean(axis=0, keepdims=True)
              S = np.fft.fftshift(np.fft.fft(R * np.hanning(len(tg))[:, None, None], n=N_DOP, axis=0), axes=0)
              P = (np.abs(S) ** 2).sum(axis=1).T
            dets = [q for q in cfar(P) if V_NOTCH <= abs(vax[q[2]]) <= vmax and q[1] > 0][:MAX_DET]
            mk, ao = [], []
            for snr, i, j, noise in dets:
                x = S[j, :, i] * np.exp(-1j * cal[:nch]); p = np.abs(STEER @ x) ** 2; g = int(np.argmax(p))
                mk += [i * mpb, vax[j], 10 * np.log10(snr), 0]
                ao += [i * mpb, vax[j], np.degrees(np.arcsin(SIN[g])), 10 * np.log10(snr), 10 * np.log10(p[g] / p.mean())]
            a_end = int(round((w + TW) / 5e-4)); nref = float(np.median(P)); pw = 10 * np.log10(P / nref + 1e-12)
            meta = [(a_end // 20) % 1024, a_end % 20, -1, 1, 0, 2, 0, int(m.sum()), "%.9f" % TW, "%.6f" % mpb, "%.6f" % fmax, int(FC), N_BINS, N_DOP,
                    len(dets), len(dets), "0.0000", 1632, 1632, 1, "%.6f" % nref]
            lines.append(",".join(str(v) for v in meta) + "," + ",".join("%.2f" % v for v in pw.ravel()) + ("," if mk else "") + ",".join("%.4f" % v for v in mk + ao))
    w += TW
with open(out, "w") as fo:
    fo.write("# frame,slot,aarx,ports,layer,k_step,k_offset,n_snapshots,t_span_s,m_per_bin,f_max_hz,carrier_hz,n_bins,n_freq,n_marker,n_aoa,bin_los,n_pilots_min,n_pilots_max,n_positions,noise_ref,power[n_bins*n_freq],marker[n_marker*4: range_m,speed_ms,snr_dB,verdict],aoa[n_aoa*5: range_m,speed_ms,angle_deg,power_dB,quality_dB]\n")
    fo.write("\n".join(lines) + ("\n" if lines else ""))
print("maps", len(lines))
