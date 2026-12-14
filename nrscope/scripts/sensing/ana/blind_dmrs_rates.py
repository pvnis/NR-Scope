"""Blind DM-RS detection vs decoded DCIs (reviewer, 4 Dec). Per chunk, one channel:
 recall  = PRBs of decoded grants (DCI = truth) that the blind PCI-scrambled detector also marks (strict C++ map, then gs_all.clean_mask)
 2-symbol check = per-PRB coherence between the first and the additional DM-RS symbol of the same record (same precoder within a slot):
          true DM-RS ~1, data/noise ~random; compared for decoded-grant PRBs, blind PRBs outside any DCI, and unmarked PRBs
 null    = despread values scrambled with random QPSK (= a wrong sequence) through clean_mask with every PRB allowed
usage: blind_dmrs_rates.py <chunks dir> <ch> <out.json>"""
import sys, os, struct, glob, json, csv, numpy as np
def clean_mask(v, m, per, W=5, th=0.8):
    """= gs_all.clean_mask: PRBs of m whose pilots are coherent with their neighbours over W PRBs; < 4 left -> none"""
    n = len(m); mv = np.repeat(m, per); pr = v[1:]*np.conj(v[:-1]); ok = mv[1:] & mv[:-1]; pr = np.where(ok, pr, 0)
    en = np.where(ok, 0.5*(np.abs(v[1:])**2 + np.abs(v[:-1])**2), 0); cs = np.r_[0, np.cumsum(pr)]; ce = np.r_[0, np.cumsum(en)]
    h = W//2; out = np.zeros(n, bool)
    for c in np.flatnonzero(m):
        lo = max(0, (c-h)*per); hi = min(len(pr), (c+h+1)*per-1)
        if hi <= lo: continue
        E = ce[hi]-ce[lo]
        if E > 0 and abs(cs[hi]-cs[lo])/E >= th: out[c] = True
    if out.sum() < 4: out[:] = False
    return out
R, CH, OUT = sys.argv[1], sys.argv[2], sys.argv[3]; N = 272; rng = np.random.default_rng(3)
def parse(path):
    raw = open(path, "rb").read(); i = 0; recs = []
    while i + 12 <= len(raw):
        tag = raw[i:i+4]
        if tag in (b"GSD1", b"GSD2", b"GSD3"):
            if i + 20 > len(raw): break
            sfn, sl, ns, rn, npb, occ, coh = struct.unpack_from("<HBBHHff", raw, i+4); j = i + 20
            per = 4*npb*8 if tag == b"GSD3" else 3*npb*8*(2 if tag == b"GSD2" else 1)
            if j + npb + ns*(1+per) > len(raw): break
            m = np.frombuffer(raw, np.uint8, npb, j).astype(bool); j += npb; syms = []
            for _ in range(ns):
                l = raw[j]; j += 1
                if tag == b"GSD3": v = np.frombuffer(raw, np.complex64, 4*npb, j).reshape(npb, 4)[:, :2].ravel().astype(complex); p = 2
                else: v = np.frombuffer(raw, np.complex64, 3*npb, j).astype(complex); p = 3
                syms.append((l, v)); j += per
            recs.append(dict(t=tag[3]-48, a=(sfn, sl), rn=rn, npb=npb, m=m, coh=coh, syms=syms, per=p)); i = j
        elif tag == b"GSW1": i += 16
        elif tag == b"GSE1": i += 10 + 4*struct.unpack_from("<H", raw, i+8)[0]
        elif tag == b"GSC1": i += 12 + 12*struct.unpack_from("<H", raw, i+10)[0]*8
        else: i += 1
    return recs
def runs(s):
    out = np.zeros(N+1, bool)
    for p in s.split(";"):
        if "-" in p: a, b = map(int, p.split("-")); out[a:b+1] = True
    return out[:N]
def c2(v0, v1, per):   # per-PRB coherence between two symbols
    a = v0[:N*per].reshape(N, per); b = v1[:N*per].reshape(N, per)
    return np.abs(np.sum(a*np.conj(b), 1)) / np.sqrt(np.sum(np.abs(a)**2, 1)*np.sum(np.abs(b)**2, 1) + 1e-30)
S = dict(dec_prb=0, dec_strict=0, dec_clean=0, dec_slots=0, dec_slot_any=0, blind_strict=0, blind_clean=0, blind_clean_in_dec=0,
         null_prb=0, null_kept=0, null_sym=0, null_sym_kept=0, chunks=0)
C2 = {"dec": [], "blind_only": [], "unmarked": []}; RU = {}; MS = dict(edge_prb=0, edge_miss=0, in_prb=0, in_miss=0, p_hit=[], p_miss=[])
for d in sorted(glob.glob(f"{R}/b*/replay_blind_ch{CH}"), key=lambda x: int(x.split("/b")[-1].split("/")[0])):
    S["chunks"] += 1
    G = {}; GU = []
    for r in csv.DictReader(open(f"{d}/golden_sniffer_grants.csv")):
        try: k = (int(r["sfn"]), int(r["slot"])); g = runs(r["prb_runs"]); G.setdefault(k, np.zeros(N, bool)); G[k] |= g; GU.append((k, r["rnti"], g, float(r["dmrs_coherence"])))
        except Exception: pass
    B = {}; B2 = {}; P = {}
    for x in parse(f"{d}/ue_dmrs.bin"):
        if x["rn"] != 0 or x["npb"] < N: continue
        m = x["m"][:N]; v = x["syms"][0][1]
        mc = clean_mask(v[:N*x["per"]], m, x["per"])
        bs, bc = B.get(x["a"], (np.zeros(N, bool), np.zeros(N, bool))); B[x["a"]] = (bs | m, bc | mc)
        pw = np.sum(np.abs(v[:N*x["per"]].reshape(N, x["per"]))**2, 1); P[x["a"]] = np.maximum(P.get(x["a"], 0), pw)
        if len(x["syms"]) > 1: B2.setdefault(x["a"], []).append((mc, c2(x["syms"][0][1], x["syms"][1][1], x["per"])))
        if rng.random() < 0.2:   # null: wrong sequence
            z = v[:N*x["per"]] * np.exp(1j*np.pi/2*rng.integers(0, 4, N*x["per"]))
            mz = clean_mask(z, np.ones(N, bool), x["per"]); S["null_prb"] += N; S["null_kept"] += int(mz.sum()); S["null_sym"] += 1; S["null_sym_kept"] += int(mz.any())
    for k, g in G.items():
        S["dec_slots"] += 1; S["dec_prb"] += int(g.sum())
        bs, bc = B.get(k, (np.zeros(N, bool), np.zeros(N, bool)))
        S["dec_strict"] += int((g & bs).sum()); S["dec_clean"] += int((g & bc).sum()); S["dec_slot_any"] += int((g & bc).any())
    import collections; TAB = collections.Counter(u for _, u, _, _ in GU).most_common(1)[0][0] if GU else ""   # tablet = busiest RNTI of the chunk
    for k, u, g, co in GU:
        bc = B.get(k, (None, np.zeros(N, bool)))[1]; key = "tab" if u == TAB else "other"; key += "_hi" if co >= 0.9 else "_lo"
        RU.setdefault(key, [0, 0, 0]); RU[key][0] += int(g.sum()); RU[key][1] += int((g & bc).sum()); RU[key][2] += 1
    for k, u, g, co in GU:   # where the misses are: grant edge (<= 2 PRBs from a run end) vs inside; power vs the slot median
        bc = B.get(k, (None, np.zeros(N, bool)))[1]; e = g & ~(np.r_[g[2:], 0, 0].astype(bool) & np.r_[0, 0, g[:-2]].astype(bool))
        miss = g & ~bc; MS["edge_prb"] += int(e.sum()); MS["edge_miss"] += int((e & miss).sum()); MS["in_prb"] += int((g & ~e).sum()); MS["in_miss"] += int((~e & miss).sum())
        if k in P:
            pw = P[k]; md = np.median(pw[g]) + 1e-30; r = 10*np.log10(pw/md + 1e-30)
            MS["p_hit"] += list(r[g & bc][::7]); MS["p_miss"] += list(r[miss][::7])
    for k, (bs, bc) in B.items():
        S["blind_strict"] += int(bs.sum()); S["blind_clean"] += int(bc.sum()); S["blind_clean_in_dec"] += int((bc & G.get(k, np.zeros(N, bool))).sum())
    for k, L in B2.items():
        g = G.get(k, np.zeros(N, bool))
        u = B[k][1]
        for mc, c in L:
            C2["dec"] += list(c[mc & g]); C2["blind_only"] += list(c[mc & ~g]); C2["unmarked"] += list(c[~u & ~g])
    print(d.split("/")[-2], {k: S[k] for k in ("dec_prb", "dec_clean", "blind_clean", "blind_clean_in_dec")}, flush=True)
Q = {k: (np.percentile(v, [10, 50, 90]).round(3).tolist() if v else None, len(v), float(np.mean(np.array(v) < 0.5)) if v else None) for k, v in C2.items()}
S["recall_strict"] = S["dec_strict"]/max(1, S["dec_prb"]); S["recall_clean"] = S["dec_clean"]/max(1, S["dec_prb"])
S["blind_share_in_dec"] = S["blind_clean_in_dec"]/max(1, S["blind_clean"]); S["null_pfa_prb"] = S["null_kept"]/max(1, S["null_prb"])
S["c2"] = Q; S["c2_hist"] = {k: np.histogram(v, 20, (0, 1))[0].tolist() for k, v in C2.items()}
S["miss_where"] = dict(edge_miss_rate=MS["edge_miss"]/max(1, MS["edge_prb"]), inside_miss_rate=MS["in_miss"]/max(1, MS["in_prb"]), edge_share_of_prb=MS["edge_prb"]/max(1, MS["edge_prb"]+MS["in_prb"]),
    pow_hit_db=np.percentile(MS["p_hit"], [10, 50, 90]).round(1).tolist(), pow_miss_db=np.percentile(MS["p_miss"], [10, 50, 90]).round(1).tolist()); S["recall_by"] = {k: dict(prb=v[0], hit=v[1], grants=v[2], recall=v[1]/max(1, v[0])) for k, v in RU.items()}; json.dump(S, open(OUT, "w"), indent=1); print(json.dumps(S, indent=1))
