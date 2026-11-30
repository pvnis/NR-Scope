#!/usr/bin/env python3
"""SSB-like estimates from existing TRS estimates (so_light NRSEST1 files): keep only the subcarriers of PRBs P0..P1-1 (default the
SSB's PRBs 20-39), exactly what so_light SSB_EMU=1 writes (checked byte-identical on car_tab b10). For recordings whose chunks are gone.
  python3 ssb_cut.py <est_trs dir> <est_ssb dir> [P0:P1]"""
import glob, os, struct, sys
import numpy as np
src, dst = sys.argv[1:3]; p0, p1 = (int(x) for x in (sys.argv[3] if len(sys.argv) > 3 else "20:40").split(":")); os.makedirs(dst, exist_ok=True)
HF, RF = "<8sIIQdIIII", "<IHHBBBBHHIIQ"
for f in sorted(glob.glob(os.path.join(src, "b*.bin"))):
    raw = open(f, "rb").read(); o = struct.calcsize(HF); hdr = raw[:o]; NSC = struct.unpack(HF, hdr)[7]; nb = (NSC + 7) // 8
    keep = np.zeros(NSC, bool); keep[12 * p0:12 * p1] = True
    out = [hdr]
    while o < len(raw):
        rh = raw[o:o + struct.calcsize(RF)]; o += len(rh); mask = struct.unpack(RF, rh)[7]; out.append(rh)
        for l in range(14):
            if not mask & (1 << l):
                continue
            n = struct.unpack("<I", raw[o:o + 4])[0]; o += 4
            bm = np.unpackbits(np.frombuffer(raw[o:o + nb], np.uint8), bitorder="little")[:NSC].astype(bool); o += nb
            vals = np.frombuffer(raw[o:o + 8 * n], np.complex64); o += 8 * n
            sel = keep[bm]; bm2 = bm & keep
            out += [struct.pack("<I", int(bm2.sum())), np.packbits(bm2, bitorder="little").tobytes(), vals[sel].tobytes()]
    open(os.path.join(dst, os.path.basename(f)), "wb").write(b"".join(out))
print("%s -> %s: %d files, PRBs %d-%d" % (src, dst, len(glob.glob(os.path.join(src, "b*.bin"))), p0, p1 - 1))
