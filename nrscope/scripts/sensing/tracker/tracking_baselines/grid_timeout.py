"""Every tracker (default + the tune.py 3 x 3 grid) on runs of the simulator, one harness.py process per (run, tracker, point, setup) with a time
limit (JIPDA and MHT: SLOW, 10 min; a job past it is recorded as DNF, as in the sim comparison of 26 Nov). Resumes: a job whose result file exists is skipped.
Results: results/<run>/<tracker>__<point>__<setup>.json (point = default | grid<k>), DNFs listed in results/<run>/DNF.txt.

  python tracking_baselines/grid_timeout.py RUN [RUN ...] [--trackers A,B] [--jobs 10] [--timeout 3600] [--ours-set k=v,...] [--no-grid A,B]   (run from sensing/tracker)
--no-grid: these trackers run at their default settings only (1 Dec: MHT on cerisaie, > 1 h per grid point on rx2)
--ours-set: settings added to every OURS_full job. SIMULATOR runs: --ours-set pd_learn=0 = the simulation settings of the paper tracker
(sens2 GIOVANNI_prec, checked identical on cer_s1_ours fused / 1 / 2, 1 Dec); the defaults (pd_learn=1) are the real-data settings."""
import concurrent.futures as CF, itertools, json, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "sim"))
from tune import GRIDS
from trackers import REGISTRY, SINGLE_SENSOR

SLOW = {"C3_JIPDA-Musicki2004": 600, "C4_MHT-CoxHingorani1996": 600}   # own time limit (s): exact joint enumeration (JIPDA) and k-best
# hypotheses (MHT) blow up on dense clutter at low p_d; their settings past it are DNF (1 Dec, user: stop them earlier)


def main(runs, only, jobs, timeout, ours_set=None, no_grid=()):
    todo = []
    for run in runs:
        os.makedirs(os.path.join(HERE, "results", run), exist_ok=True)
        for name in [n for n in REGISTRY if not only or n in only]:
            g = GRIDS[name]; pts = [("default", {})] + [("grid%d" % k, dict(zip(g, v))) for k, v in enumerate(itertools.product(*g.values()))]
            if name in no_grid:   # default settings only (no tuning): a tracker too slow for the grid
                pts = pts[:1]
            if name == "OURS_full" and ours_set:
                pts = [(pt, dict(ours_set, **gp)) for pt, gp in pts]
            for setup in (["1", "2"] if name in SINGLE_SENSOR else ["1", "2", "fused"]):
                for pt, gp in pts:
                    if not os.path.exists(os.path.join(HERE, "results", run, "%s__%s__%s.json" % (name, pt, setup))):
                        todo.append((run, name, pt, gp, setup))
    print("%d jobs" % len(todo), flush=True)

    def one(j):
        run, name, pt, gp, setup = j; t0 = time.time()
        cmd = [sys.executable, os.path.join(HERE, "harness.py"), run, name, "--setups", setup, "--tag", pt] + (["--set"] + ["%s=%s" % (k, json.dumps(v)) for k, v in gp.items()] if gp else [])
        try:
            r = subprocess.run(cmd, cwd=os.path.dirname(HERE), capture_output=True, text=True, timeout=SLOW.get(name, timeout))
            msg = (r.stdout.strip().splitlines() or [r.stderr[-300:]])[-1]
        except subprocess.TimeoutExpired:
            open(os.path.join(HERE, "results", run, "DNF.txt"), "a").write("%s %s %s (> %d s)\n" % (name, pt, setup, SLOW.get(name, timeout))); msg = "DNF"
        return "%s %s %s %s %s (%.0f s)" % (time.strftime("%H:%M:%S"), run, name, pt, msg[:160], time.time() - t0)

    with CF.ThreadPoolExecutor(jobs) as ex:
        for line in ex.map(one, todo):
            print(line, flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]; opt = lambda k, d: a[a.index(k) + 1] if k in a else d
    runs = [x for i, x in enumerate(a) if not x.startswith("--") and (i == 0 or not a[i - 1].startswith("--"))]
    ours = dict((kv.split("=", 1)[0], json.loads(kv.split("=", 1)[1])) for kv in opt("--ours-set", "").split(",") if kv)
    main(runs, [n for n in opt("--trackers", "").split(",") if n], int(opt("--jobs", "10")), int(opt("--timeout", "3600")), ours, [n for n in opt("--no-grid", "").split(",") if n])
