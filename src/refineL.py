"""Refine fixed-L scan hits. Seeds carry (x2, vy1, vy2, tau, g)."""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tb, symsearch

def go(seedfile, i0, i1, outfile):
    seeds = np.load(seedfile)[i0:i1]
    # Targeted run: this ladder is looking for a specific family whose orbits
    # sit at tau ~ 4-7. Long-tau seeds are both irrelevant here and the source
    # of the pathology that stalled a worker for 39 minutes on one seed -
    # a near-collision trajectory at tau ~ 30 drives the adaptive integrator
    # into millions of tiny steps, and a single Newton call never returns.
    # A cap is cruder than a per-seed time budget but it cannot be interrupted
    # mid-call anyway, since the work happens inside one long C call.
    TAU_MAX = 15.0
    out = []
    for s in seeds:
        if s[3] > TAU_MAX:
            continue
        try:
            p, res = tb.sym_newton(s[0], s[1], s[2], s[3], eta=0.02,
                                   iters=22, tol=1e-12)
            if not np.isfinite(res) or res > 1e-9 or p[3] < 0.2:
                continue
            p, res = tb.sym_newton(p[0], p[1], p[2], p[3], eta=0.008,
                                   iters=10, tol=1e-13)
        except Exception:
            continue
        if not np.isfinite(res) or res > 1e-12 or p[3] < 0.2:
            continue
        y0 = tb.ic_sym(p[0], p[1], p[2])
        if tb.energy(y0) >= 0:
            continue
        try:
            info = symsearch.verify(p)
        except Exception:
            continue
        info["res"] = float(res)
        out.append(info)
    json.dump(out, open(outfile, "w"))

if __name__ == "__main__":
    go(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
