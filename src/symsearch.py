"""Search the reversing-symmetry slice for L != 0 periodic orbits.

  stage scan   : grid over (x2, vy1, vy2), record returns to Fix(S)
  stage refine : cluster, re-evaluate exactly, square 4x4 Newton, verify
"""
import sys, os, json, subprocess, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tb

TWO_PI = 2 * np.pi


# ------------------------------------------------------------------ scanning

def scan_stripe(i0, i1, outfile, nu, nv, ulo, uhi, vlo, vhi, tmax, gthresh):
    us = np.linspace(ulo, uhi, nu)
    vs = np.linspace(vlo, vhi, nv)
    rows = []
    for i in range(i0, i1):
        u = us[i]
        for a in vs:
            for b in vs:
                y0 = tb.ic_sym(u, a, b)
                if tb.energy(y0) >= 0:
                    continue
                try:
                    h = tb.scan_sym(y0, tmax, eta=0.04, gthresh=gthresh, tskip=0.4)
                except Exception:
                    continue
                for tau, g in h:
                    rows.append((u, a, b, tau, g))
    np.save(outfile, np.array(rows) if rows else np.zeros((0, 5)))


# ------------------------------------------------------------------ refining

def cluster(rows, tolp=0.06, tolT=0.5, cap=9000):
    """Reduce raw hits to a manageable seed set.

    The scan produces ~1.5M rows, so both passes have to be cheap. First a
    vectorised grid-bucket pass on (x2, vy1, vy2, tau) keeping the shallowest
    hit per bucket — O(n log n), where a pairwise greedy pass would be O(n^2)
    and never finish. Then the greedy pass, restricted to the best `cap`
    buckets, which additionally suppresses hits at integer multiples of a kept
    tau (the same orbit going round again). Whatever slips through is caught
    later by deduplication on the scale-invariant orbit invariants.
    """
    q = np.empty((len(rows), 4), dtype=np.int64)
    q[:, 0] = np.round(rows[:, 0] / tolp)
    q[:, 1] = np.round(rows[:, 1] / tolp)
    q[:, 2] = np.round(rows[:, 2] / tolp)
    q[:, 3] = np.round(rows[:, 3] / tolT)
    key = (((q[:, 0] + 4096) * 8192 + (q[:, 1] + 4096)) * 8192
           + (q[:, 2] + 4096)) * 8192 + (q[:, 3] + 4096)
    order = np.lexsort((rows[:, 4], key))       # by bucket, then by depth
    _, first = np.unique(key[order], return_index=True)
    coarse = rows[order[first]]
    coarse = coarse[np.argsort(coarse[:, 4])][:cap]
    kept = []
    for r in coarse:
        ok = True
        for k in kept:
            if not np.all(np.abs(r[:3] - k[:3]) < tolp):
                continue
            if abs(r[3] - k[3]) < tolT:
                ok = False; break
            qq = r[3] / k[3]
            if qq > 1.5 and abs(qq - round(qq)) * k[3] < tolT:
                ok = False; break
        if ok:
            kept.append(r)
    return np.array(kept)


def exact_g(row):
    try:
        yt, _ = tb.flow(tb.ic_sym(row[0], row[1], row[2]), row[3], eta=0.02)
    except RuntimeError:
        return np.inf
    return float(np.linalg.norm(tb.sym_residual(yt)))


def verify(p, m=tb.EQUAL):
    """Bulk verification pass. Deliberately not the final word: survivors
    get re-verified at much finer steps in report.deep_verify."""
    y0 = tb.ic_sym(p[0], p[1], p[2])
    T = 2 * p[3]
    yT, M = tb.flow(y0, T, m=m, eta=0.006, var=True)
    E0 = tb.energy(y0, m); L0 = tb.angmom(y0, m)
    ev = tb.stability(M)
    return dict(
        x2=float(p[0]), vy1=float(p[1]), vy2=float(p[2]), tau=float(p[3]),
        T=float(T), y0=[float(v) for v in y0],
        E=float(E0), L=float(L0),
        return_dist=float(np.linalg.norm(yT - y0)),
        dE_rel=float(abs(tb.energy(yT, m) - E0) / abs(E0)),
        dL_abs=float(abs(tb.angmom(yT, m) - L0)),
        minsep=float(tb.minsep(y0, T, m=m, eta=0.006)),
        Ts=float(tb.scale_invariant_period(y0, T, m)),
        Ls=float(abs(L0) * abs(E0) ** 0.5 / float(np.sum(m)) ** 2.5),
        floquet=float(np.max(np.abs(ev))),
        eigs=[[float(e.real), float(e.imag)] for e in ev],
    )


def refine_stripe(seedfile, i0, i1, outfile):
    seeds = np.load(seedfile)[i0:i1]
    out = []
    for s in seeds:
        # Two stages. Nearly all the Newton iterations happen far from the
        # solution where a coarse step is plenty, and the integrator is order
        # 12 so eta = 0.03 still resolves a smooth orbit to ~1e-12. Only the
        # final polish needs the fine step. This is worth roughly 5x, which is
        # the difference between a 10-minute pass and a 7-hour one.
        try:
            p, res = tb.sym_newton(s[0], s[1], s[2], s[3], eta=0.03,
                                   iters=18, tol=1e-11)
        except Exception:
            continue
        if not np.isfinite(res) or res > 1e-9 or p[3] < 0.2:
            continue
        try:
            p, res = tb.sym_newton(p[0], p[1], p[2], p[3], eta=0.010,
                                   iters=10, tol=1e-13)
        except Exception:
            continue
        if not np.isfinite(res) or res > 1e-12 or p[3] < 0.2:
            continue
        y0 = tb.ic_sym(p[0], p[1], p[2])
        if tb.energy(y0) >= 0:
            continue
        try:
            info = verify(p)
        except Exception:
            continue
        info["res"] = float(res)
        out.append(info)
    json.dump(out, open(outfile, "w"))


# ------------------------------------------------------------------ driver

def parallel(fn_args, nproc, script_args):
    ps = [subprocess.Popen([sys.executable, __file__] + [str(a) for a in args])
          for args in script_args]
    for p in ps:
        p.wait()


def collisionless_seeds(rows, min_init_sep=0.2):
    """Drop seeds whose *initial configuration* already has two bodies nearly
    on top of each other.

    This matters more than it sounds. With x1 = -1 and x3 = -(x1 + x2), binary
    collisions sit at x2 = -1, 0.5 and 2. Configurations near those have a
    tight pair, hence a hugely negative energy and a fast-spinning binary that
    throws off a dense forest of very sharp, very deep near-returns to Fix(S).
    Ranking seeds by depth therefore selects almost exclusively near-collision
    junk, and buries the genuine orbits. Filtering on the initial separations
    is free and removes the whole class.
    """
    x1 = -1.0
    x2 = rows[:, 0]
    x3 = -(x1 + x2)
    d12 = np.abs(x2 - x1)
    d13 = np.abs(x3 - x1)
    d23 = np.abs(x3 - x2)
    keep = (d12 > min_init_sep) & (d13 > min_init_sep) & (d23 > min_init_sep)
    return rows[keep]


def balanced_seeds(rows, ratio=0.25):
    """Keep only seeds whose initial configuration has all three separations of
    comparable size.

    Hierarchical starts (tight binary plus distant third body) produce shallow
    near-returns that are usually *not* near an exact orbit: the fast binary
    keeps re-entering Fix(S) while the slow outer body only approximately does,
    and correcting that means shifting the period ratio, which is a large move
    in parameter space. A grid this coarse cannot resolve those resonances, and
    the resulting Jacobian is effectively rank 2. Balanced configurations have
    no such separation of timescales, and Newton converges from grid resolution.
    """
    x1 = -1.0
    x2 = rows[:, 0]
    x3 = -(x1 + x2)
    d = np.stack([np.abs(x2 - x1), np.abs(x3 - x1), np.abs(x3 - x2)], axis=1)
    return rows[(d.min(axis=1) / d.max(axis=1)) > ratio]


# ------------------------------------------------- fixed-L fine scanning
#
# The 3-parameter scan above is hopeless at any affordable resolution: usable
# grid spacing is ~1e-3 per axis, so a 3-D sweep is ~1e9 points. That is
# precisely why the published searches fix L and scan 2-D slices, and why the
# 169k-point 3-D sweep only ever produced ~1e-2-deep near-returns.
#
# For x1 = -1, x3 = -(x1 + x2), vy3 = -(vy1 + vy2) the angular momentum is
#     L = (x2 - 2) vy1 + (2 x2 - 1) vy2
# exactly, so fixing L determines vy2 from (x2, vy1) and leaves a 2-D slice
# that can be scanned finely.

def ic_fixedL(x2, vy1, L):
    denom = 2.0 * x2 - 1.0
    vy2 = (L - (x2 - 2.0) * vy1) / denom
    return tb.ic_sym(x2, vy1, vy2), vy2


def scan_fixedL_stripe(i0, i1, outfile, nx, nv, xlo, xhi, vlo, vhi,
                       L, tmax, gthresh):
    xs = np.linspace(xlo, xhi, nx)
    vs = np.linspace(vlo, vhi, nv)
    rows = []
    for i in range(i0, i1):
        x2 = xs[i]
        if abs(2 * x2 - 1) < 1e-6:
            continue
        for vy1 in vs:
            y0, vy2 = ic_fixedL(x2, vy1, L)
            if tb.energy(y0) >= 0:
                continue
            try:
                h = tb.scan_sym(y0, tmax, eta=0.04, gthresh=gthresh, tskip=0.4)
            except Exception:
                continue
            for tau, g in h:
                rows.append((x2, vy1, vy2, tau, g))
    np.save(outfile, np.array(rows) if rows else np.zeros((0, 5)))


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "scanstripe":
        scan_stripe(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4],
                    int(sys.argv[5]), int(sys.argv[6]),
                    float(sys.argv[7]), float(sys.argv[8]),
                    float(sys.argv[9]), float(sys.argv[10]),
                    float(sys.argv[11]), float(sys.argv[12]))
    elif cmd == "scanLstripe":
        scan_fixedL_stripe(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4],
                           int(sys.argv[5]), int(sys.argv[6]),
                           float(sys.argv[7]), float(sys.argv[8]),
                           float(sys.argv[9]), float(sys.argv[10]),
                           float(sys.argv[11]), float(sys.argv[12]),
                           float(sys.argv[13]))
    elif cmd == "refstripe":
        refine_stripe(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
