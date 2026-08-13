"""Refine L != 0 scan hits into exact relative periodic orbits, then tune the
rotation number to a rational so the orbit closes in the inertial frame."""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tb


def cluster_rpo(rows, tolp=0.03, tolT=0.5):
    """rows = (vx, vy, w, t, theta, d). Keep the deepest, drop near-duplicates
    and integer-multiple repeats of the same orbit."""
    order = np.argsort(rows[:, 5])
    kept = []
    for i in order:
        r = rows[i]
        ok = True
        for k in kept:
            if not np.all(np.abs(r[:3] - k[:3]) < tolp):
                continue
            if abs(r[3] - k[3]) < tolT:
                ok = False; break
            q = r[3] / k[3]
            if q > 1.5 and abs(q - round(q)) * k[3] < tolT:
                ok = False; break
        if ok:
            kept.append(r)
    return np.array(kept)


def best_rational(nu, qmax=12):
    """Closest p/q to nu with q <= qmax."""
    best = None
    for q in range(1, qmax + 1):
        p = round(nu * q)
        if p == 0 and q > 1:
            continue
        from math import gcd
        g = gcd(abs(int(p)), q) or 1
        pp, qq = int(p) // g, q // g
        err = abs(nu - pp / qq)
        if best is None or err < best[2] - 1e-15:
            best = (pp, qq, err)
    return best


def characterise(y0, T, m=tb.EQUAL):
    """Independent verification at a finer, different step size."""
    out = {}
    yT, M = tb.flow(y0, T, m=m, eta=0.004, var=True)
    out["return_dist"] = float(np.linalg.norm(yT - y0))
    E0, E1 = tb.energy(y0, m), tb.energy(yT, m)
    L0, L1 = tb.angmom(y0, m), tb.angmom(yT, m)
    out["E"] = float(E0)
    out["L"] = float(L0)
    out["dE_rel"] = float(abs(E1 - E0) / abs(E0))
    out["dL_abs"] = float(abs(L1 - L0))
    out["minsep"] = float(tb.minsep(y0, T, m=m, eta=0.004))
    out["Ts"] = float(tb.scale_invariant_period(y0, T, m))
    out["Lscaled"] = float(abs(L0) * abs(E0) ** 0.5 / float(np.sum(m)) ** 2.5)
    ev = tb.stability(M)
    out["floquet_max"] = float(np.max(np.abs(ev)))
    out["eigs"] = [[float(e.real), float(e.imag)] for e in ev]
    return out


def process(seed, qmax=12, verbose=False):
    """One seed -> (relative periodic orbit, then inertial periodic orbit)."""
    vx, vy, w, t0, th0 = seed[0], seed[1], seed[2], seed[3], seed[4]
    y = tb.ic_rot(vx, vy, w)
    try:
        yr, Tr, thr, resr, _ = tb.rpo_newton(y, t0, th0, iters=45)
    except Exception:
        return None
    if not np.isfinite(resr) or resr > 1e-11 or Tr <= 0.3:
        return None
    nu = (thr / (2 * np.pi)) % 1.0
    if nu > 0.5:
        nu -= 1.0
    p, q, err = best_rational(nu, qmax)
    theta_t = 2 * np.pi * p / q
    # nudge the family until the rotation per shape-period is exactly 2 pi p/q
    try:
        yf, Tf, thf, resf, _ = tb.rpo_newton(yr, Tr, theta_t, iters=45,
                                             fix_theta=True)
    except Exception:
        return None
    if not np.isfinite(resf) or resf > 1e-11:
        return None
    Tfull = q * Tf
    info = dict(nu_seed=float(nu), p=int(p), q=int(q),
                T_rel=float(Tf), theta=float(thf), res_rel=float(resf),
                T=float(Tfull), y0=[float(v) for v in yf])
    try:
        info.update(characterise(np.array(yf), Tfull))
    except Exception:
        return None
    if verbose:
        print(f"  nu={nu:+.6f} -> {p}/{q}  T_rel={Tf:.6f} T={Tfull:.6f} "
              f"ret={info['return_dist']:.2e} L={info['L']:+.4f} "
              f"minsep={info['minsep']:.4f}")
    return info


if __name__ == "__main__":
    seeds = np.load(sys.argv[1])
    i0, i1 = int(sys.argv[2]), int(sys.argv[3])
    res = []
    for s in seeds[i0:i1]:
        r = process(s)
        if r:
            res.append(r)
    json.dump(res, open(sys.argv[4], "w"))
