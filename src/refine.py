"""Cluster raw scan hits into seeds, Newton-refine each, and deduplicate into
a catalogue of verified periodic orbits."""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tb


def cluster(rows, tolp, tolT):
    """Greedy: keep the deepest hits, drop anything close to one already kept.

    Also drops a hit whose time is (near) an integer multiple of an already
    kept hit at the same point in parameter space — those are just repeats of
    the same orbit going round again, not new solutions.
    """
    order = np.argsort(rows[:, -1])
    kept = []
    npar = rows.shape[1] - 2
    for i in order:
        r = rows[i]
        ok = True
        for k in kept:
            if not np.all(np.abs(r[:npar] - k[:npar]) < tolp):
                continue
            if abs(r[npar] - k[npar]) < tolT:
                ok = False
                break
            q = r[npar] / k[npar]
            if q > 1.5 and abs(q - round(q)) * k[npar] < tolT:
                ok = False
                break
        if ok:
            kept.append(r)
    return np.array(kept)


def refine_sd(seeds, res_tol=1e-11, verbose=False):
    found = []
    for j, s in enumerate(seeds):
        vx, vy, T0 = s[0], s[1], s[2]
        try:
            p, T, res, M = tb.gauss_newton(tb.ic_sd, [vx, vy], T0, iters=40)
        except Exception:
            continue
        if not np.isfinite(res) or res > res_tol or T <= 0.5:
            continue
        y0 = tb.ic_sd(*p)
        if tb.energy(y0) >= 0:
            continue
        found.append(dict(vx=float(p[0]), vy=float(p[1]), T=float(T), res=float(res),
                          E=float(tb.energy(y0)), L=float(tb.angmom(y0)),
                          Ts=float(tb.scale_invariant_period(y0, T)),
                          minsep=float(tb.minsep(y0, T, eta=tb.ETA_FINE)),
                          seed=[float(s[0]), float(s[1]), float(s[2])]))
        if verbose:
            print(f"  [{j}] vx={p[0]:.10f} vy={p[1]:.10f} T={T:.10f} res={res:.1e}")
    return found


def dedupe(found, key=("vx", "vy", "T"), tol=1e-6):
    out = []
    for f in found:
        dup = False
        for g in out:
            if all(abs(f[k] - g[k]) < tol * max(1.0, abs(g[k])) for k in key):
                dup = True
                break
        # also treat an orbit whose period is an integer multiple of a kept one
        # (with the same initial condition) as the same solution
        if not dup:
            for g in out:
                if abs(f["vx"] - g["vx"]) < 1e-8 and abs(f["vy"] - g["vy"]) < 1e-8:
                    r = f["T"] / g["T"]
                    if abs(r - round(r)) < 1e-6 and round(r) >= 1:
                        dup = True
                        break
        if not dup:
            out.append(f)
    return out


if __name__ == "__main__":
    tag = sys.argv[1]
    tolp = float(sys.argv[2]) if len(sys.argv) > 2 else 0.02
    tolT = float(sys.argv[3]) if len(sys.argv) > 3 else 0.4
    rows = np.load(f"out/{tag}.npy")
    print(f"{len(rows)} raw hits")
    seeds = cluster(rows, tolp, tolT)
    print(f"{len(seeds)} seeds after clustering")
    found = refine_sd(seeds, verbose=True)
    print(f"{len(found)} converged")
    uniq = sorted(dedupe(found), key=lambda f: f["T"])
    print(f"{len(uniq)} distinct orbits")
    json.dump(uniq, open(f"out/{tag}_orbits.json", "w"), indent=1)
    for f in uniq:
        print(f"  T={f['T']:11.7f} Ts={f['Ts']:9.6f} vx={f['vx']:.10f} vy={f['vy']:.10f} "
              f"minsep={f['minsep']:.4f} res={f['res']:.1e}")
