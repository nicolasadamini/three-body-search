"""Reconstruct the published BHH satellite orbits and compare with mine."""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tb
from jds_tables import SATELLITES, SEMICHOREOGRAPHIES

S2, S6, S23 = np.sqrt(2.0), np.sqrt(6.0), np.sqrt(2.0 / 3.0)


def ic_from_jds(L, a, c, b=1.0):
    """Their (L, a, c) with b = 1 -> a Cartesian 12-vector in my layout."""
    d = L - a * c
    x3 = -S23 * b
    sx = S6 * b / 3.0          # x1 + x2
    dx = S2 * a                # x1 - x2
    x1, x2 = (sx + dx) / 2.0, (sx - dx) / 2.0
    vy3 = -S23 * d
    sv = S6 * d / 3.0
    dv = S2 * c
    vy1, vy2 = (sv + dv) / 2.0, (sv - dv) / 2.0
    return np.array([x1, 0.0, x2, 0.0, x3, 0.0,
                     0.0, vy1, 0.0, vy2, 0.0, vy3]), d


def analyse(L, a, c, T, k, eta=0.004):
    y0, d = ic_from_jds(L, a, c)
    E = tb.energy(y0)
    Lchk = tb.angmom(y0)
    if E >= 0:
        return None
    yT, _ = tb.flow(y0, T, eta=eta)
    th = tb.best_theta(yT, y0)
    # these are relative periodic orbits: the shape returns, rotated by theta
    rpo = float(np.linalg.norm(tb.rotmat(-th) @ yT - y0))
    abs_ret = float(np.linalg.norm(yT - y0))
    tr = tb.sample(y0, T, n=4000, eta=eta)
    w = tb.cyclic_reduce(tb.syzygy_word(tr))
    return dict(L=L, a=a, c=c, T=T, k=k, d=d, E=float(E), Lcheck=float(Lchk),
                rpo_return=rpo, abs_return=abs_ret,
                Ts=float(T * abs(E) ** 1.5), Ls=float(abs(Lchk) * abs(E) ** 0.5),
                word=tb.canonical_word(w), nsyz=len(w),
                minsep=float(tb.minsep(y0, T, eta=eta)))


if __name__ == "__main__":
    out = []
    print("reconstructing the 75 published satellite orbits...")
    print(f"{'#':>3} {'L':>6} {'k':>3} {'L check':>9} {'rpo return':>11} "
          f"{'T|E|^3/2':>10} {'L|E|^1/2':>9} {'minsep':>7}  word")
    for i, row in enumerate(SATELLITES):
        r = analyse(*row)
        if r is None:
            print(f"{i+1:3d}  E >= 0, skipped")
            continue
        out.append(r)
        print(f"{i+1:3d} {r['L']:6.3f} {r['k']:3d} {r['Lcheck']:9.5f} "
              f"{r['rpo_return']:11.2e} {r['Ts']:10.5f} {r['Ls']:9.5f} "
              f"{r['minsep']:7.4f}  {r['word'][:22]}")
    json.dump(out, open("out/jds_reconstructed.json", "w"), indent=1)
    good = [r for r in out if r["rpo_return"] < 1e-6]
    print(f"\n{len(good)}/{len(out)} reproduce as relative periodic orbits "
          f"to better than 1e-6 (validates the transcription)")
    if good:
        print(f"their T|E|^3/2 range: {min(r['Ts'] for r in good):.4f} .. "
              f"{max(r['Ts'] for r in good):.4f}")
        print(f"their L|E|^1/2 range: {min(r['Ls'] for r in good):.4f} .. "
              f"{max(r['Ls'] for r in good):.4f}")
