"""Reconstruct and classify the Davoust & Broucke 1982 orbits.

Their normalization (their Sect. 5): non-rotating heliocentric coordinates,
m0 at the origin, m1 at (1,0) with velocity (0, ydot1), m2 at (x2,0) with
velocity (0, ydot2); three equal masses summing to 1. The tabulated
-27 C^2 H column doubles as a checksum on the transcription.
"""
import sys, os, csv
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tb

M3 = np.array([1 / 3, 1 / 3, 1 / 3])

# family ranges, from the table captions on pp. 315, 317, 319
FAMILIES = [(61, 69, "D1"), (70, 78, "E"), (79, 82, "e"), (83, 85, "f"),
            (86, 87, "gamma"), (88, 95, "D2"), (96, 101, "D3"),
            (102, 106, "D4"), (107, 112, "g"), (113, 116, "h"),
            (117, 118, "i"), (119, 123, "F"), (124, 128, "G"),
            (129, 132, "H"), (133, 134, "j"), (135, 136, "k")]


def family(n):
    for lo, hi, name in FAMILIES:
        if lo <= n <= hi:
            return name
    return "?"


def ic(yd1, x2, yd2):
    r = np.array([[0., 0.], [1., 0.], [x2, 0.]])
    v = np.array([[0., 0.], [0., yd1], [0., yd2]])
    rc = (M3[:, None] * r).sum(0)
    vc = (M3[:, None] * v).sum(0)
    return np.concatenate([(r - rc).ravel(), (v - vc).ravel()])


def c2h(y):
    L = tb.angmom(y, M3)
    E = tb.energy(y, M3)
    return 27.0 * L * L * E


def load(path):
    rows = []
    for r in csv.reader(open(path), delimiter=';'):
        if not r or not r[0].strip().isdigit():
            continue
        rows.append((int(r[0]), float(r[1]), float(r[2]), float(r[3]),
                     float(r[4]), float(r[5]), float(r[6])))
    return rows


def analyse(path, verbose=True):
    out = []
    for n, yd1, x2, yd2, half, halftheta, tab in load(path):
        y0 = ic(yd1, x2, yd2)
        chk = abs(-c2h(y0) - tab) / max(abs(tab), 1e-12)
        T = 2 * half
        try:
            yT, _ = tb.flow(y0, T, m=M3, eta=0.004)
            th = tb.best_theta(yT, y0)
            ret = float(np.linalg.norm(tb.rotmat(-th) @ yT - y0))
            tr = tb.sample(y0, T, m=M3, n=6000, eta=0.004)
            w = tb.word_invariant(tb.cyclic_reduce(tb.syzygy_word(tr, m=M3)))
        except Exception:
            ret, th, w = np.inf, 0.0, "?"
        blk = w[:2] * (len(w) // 2) if w else ""
        bhh = bool(w) and w == blk
        out.append(dict(n=n, fam=family(n), chk=chk, ret=ret, theta=th,
                        word=w, bhh=bhh, halftheta=halftheta))
        if verbose:
            tag = "OK" if chk < 1e-6 else ("near" if chk < 1e-3 else "BAD")
            cls = "BHH-type" if bhh else ("collinear" if not w else "NOT BHH")
            print(f"{n:>4} {family(n):>6} chk={tag:<4} return={ret:8.1e} "
                  f"theta={th:+8.4f}  {w[:30]:<30} {cls}")
    return out


if __name__ == "__main__":
    for p in sys.argv[1:]:
        print(f"\n=== {os.path.basename(p)} ===")
        analyse(p)
