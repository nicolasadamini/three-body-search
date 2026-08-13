"""Classify the verified orbits, pick candidates, verify them hard, plot them."""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tb, plot


def is_bhh_type(o):
    """The Broucke-Hadjidemetriou-Henon progenitor traces a single loop around
    one binary-collision point on the shape sphere; its topological satellites
    are the k-th powers of that loop. Such a curve crosses the equator twice
    per loop, once on each side of the collision point, so the word is a
    repetition of a single two-letter block. Anything else is not BHH-type."""
    w = o["word_canon"]
    n = len(w)
    if n == 0 or n % 2:
        return False
    block = w[:2]
    return w == block * (n // 2)


def deep_verify(o, m=tb.EQUAL):
    """Push the verification much harder than the search tolerance:
    several step sizes, the structural symmetry identity, and many periods."""
    y0 = np.array(o["y0"])
    T = o["T"]
    out = {}
    for eta in (0.008, 0.004, 0.002, 0.001):
        yT, _ = tb.flow(y0, T, m=m, eta=eta)
        out[f"closure_eta_{eta}"] = float(np.linalg.norm(yT - y0))
    out["symmetry_defect"] = float(tb.check_symmetry(y0, T, m=m, eta=0.002))
    y = y0.copy()
    for _ in range(10):
        y, _ = tb.flow(y, T, m=m, eta=0.002)
    out["closure_10_periods"] = float(np.linalg.norm(y - y0))
    yT, M = tb.flow(y0, T, m=m, eta=0.001, var=True)
    E0 = tb.energy(y0, m)
    out["dE_rel_fine"] = float(abs(tb.energy(yT, m) - E0) / abs(E0))
    out["dL_abs_fine"] = float(abs(tb.angmom(yT, m) - tb.angmom(y0, m)))
    ev = tb.stability(M)
    out["floquet_max"] = float(np.max(np.abs(ev)))
    out["eigs"] = [[float(e.real), float(e.imag)] for e in ev]
    out.update(tb.bhh_units(y0, T, m))
    return out


if __name__ == "__main__":
    orbits = json.load(open("out/orbits_unique.json"))
    for o in orbits:
        o["bhh_type"] = is_bhh_type(o)
        o.update(tb.bhh_units(np.array(o["y0"]), o["T"]))
    rot = [o for o in orbits if abs(o["Ls"]) > 1e-7]
    zero = [o for o in orbits if abs(o["Ls"]) <= 1e-7]
    print(f"{len(orbits)} distinct orbits: {len(rot)} with L != 0, {len(zero)} with L = 0")
    nonbhh = [o for o in rot if not o["bhh_type"]]
    print(f"of the L != 0 orbits, {len(nonbhh)} are NOT of BHH single-loop type")
    json.dump(orbits, open("out/orbits_classified.json", "w"), indent=1)


def is_euler_kepler(o, m=tb.EQUAL):
    """Detect the classical elliptic Euler solution.

    When x2 = 0 and vy2 = 0 the middle body sits at the centre of mass for all
    time, and the outer two feel an exact Kepler field with mu = 5/4, so every
    ellipse gives a periodic orbit. That is a one-parameter family of solutions
    known since Euler (1767), it is invariant under the flow, and the fixed-L
    slices pass right through it — so the search finds it repeatedly. Useful as
    a validation anchor (the period matches the analytic Kepler value to 12
    digits), useless as a discovery.
    """
    y0 = np.array(o["y0"])
    tr = tb.sample(y0, o["T"], n=800, eta=0.01, m=m)
    return float(np.max(np.hypot(tr[:, 2], tr[:, 3]))) < 1e-9
