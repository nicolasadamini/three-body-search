"""Deduplicate and characterise the verified orbits, then rank candidates."""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tb


def add_topology(o, n=6000):
    y0 = np.array(o["y0"])
    tr = tb.sample(y0, o["T"], n=n, eta=0.004)
    w = tb.syzygy_word(tr)
    r = tb.cyclic_reduce(w)
    o["word_raw"] = w
    o["word"] = r
    o["word_canon"] = tb.canonical_word(r)
    o["nsyz"] = len(w)
    o["nsyz_reduced"] = len(r)
    return o


def dedupe(orbits, tol=2e-6):
    """Two entries are the same solution if their scale-invariant period,
    scaled angular momentum and topological word all agree. Ts and Ls are
    invariant under the scaling, rotation and time-shift symmetries, so this
    catches the same orbit found from different seeds or phases."""
    out = []
    for o in sorted(orbits, key=lambda x: x["Ts"]):
        dup = False
        for g in out:
            if (abs(o["Ts"] - g["Ts"]) < tol * max(1.0, abs(g["Ts"]))
                    and abs(abs(o["Ls"]) - abs(g["Ls"])) < 1e-5
                    and o["word_canon"] == g["word_canon"]):
                dup = True
                break
        if not dup:
            out.append(o)
    return out


def quality(o):
    """Reject anything that is not a clean, well-resolved, collisionless orbit."""
    return (o["return_dist"] < 1e-10
            and o["dE_rel"] < 1e-11
            and o["minsep"] > 0.02
            and o["T"] > 0.5)


if __name__ == "__main__":
    src = sys.argv[1] if len(sys.argv) > 1 else "out/sym_found.json"
    orbits = json.load(open(src))
    print(f"{len(orbits)} converged entries")
    good = [o for o in orbits if quality(o)]
    print(f"{len(good)} pass the quality filter")
    for o in good:
        add_topology(o)
    uniq = dedupe(good)
    print(f"{len(uniq)} distinct orbits\n")
    uniq.sort(key=lambda o: (abs(o["Ls"]) < 1e-8, o["Ts"]))
    json.dump(uniq, open("out/orbits_unique.json", "w"), indent=1)
    hdr = f"{'#':>3} {'Ts':>10} {'Ls':>10} {'T':>10} {'E':>9} {'L':>9} {'minsep':>7} {'|F|':>8} {'floq':>9}  word"
    print(hdr)
    print("-" * len(hdr))
    for i, o in enumerate(uniq[:60]):
        print(f"{i:3d} {o['Ts']:10.6f} {o['Ls']:10.6f} {o['T']:10.5f} {o['E']:9.4f} "
              f"{o['L']:+9.5f} {o['minsep']:7.4f} {o['return_dist']:8.1e} "
              f"{o['floquet']:9.4f}  {o['word_canon'][:26]}")
