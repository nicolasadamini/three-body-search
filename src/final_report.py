"""Final pass over the fixed-L results: classify, verify hard, plot, tabulate."""
import sys, os, json, glob
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tb, plot, analyze, report

OUT = "out"


def classify(o):
    """Three known things to recognise before claiming anything is new.

    - permanently collinear (no syzygy word at all): the elliptic Euler family,
      middle body pinned at the centre of mass, known since 1767.
    - single-loop word repeated k times: the BHH progenitor or one of its
      topological satellites.
    - L = 0: lives in the exhaustively catalogued zero-angular-momentum world.
    """
    if o["nsyz_reduced"] == 0:
        o["family"] = "elliptic-Euler (classical)"
    elif abs(o["Ls"]) <= 1e-7:
        o["family"] = "L = 0 (catalogued elsewhere)"
    elif report.is_bhh_type(o):
        o["family"] = "BHH progenitor/satellite"
    else:
        o["family"] = "not matched to a known family"
    return o


def main():
    orbits = []
    for f in sorted(glob.glob(f"{OUT}/found_*.json")):
        d = json.load(open(f))
        for o in d:
            o["source"] = os.path.basename(f)
        orbits += d
        print(f"  {os.path.basename(f)}: {len(d)}")
    print(f"{len(orbits)} converged entries total")
    if not orbits:
        print("nothing to report")
        return

    good = [o for o in orbits if analyze.quality(o)]
    print(f"{len(good)} pass the quality filter")
    for o in good:
        analyze.add_topology(o, n=4000)
        o.update(tb.bhh_units(np.array(o["y0"]), o["T"]))
        classify(o)
    uniq = analyze.dedupe(good)
    print(f"{len(uniq)} distinct orbits after deduplication\n")

    counts = {}
    for o in uniq:
        counts[o["family"]] = counts.get(o["family"], 0) + 1
    for k, v in sorted(counts.items(), key=lambda kv: -kv[1]):
        print(f"  {v:5d}  {k}")

    uniq.sort(key=lambda o: (o["family"] != "not matched to a known family",
                             o["T_Ehalf"]))
    json.dump(uniq, open(f"{OUT}/final_orbits.json", "w"), indent=1)

    hdr = (f"{'#':>3} {'T@E=-1/2':>10} {'L@E=-1/2':>9} {'T':>9} {'E':>8} "
           f"{'L':>8} {'minsep':>7} {'closure':>8} {'|Floq|':>8} {'syz':>4} family / word")
    print("\n" + hdr)
    print("-" * len(hdr))
    for i, o in enumerate(uniq[:50]):
        print(f"{i:3d} {o['T_Ehalf']:10.5f} {o['L_Ehalf']:9.5f} {o['T']:9.4f} "
              f"{o['E']:8.4f} {o['L']:+8.4f} {o['minsep']:7.4f} "
              f"{o['return_dist']:8.1e} {o['floquet']:8.3f} {o['nsyz_reduced']:4d} "
              f"{o['family'][:28]:<28} {o['word_canon'][:18]}")

    new = [o for o in uniq if o["family"] == "not matched to a known family"]
    print(f"\n{len(new)} orbits not matched to a known family")
    if new:
        new.sort(key=lambda o: -o["minsep"] / (1 + 0.03 * o["T"]))
        best = new[0]
        print("\n=== deep verification of the headline candidate ===")
        dv = report.deep_verify(best)
        best["deep"] = dv
        for k in sorted(dv):
            if k != "eigs":
                print(f"  {k:24} {dv[k]:.6g}")
        y0 = np.array(best["y0"])
        print("\n  initial condition (G = 1, m1 = m2 = m3 = 1):")
        for b in range(3):
            print(f"    r{b+1} = ({y0[2*b]:+.16f}, {y0[2*b+1]:+.16f})   "
                  f"v{b+1} = ({y0[6+2*b]:+.16f}, {y0[6+2*b+1]:+.16f})")
        print(f"    T = {best['T']:.16f}")
        json.dump(best, open(f"{OUT}/headline.json", "w"), indent=1)
        for i, o in enumerate(new[:6]):
            tr = tb.sample(np.array(o["y0"]), o["T"], n=6000, eta=0.003)
            sub = (f"T = {o['T']:.10f}   E = {o['E']:.6f}   L = {o['L']:+.6f}   "
                   f"closure {o['return_dist']:.1e}")
            plot.orbit_svg(tr, f"{OUT}/new{i}.svg",
                           f"L != 0 periodic orbit #{i}", subtitle=sub)
            plot.sphere_svg(tb.shape_sphere(tr), f"{OUT}/new{i}_sphere.svg",
                            f"orbit #{i} — shape sphere")

    if len(uniq) > 3:
        plot.scatter_svg([(o["T_Ehalf"], o["L_Ehalf"]) for o in uniq],
                         f"{OUT}/LT.svg", "T at E = -1/2", "L at E = -1/2",
                         "All verified orbits: scale-invariant L vs T")
    print("\nwrote out/final_orbits.json and SVGs")


if __name__ == "__main__":
    main()
