"""Match every orbit I found against the published BHH satellite catalogue."""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tb
from jds_tables import SEMICHOREOGRAPHIES

pub = [r for r in json.load(open("out/jds_reconstructed.json"))
       if r["rpo_return"] < 1e-6]          # only rows my integrator confirms
mine = json.load(open("out/final_orbits.json"))
print(f"{len(pub)} confirmed published satellites, {len(mine)} orbits of mine\n")

P = np.array([[r["Ts"], r["Ls"]] for r in pub])

def nearest(Ts, Ls):
    d = np.hypot((P[:, 0] - Ts) / max(Ts, 1e-9), (P[:, 1] - Ls) / max(Ls, 1e-9))
    i = int(np.argmin(d))
    return i, float(d[i])

print(f"{'#':>3} {'T|E|^3/2':>10} {'L|E|^1/2':>9} {'rel.dist':>9} {'k_pub':>5} "
      f"{'word match':>10}  my word")
print("-" * 78)
matched = unmatched = 0
for i, o in enumerate(mine):
    Ts, Ls = o["T_inv"], o["L_inv"]
    j, d = nearest(Ts, Ls)
    same_word = (pub[j]["word"] == o["word_canon"])
    hit = d < 1e-4 and same_word
    matched += hit
    unmatched += not hit
    if not hit or i < 6:
        print(f"{i:3d} {Ts:10.5f} {Ls:9.5f} {d:9.2e} {pub[j]['k']:5d} "
              f"{str(same_word):>10}  {o['word_canon'][:26]}"
              f"{'   <-- NO MATCH' if not hit else ''}")
print(f"\n{matched} of my orbits coincide with a published satellite; "
      f"{unmatched} do not")

print("\nsemichoreographies of their Table 2 (T|E|^3/2, L|E|^1/2):")
for Ts, Ls, E in SEMICHOREOGRAPHIES:
    print(f"   {Ts:9.4f} {abs(Ls):9.5f}")
h = [o for o in mine if o["family"] == "not matched to a known family"]
if h:
    o = h[0]
    print(f"\nmy unmatched orbit: T|E|^3/2 = {o['T_inv']:.5f}, "
          f"L|E|^1/2 = {o['L_inv']:.5f}, word = {o['word_canon']}")
    j, d = nearest(o["T_inv"], o["L_inv"])
    print(f"   nearest published satellite: T|E|^3/2 = {pub[j]['Ts']:.5f}, "
          f"L|E|^1/2 = {pub[j]['Ls']:.5f}, k = {pub[j]['k']}, word = {pub[j]['word']}")
    print(f"   relative distance in (T,L) invariants: {d:.4f}")
    print(f"   published catalogue spans T|E|^3/2 {P[:,0].min():.3f}..{P[:,0].max():.3f}, "
          f"L|E|^1/2 {P[:,1].min():.3f}..{P[:,1].max():.3f}")
    words = sorted({r["word"][:2] for r in pub})
    print(f"   every published satellite is a repeated 2-block; blocks seen: {words}")
