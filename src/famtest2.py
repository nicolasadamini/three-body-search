"""Did the family ladder trace a continuous branch, or are these isolated orbits?

Reads the balance-filtered ladder output (foundB_*.json), computes the
label-independent topological word for every orbit, and reports per angular
momentum whether the candidate family appears. L = 1.6 and L = 1.85 are
controls: the family is known to exist there, so if they come back empty the
test is broken rather than negative.
"""
import sys, os, json, glob, re
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tb

TARGET = "AbAbAcBcBc"
CONTROLS = {"1.6", "1.85"}


def ltag(path):
    m = re.search(r"foundB_L(\d+p?\d*)\.json", path)
    return m.group(1).replace("p", ".") if m else "?"


def main():
    files = sorted(glob.glob("out/foundB_*.json"), key=lambda f: float(ltag(f)))
    print(f"{'L':>6} {'orbits':>7} {'distinct':>9}  target family?   best minsep  notes")
    print("-" * 78)
    summary = []
    for f in files:
        L = ltag(f)
        d = json.load(open(f))
        seen = {}
        for o in d:
            k = round(o["T"], 4)
            if k in seen:
                continue
            try:
                tr = tb.sample(np.array(o["y0"]), o["T"], n=5000, eta=0.003)
                w = tb.word_invariant(tb.cyclic_reduce(tb.syzygy_word(tr)))
            except Exception:
                w = "?"
            seen[k] = (w, o)
        hits = [(w, o) for w, o in seen.values() if w == TARGET]
        best = max((o["minsep"] for _, o in seen.values()), default=0.0)
        note = "CONTROL" if L in CONTROLS else ""
        if hits:
            for w, o in hits:
                E, LL, T = o["E"], o["L"], o["T"]
                summary.append((float(L), T * abs(E) ** 1.5,
                                abs(LL) * abs(E) ** 0.5, T, LL, E,
                                o["minsep"], o["floquet"], o))
        print(f"{L:>6} {len(d):>7} {len(seen):>9}  {'YES' if hits else 'no':<15} "
              f"{best:11.4f}  {note}")

    print()
    if summary:
        print("target-family members found:")
        print(f"{'L slice':>8} {'T|E|^3/2':>10} {'|L||E|^0.5':>11} {'T':>9} "
              f"{'L':>9} {'minsep':>8} {'Floquet':>11}")
        for s in sorted(summary):
            print(f"{s[0]:8.2f} {s[1]:10.5f} {s[2]:11.5f} {s[3]:9.4f} "
                  f"{s[4]:+9.5f} {s[6]:8.4f} {s[7]:11.2f}")
        json.dump([s[-1] for s in sorted(summary)],
                  open("out/family_members.json", "w"), indent=1)
        if len(summary) >= 3:
            print("\n-> appears at 3+ angular momenta: consistent with a continuous family")
        else:
            print(f"\n-> appears at only {len(summary)} point(s): isolated orbits, "
                  "not a continuous branch in this slice")


if __name__ == "__main__":
    main()
