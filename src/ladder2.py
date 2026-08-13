"""Family test, done properly.

The first attempt failed for a seed-selection reason, not a physical one: the
fixed-L scan applies no collision filter, so near-collision configurations —
which throw off a dense forest of very sharp, very deep near-returns — take
every one of the top-ranked seed slots and crowd out the balanced orbits. Every
orbit recovered at L = 1.65 and 1.70 had minsep <= 0.011, which is a signature
of that, not of the dynamics.

Both members of the candidate family are balanced (min/max separation 0.27 and
0.41) and sit at tau ~ 4-7, so seeds are filtered on both before refinement.
Scans already computed are reused.
"""
import subprocess, sys, os, time, json
import numpy as np
sys.path.insert(0, 'src')
import symsearch

NX, NV = 700, 700
XLO, XHI = -0.42, 0.28
VLO, VHI = -2.0, 2.0
TMAX, GTHRESH = 30.0, 0.30
NPROC = 10
NSEED = 2000
TAU_LO, TAU_HI = 2.5, 12.0
BALANCE = 0.22


def scan(L, tag):
    if os.path.exists(f"out/fx_{tag}.npy"):
        arr = np.load(f"out/fx_{tag}.npy")
        print(f"[{tag}] reusing existing scan: {len(arr)} hits", flush=True)
        return arr
    d = f"out/fx_{tag}"; os.makedirs(d, exist_ok=True)
    b = [int(round(NX * k / NPROC)) for k in range(NPROC + 1)]
    ps = [subprocess.Popen([sys.executable, "src/symsearch.py", "scanLstripe",
          str(b[k]), str(b[k + 1]), f"{d}/s{k}.npy", str(NX), str(NV),
          str(XLO), str(XHI), str(VLO), str(VHI), str(L), str(TMAX), str(GTHRESH)])
          for k in range(NPROC) if b[k] < b[k + 1]]
    for p in ps:
        p.wait()
    parts = [np.load(f"{d}/s{k}.npy") for k in range(NPROC)
             if os.path.exists(f"{d}/s{k}.npy")]
    arr = np.vstack([p for p in parts if len(p)]) if any(len(p) for p in parts) else np.zeros((0, 5))
    np.save(f"out/fx_{tag}.npy", arr)
    print(f"[{tag}] scan: {len(arr)} hits", flush=True)
    return arr


def refine(tag, raw):
    if not len(raw):
        return
    n0 = len(raw)
    raw = symsearch.balanced_seeds(raw, ratio=BALANCE)
    raw = raw[(raw[:, 3] >= TAU_LO) & (raw[:, 3] <= TAU_HI)]
    print(f"[{tag}] seeds {n0} -> {len(raw)} after balance+tau filter", flush=True)
    if not len(raw):
        return
    kept = symsearch.cluster(raw, tolp=0.004, tolT=0.4, cap=NSEED)
    np.save(f"out/fx_{tag}_bseeds.npy", kept)
    d = f"out/refB_{tag}"; os.makedirs(d, exist_ok=True)
    b = [int(round(len(kept) * k / NPROC)) for k in range(NPROC + 1)]
    ps = [subprocess.Popen([sys.executable, "src/refineL.py",
          f"out/fx_{tag}_bseeds.npy", str(b[k]), str(b[k + 1]), f"{d}/r{k}.json"])
          for k in range(NPROC) if b[k] < b[k + 1]]
    for p in ps:
        p.wait()
    found = []
    for k in range(NPROC):
        f = f"{d}/r{k}.json"
        if os.path.exists(f):
            found += json.load(open(f))
    json.dump(found, open(f"out/foundB_{tag}.json", "w"), indent=1)
    print(f"[{tag}] refine: {len(found)} converged", flush=True)


if __name__ == "__main__":
    for L in [float(x) for x in sys.argv[1:]]:
        tag = f"L{str(L).replace('.', 'p')}"
        t0 = time.time()
        refine(tag, scan(L, tag))
        print(f"[{tag}] done in {time.time() - t0:.0f}s", flush=True)
    print("LADDER2_DONE", flush=True)
