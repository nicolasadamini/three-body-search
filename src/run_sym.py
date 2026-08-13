import subprocess, sys, os, json, time
import numpy as np
sys.path.insert(0,'src'); import symsearch, tb

NU,NV = 44, 62
ULO,UHI = -0.95, 0.45
VLO,VHI = -1.4, 1.4
TMAX, GTHRESH = 40.0, 0.25
NPROC = 10
NSEED = 2600

def scan():
    os.makedirs("out/sym", exist_ok=True)
    b=[int(round(NU*k/NPROC)) for k in range(NPROC+1)]
    ps=[subprocess.Popen([sys.executable,"src/symsearch.py","scanstripe",str(b[k]),str(b[k+1]),
        f"out/sym/s{k}.npy",str(NU),str(NV),str(ULO),str(UHI),str(VLO),str(VHI),str(TMAX),str(GTHRESH)])
        for k in range(NPROC) if b[k]<b[k+1]]
    t0=time.time()
    for p in ps: p.wait()
    parts=[np.load(f"out/sym/s{k}.npy") for k in range(NPROC) if os.path.exists(f"out/sym/s{k}.npy")]
    arr=np.vstack([p for p in parts if len(p)])
    np.save("out/sym_raw.npy",arr)
    print(f"scan: {len(arr)} raw hits in {time.time()-t0:.0f}s  ({NU*NV*NV} grid points)")

def seeds(topn=4000):
    rows=np.load("out/sym_raw.npy")
    kept=symsearch.cluster(rows)
    print(f"cluster: {len(rows)} -> {len(kept)}")
    np.save("out/sym_seeds.npy", kept[:topn])
    print(f"keeping {min(topn,len(kept))} seeds")

def refine():
    seeds=np.load("out/sym_seeds.npy")[:NSEED]; n=len(seeds)
    np.save("out/sym_seeds_used.npy", seeds)
    os.makedirs("out/symref", exist_ok=True)
    b=[int(round(n*k/NPROC)) for k in range(NPROC+1)]
    ps=[subprocess.Popen([sys.executable,"src/symsearch.py","refstripe","out/sym_seeds_used.npy",
        str(b[k]),str(b[k+1]),f"out/symref/r{k}.json"]) for k in range(NPROC) if b[k]<b[k+1]]
    t0=time.time()
    for p in ps: p.wait()
    found=[]
    for k in range(NPROC):
        f=f"out/symref/r{k}.json"
        if os.path.exists(f): found+=json.load(open(f))
    json.dump(found, open("out/sym_found.json","w"), indent=1)
    print(f"refine: {n} seeds -> {len(found)} converged in {time.time()-t0:.0f}s")

if __name__=="__main__":
    for c in sys.argv[1:]:
        {"scan":scan,"seeds":seeds,"refine":refine}[c]()
