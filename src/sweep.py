"""Scan + refine a list of angular momenta end to end."""
import subprocess, sys, os, time, json
import numpy as np
sys.path.insert(0,'src'); import symsearch
NX,NV=700,700; XLO,XHI=-0.42,0.28; VLO,VHI=-2.0,2.0
TMAX,GTHRESH=30.0,0.30; NPROC=10; NSEED=2200

def scan(L, tag):
    d=f"out/fx_{tag}"; os.makedirs(d,exist_ok=True)
    b=[int(round(NX*k/NPROC)) for k in range(NPROC+1)]
    ps=[subprocess.Popen([sys.executable,"src/symsearch.py","scanLstripe",str(b[k]),str(b[k+1]),
        f"{d}/s{k}.npy",str(NX),str(NV),str(XLO),str(XHI),str(VLO),str(VHI),str(L),str(TMAX),str(GTHRESH)])
        for k in range(NPROC) if b[k]<b[k+1]]
    for p in ps: p.wait()
    parts=[np.load(f"{d}/s{k}.npy") for k in range(NPROC) if os.path.exists(f"{d}/s{k}.npy")]
    arr=np.vstack([p for p in parts if len(p)]) if any(len(p) for p in parts) else np.zeros((0,5))
    np.save(f"out/fx_{tag}.npy",arr)
    print(f"[{tag}] scan: {len(arr)} hits",flush=True)
    return arr

def refine(tag):
    raw=np.load(f"out/fx_{tag}.npy")
    if not len(raw): return
    kept=symsearch.cluster(raw,tolp=0.004,tolT=0.4,cap=NSEED)
    np.save(f"out/fx_{tag}_seeds.npy",kept)
    d=f"out/refL_{tag}"; os.makedirs(d,exist_ok=True)
    b=[int(round(len(kept)*k/NPROC)) for k in range(NPROC+1)]
    ps=[subprocess.Popen([sys.executable,"src/refineL.py",f"out/fx_{tag}_seeds.npy",str(b[k]),str(b[k+1]),f"{d}/r{k}.json"])
        for k in range(NPROC) if b[k]<b[k+1]]
    for p in ps: p.wait()
    found=[]
    for k in range(NPROC):
        f=f"{d}/r{k}.json"
        if os.path.exists(f): found+=json.load(open(f))
    json.dump(found,open(f"out/found_{tag}.json","w"),indent=1)
    print(f"[{tag}] refine: {len(found)} converged",flush=True)

if __name__=="__main__":
    for L in [float(x) for x in sys.argv[1:]]:
        tag=f"L{str(L).replace('.','p')}"
        t0=time.time(); scan(L,tag); refine(tag)
        print(f"[{tag}] done in {time.time()-t0:.0f}s",flush=True)
    print("SWEEP_DONE",flush=True)
