import subprocess, sys, os, json, time
import numpy as np
sys.path.insert(0,'src'); import symsearch, analyze
tag=sys.argv[1]; NSEED=int(sys.argv[2]) if len(sys.argv)>2 else 3000; NPROC=10
raw=np.load(f"out/fx_{tag}.npy")
kept=symsearch.cluster(raw, tolp=0.004, tolT=0.4, cap=NSEED)
np.save(f"out/fx_{tag}_seeds.npy", kept)
print(f"[{tag}] {len(raw)} hits -> {len(kept)} seeds; best g={kept[:,4].min():.2e}", flush=True)
d=f"out/refL_{tag}"; os.makedirs(d, exist_ok=True)
b=[int(round(len(kept)*k/NPROC)) for k in range(NPROC+1)]
ps=[subprocess.Popen([sys.executable,"src/refineL.py",f"out/fx_{tag}_seeds.npy",str(b[k]),str(b[k+1]),f"{d}/r{k}.json"])
    for k in range(NPROC) if b[k]<b[k+1]]
t0=time.time()
for p in ps: p.wait()
found=[]
for k in range(NPROC):
    f=f"{d}/r{k}.json"
    if os.path.exists(f): found+=json.load(open(f))
json.dump(found, open(f"out/found_{tag}.json","w"), indent=1)
print(f"[{tag}] {len(found)} converged in {time.time()-t0:.0f}s", flush=True)
