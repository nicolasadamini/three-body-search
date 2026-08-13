import subprocess, sys, os, numpy as np, time
def run(mode, tag, n, lo, hi, tmax, dthresh, extra=(), nproc=10):
    os.makedirs(f"out/{tag}", exist_ok=True)
    bounds=[int(round(n*k/nproc)) for k in range(nproc+1)]
    ps=[]
    for k in range(nproc):
        if bounds[k]>=bounds[k+1]: continue
        cmd=[sys.executable,"src/worker.py",mode,str(bounds[k]),str(bounds[k+1]),
             f"out/{tag}/s{k}.npy",str(tmax),str(dthresh),str(n),str(lo),str(hi)]+[str(e) for e in extra]
        ps.append(subprocess.Popen(cmd))
    t0=time.time()
    for p in ps: p.wait()
    parts=[np.load(f"out/{tag}/s{k}.npy") for k in range(nproc) if os.path.exists(f"out/{tag}/s{k}.npy")]
    arr=np.vstack([p for p in parts if len(p)]) if any(len(p) for p in parts) else np.zeros((0,4))
    np.save(f"out/{tag}.npy", arr)
    print(f"[{tag}] {len(arr)} raw hits in {time.time()-t0:.0f}s")
    return arr
if __name__=="__main__":
    import json
    a=json.loads(sys.argv[1]); run(**a)
