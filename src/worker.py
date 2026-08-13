"""Grid-search worker. Scans a stripe of an initial-condition slice for
near-returns and writes raw candidates as a .npy array of rows.

  2-parameter mode (L = 0, Suvakov-Dmitrasinovic slice):  rows (vx, vy, t, d)
  3-parameter mode (L != 0, rotating slice):              rows (vx, vy, w, t, d)
"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tb


def main():
    mode = sys.argv[1]
    i0, i1 = int(sys.argv[2]), int(sys.argv[3])
    outfile = sys.argv[4]
    tmax = float(sys.argv[5])
    dthresh = float(sys.argv[6])
    n = int(sys.argv[7])
    lo, hi = float(sys.argv[8]), float(sys.argv[9])
    rows = []
    axis = np.linspace(lo, hi, n)

    if mode == "sd":
        for i in range(i0, i1):
            vx = axis[i]
            for vy in axis:
                y0 = tb.ic_sd(vx, vy)
                if tb.energy(y0) >= 0:
                    continue
                try:
                    h = tb.scan(y0, tmax, eta=0.04, dthresh=dthresh, tskip=0.5)
                except Exception:
                    continue
                for t, d in h:
                    rows.append((vx, vy, t, d))
    elif mode == "rot":
        wlo, whi, nw = float(sys.argv[10]), float(sys.argv[11]), int(sys.argv[12])
        ws = np.linspace(wlo, whi, nw)
        for i in range(i0, i1):
            vx = axis[i]
            for vy in axis:
                for w in ws:
                    y0 = tb.ic_rot(vx, vy, w)
                    if tb.energy(y0) >= 0:
                        continue
                    try:
                        h = tb.scan_rot(y0, tmax, eta=0.04, dthresh=dthresh, tskip=0.5)
                    except Exception:
                        continue
                    for t, d, th in h:
                        rows.append((vx, vy, w, t, th, d))
    else:
        raise SystemExit("unknown mode " + mode)

    arr = np.array(rows, dtype=np.float64) if rows else np.zeros((0, 6 if mode == "rot" else 4))
    np.save(outfile, arr)


if __name__ == "__main__":
    main()
