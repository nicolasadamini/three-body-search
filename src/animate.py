"""Render an orbit as an animation.

No Pillow or matplotlib here, so PNG frames are written by hand (zlib deflate
plus CRC) and ffmpeg assembles them. The design point: the full closed path is
drawn faintly and stays fixed while the three bodies travel along it, because
that is what "periodic" looks like — the curve never changes, the bodies just
retrace it forever.
"""
import sys, os, json, zlib, struct, shutil, subprocess
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tb

SS = 2                      # supersampling factor, for antialiasing
COLORS = np.array([[1.00, 0.36, 0.36],
                   [0.34, 0.71, 1.00],
                   [0.43, 0.91, 0.66]])
BG = np.array([0.031, 0.035, 0.051])


def write_png(path, rgb):
    h, w, _ = rgb.shape
    raw = b"".join(b"\x00" + rgb[y].tobytes() for y in range(h))
    def chunk(tag, data):
        c = struct.pack(">I", len(data)) + tag + data
        return c + struct.pack(">I", zlib.crc32(tag + data) & 0xFFFFFFFF)
    png = (b"\x89PNG\r\n\x1a\n"
           + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, 2, 0, 0, 0))
           + chunk(b"IDAT", zlib.compress(raw, 6))
           + chunk(b"IEND", b""))
    open(path, "wb").write(png)


def disc(radius):
    r = int(np.ceil(radius))
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    d = np.sqrt(xx * xx + yy * yy)
    return yy, xx, np.clip(radius - d + 0.5, 0.0, 1.0)


def render(y0, T, out_dir, frames=150, size=800, trail_frac=0.16,
           n_path=90000, m=tb.EQUAL):
    W = H = size * SS
    tr = tb.sample(np.array(y0), T, m=m, n=n_path, eta=0.002)

    xs = np.concatenate([tr[:, 0], tr[:, 2], tr[:, 4]])
    ys = np.concatenate([tr[:, 1], tr[:, 3], tr[:, 5]])
    pad = 0.12 * max(xs.max() - xs.min(), ys.max() - ys.min())
    x0, x1 = xs.min() - pad, xs.max() + pad
    y0b, y1b = ys.min() - pad, ys.max() + pad
    scale = min(W / (x1 - x0), H / (y1b - y0b))
    cx, cy = (x0 + x1) / 2, (y0b + y1b) / 2

    def to_px(x, y):
        return (np.clip((W / 2 + (x - cx) * scale).astype(np.int32), 0, W - 1),
                np.clip((H / 2 - (y - cy) * scale).astype(np.int32), 0, H - 1))

    px = [to_px(tr[:, 2 * b], tr[:, 2 * b + 1]) for b in range(3)]

    # the fixed closed curve, drawn once and reused for every frame
    base = np.zeros((H, W, 3), dtype=np.float32)
    base[:] = BG
    for b in range(3):
        np.add.at(base, (px[b][1], px[b][0]), COLORS[b] * 0.16)
    base = np.clip(base, 0, 1)

    os.makedirs(out_dir, exist_ok=True)
    tail = int(trail_frac * n_path)
    dy, dx, dw = disc(4.6 * SS)
    gy, gx, gw = disc(11.0 * SS)

    for f in range(frames):
        i = int(f * n_path / frames)
        img = base.copy()
        for b in range(3):
            X, Y = px[b]
            idx = np.arange(max(0, i - tail), i)
            if len(idx):
                w = ((idx - idx[0]) / max(len(idx) - 1, 1)) ** 1.5
                np.add.at(img, (Y[idx], X[idx]), COLORS[b] * w[:, None] * 1.15)
            x, y = X[i % n_path], Y[i % n_path]
            for (oy, ox, ow, amp) in ((gy, gx, gw, 0.30), (dy, dx, dw, 1.0)):
                yy = np.clip(y + oy, 0, H - 1)
                xx = np.clip(x + ox, 0, W - 1)
                np.add.at(img, (yy, xx), COLORS[b] * ow[..., None] * amp)
        img = np.clip(img, 0, 1)
        small = img.reshape(size, SS, size, SS, 3).mean(axis=(1, 3))
        write_png(f"{out_dir}/f{f:04d}.png",
                  (np.clip(small, 0, 1) * 255).astype(np.uint8))
        if f % 25 == 0:
            print(f"  frame {f}/{frames}", flush=True)
    return frames


def encode(out_dir, stem, fps=25, gif_size=520, caption=None):
    """Assemble frames into MP4 and GIF.

    This ffmpeg is built without libfreetype, so its drawtext filter does not
    exist; ImageMagick burns the caption in instead. Worth doing rather than
    relying on the post text, so the numbers travel with the image if it is
    reshared without context.
    """
    if caption:
        n = len([f for f in os.listdir(out_dir) if f.endswith(".png")])
        for i in range(n):
            f = f"{out_dir}/f{i:04d}.png"
            subprocess.run(["magick", f, "-gravity", "south",
                            "-fill", "rgba(255,255,255,0.75)", "-pointsize", "19",
                            "-annotate", "+0+14", caption, f],
                           check=True, capture_output=True)

    subprocess.run(["ffmpeg", "-y", "-framerate", str(fps), "-i",
                    f"{out_dir}/f%04d.png", "-c:v", "libx264", "-pix_fmt",
                    "yuv420p", "-crf", "18", "-movflags", "+faststart",
                    f"{stem}.mp4"], check=True, capture_output=True)

    pf = f"scale={gif_size}:-1:flags=lanczos"
    subprocess.run(["ffmpeg", "-y", "-framerate", str(fps), "-i",
                    f"{out_dir}/f%04d.png", "-vf",
                    pf + ",palettegen=stats_mode=diff",
                    f"{out_dir}/pal.png"], check=True, capture_output=True)
    subprocess.run(["ffmpeg", "-y", "-framerate", str(fps), "-i",
                    f"{out_dir}/f%04d.png", "-i", f"{out_dir}/pal.png",
                    "-lavfi", pf + "[x];[x][1:v]paletteuse=dither=bayer",
                    "-loop", "0", f"{stem}.gif"], check=True, capture_output=True)


if __name__ == "__main__":
    d = json.load(open(sys.argv[1] if len(sys.argv) > 1
                       else "results/candidate_best.json"))
    stem = sys.argv[2] if len(sys.argv) > 2 else "results/orbit"
    y0, T = d["y0"], d["T"]
    print(f"T = {T:.9f}  E = {tb.energy(np.array(y0)):.6f}  "
          f"L = {tb.angmom(np.array(y0)):+.6f}")
    tmp = "out/_frames"
    shutil.rmtree(tmp, ignore_errors=True)
    render(y0, T, tmp)
    encode(tmp, stem, caption=f"three-body periodic orbit   T = {T:.6f}   "
                             f"E = {tb.energy(np.array(y0)):.4f}   "
                             f"L = {tb.angmom(np.array(y0)):+.4f}")
    shutil.rmtree(tmp, ignore_errors=True)
    for e in ("mp4", "gif"):
        p = f"{stem}.{e}"
        if os.path.exists(p):
            print(f"  {p}  {os.path.getsize(p)/1e6:.2f} MB")
