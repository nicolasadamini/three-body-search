"""Minimal dependency-free SVG plotting for orbits and the shape sphere."""
import numpy as np

COL = ["#e4572e", "#2e86ab", "#3fa34d"]


def _frame(w, h, pad, xs, ys, equal=True):
    xmin, xmax = float(np.min(xs)), float(np.max(xs))
    ymin, ymax = float(np.min(ys)), float(np.max(ys))
    dx, dy = xmax - xmin, ymax - ymin
    dx = dx if dx > 1e-12 else 1.0
    dy = dy if dy > 1e-12 else 1.0
    xmin -= 0.06 * dx; xmax += 0.06 * dx
    ymin -= 0.06 * dy; ymax += 0.06 * dy
    if equal:
        sx = (w - 2 * pad) / (xmax - xmin)
        sy = (h - 2 * pad) / (ymax - ymin)
        s = min(sx, sy)
        cx, cy = (xmin + xmax) / 2, (ymin + ymax) / 2

        def T(x, y):
            return (w / 2 + (np.asarray(x) - cx) * s,
                    h / 2 - (np.asarray(y) - cy) * s)
    else:
        def T(x, y):
            return (pad + (np.asarray(x) - xmin) / (xmax - xmin) * (w - 2 * pad),
                    h - pad - (np.asarray(y) - ymin) / (ymax - ymin) * (h - 2 * pad))
    return T


def _path(X, Y, decimals=2):
    pts = [f"{x:.{decimals}f},{y:.{decimals}f}" for x, y in zip(X, Y)]
    return "M" + "L".join(pts)


def orbit_svg(traj, path, title="", w=760, h=560, subtitle=""):
    """Trajectories of the three bodies in the inertial frame."""
    xs = np.concatenate([traj[:, 0], traj[:, 2], traj[:, 4]])
    ys = np.concatenate([traj[:, 1], traj[:, 3], traj[:, 5]])
    T = _frame(w, h - 46, 30, xs, ys)
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}">',
             f'<rect width="{w}" height="{h}" fill="#fbfbfa"/>']
    for b in range(3):
        X, Y = T(traj[:, 2 * b], traj[:, 2 * b + 1])
        Y = Y + 40
        parts.append(f'<path d="{_path(X, Y)}" fill="none" stroke="{COL[b]}" '
                     f'stroke-width="1.5" stroke-opacity="0.85"/>')
        parts.append(f'<circle cx="{X[0]:.2f}" cy="{Y[0]:.2f}" r="5" fill="{COL[b]}"/>')
    if title:
        parts.append(f'<text x="{w/2}" y="26" text-anchor="middle" font-family="Helvetica,Arial" '
                     f'font-size="17" fill="#222">{title}</text>')
    if subtitle:
        parts.append(f'<text x="{w/2}" y="{h-10}" text-anchor="middle" font-family="Helvetica,Arial" '
                     f'font-size="12" fill="#666">{subtitle}</text>')
    parts.append("</svg>")
    open(path, "w").write("\n".join(parts))
    return path


def sphere_svg(n, path, title="", w=560, h=560):
    """Orthographic view of the shape sphere with the three binary-collision
    points marked on the equator."""
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}">',
             f'<rect width="{w}" height="{h}" fill="#fbfbfa"/>']
    R = min(w, h) * 0.38
    cx, cy = w / 2, h / 2 + 14
    parts.append(f'<circle cx="{cx}" cy="{cy}" r="{R}" fill="#fff" stroke="#ccc" stroke-width="1"/>')
    parts.append(f'<ellipse cx="{cx}" cy="{cy}" rx="{R}" ry="{R*0.28:.1f}" fill="none" '
                 f'stroke="#ddd" stroke-width="1"/>')
    # project (n1,n2,n3) -> screen, viewing down a tilted axis
    def proj(v):
        a = np.radians(22.0)
        x = v[:, 1]
        y = v[:, 2] * np.cos(a) + v[:, 0] * np.sin(a)
        return cx + x * R, cy - y * R
    X, Y = proj(n)
    parts.append(f'<path d="{_path(X, Y)}" fill="none" stroke="#2e3b8f" stroke-width="1.4" '
                 f'stroke-opacity="0.9"/>')
    # binary collision points sit on the equator (n1^2+n2^2+n3^2=1, n3=0 plane)
    for lab, deg in (("c12", 180.0), ("c13", 300.0), ("c23", 60.0)):
        ang = np.radians(deg)
        v = np.array([[np.cos(ang), np.sin(ang), 0.0]])
        px, py = proj(v)
        parts.append(f'<circle cx="{px[0]:.1f}" cy="{py[0]:.1f}" r="4" fill="#e4572e"/>')
        parts.append(f'<text x="{px[0]+7:.1f}" y="{py[0]-6:.1f}" font-family="Helvetica,Arial" '
                     f'font-size="11" fill="#e4572e">{lab}</text>')
    if title:
        parts.append(f'<text x="{w/2}" y="26" text-anchor="middle" font-family="Helvetica,Arial" '
                     f'font-size="16" fill="#222">{title}</text>')
    parts.append("</svg>")
    open(path, "w").write("\n".join(parts))
    return path


def scatter_svg(pts, path, xlabel="", ylabel="", title="", w=740, h=520, logy=False):
    x = np.array([p[0] for p in pts], dtype=float)
    y = np.array([p[1] for p in pts], dtype=float)
    if logy:
        y = np.log10(np.maximum(y, 1e-18))
    T = _frame(w, h, 62, x, y, equal=False)
    X, Y = T(x, y)
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}">',
             f'<rect width="{w}" height="{h}" fill="#fbfbfa"/>',
             f'<rect x="62" y="40" width="{w-124}" height="{h-100}" fill="#fff" stroke="#ddd"/>']
    for xi, yi in zip(X, Y):
        parts.append(f'<circle cx="{xi:.1f}" cy="{yi:.1f}" r="2.6" fill="#2e86ab" fill-opacity="0.7"/>')
    lo, hi = float(np.min(x)), float(np.max(x))
    ylo, yhi = float(np.min(y)), float(np.max(y))
    for frac in (0.0, 0.5, 1.0):
        vx = lo + frac * (hi - lo)
        px, _ = T(np.array([vx]), np.array([ylo]))
        parts.append(f'<text x="{px[0]:.1f}" y="{h-56}" text-anchor="middle" '
                     f'font-family="Helvetica,Arial" font-size="11" fill="#555">{vx:.3g}</text>')
        vy = ylo + frac * (yhi - ylo)
        _, py = T(np.array([lo]), np.array([vy]))
        parts.append(f'<text x="56" y="{py[0]+4:.1f}" text-anchor="end" '
                     f'font-family="Helvetica,Arial" font-size="11" fill="#555">{vy:.3g}</text>')
    parts.append(f'<text x="{w/2}" y="{h-24}" text-anchor="middle" font-family="Helvetica,Arial" '
                 f'font-size="13" fill="#333">{xlabel}</text>')
    parts.append(f'<text x="16" y="{h/2}" text-anchor="middle" font-family="Helvetica,Arial" '
                 f'font-size="13" fill="#333" transform="rotate(-90 16 {h/2})">{ylabel}</text>')
    parts.append(f'<text x="{w/2}" y="26" text-anchor="middle" font-family="Helvetica,Arial" '
                 f'font-size="16" fill="#222">{title}</text>')
    parts.append("</svg>")
    open(path, "w").write("\n".join(parts))
    return path
