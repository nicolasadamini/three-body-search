"""Python driver for the C three-body core: flow, variational Jacobian,
Gauss-Newton refinement of periodic orbits, invariants, SVG plotting."""

import ctypes as ct
import os
import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_LIB = ct.CDLL(os.path.join(_HERE, "..", "out", "libtb.dylib"))

_d = ct.POINTER(ct.c_double)
_LIB.tb_flow.argtypes = [_d, _d, ct.c_double, ct.c_double, ct.c_int, _d]
_LIB.tb_flow.restype = ct.c_int
_LIB.tb_energy.argtypes = [_d, _d]; _LIB.tb_energy.restype = ct.c_double
_LIB.tb_angmom.argtypes = [_d, _d]; _LIB.tb_angmom.restype = ct.c_double
_LIB.tb_scan.argtypes = [_d, _d, ct.c_double, ct.c_double, ct.c_double,
                         ct.c_double, _d, ct.c_int]
_LIB.tb_scan.restype = ct.c_int
_LIB.tb_sample.argtypes = [_d, _d, ct.c_double, ct.c_double, ct.c_int, _d]
_LIB.tb_sample.restype = ct.c_int
_LIB.tb_minsep.argtypes = [_d, _d, ct.c_double, ct.c_double]
_LIB.tb_minsep.restype = ct.c_double


def _p(a):
    return a.ctypes.data_as(_d)


EQUAL = np.array([1.0, 1.0, 1.0])
ETA = 0.02          # step = ETA * local two-body timescale
ETA_FINE = 0.012


def flow(y0, T, m=EQUAL, eta=ETA, var=False):
    """Integrate to time T. Returns y(T), and monodromy-style M = dy(T)/dy(0)."""
    y0 = np.ascontiguousarray(y0, dtype=np.float64)
    m = np.ascontiguousarray(m, dtype=np.float64)
    n = 156 if var else 12
    out = np.zeros(n)
    rc = _LIB.tb_flow(_p(m), _p(y0), float(T), float(eta), 1 if var else 0, _p(out))
    if rc < 0:
        raise RuntimeError("integration failed")
    if var:
        return out[:12].copy(), out[12:].reshape(12, 12).copy()
    return out[:12].copy(), None


def energy(y, m=EQUAL):
    y = np.ascontiguousarray(y, dtype=np.float64)
    m = np.ascontiguousarray(m, dtype=np.float64)
    return _LIB.tb_energy(_p(m), _p(y))


def angmom(y, m=EQUAL):
    y = np.ascontiguousarray(y, dtype=np.float64)
    m = np.ascontiguousarray(m, dtype=np.float64)
    return _LIB.tb_angmom(_p(m), _p(y))


def scan(y0, tmax, m=EQUAL, eta=ETA, dthresh=0.1, tskip=0.3, maxhits=400):
    y0 = np.ascontiguousarray(y0, dtype=np.float64)
    m = np.ascontiguousarray(m, dtype=np.float64)
    hits = np.zeros(2 * maxhits)
    n = _LIB.tb_scan(_p(m), _p(y0), float(tmax), float(eta), float(dthresh),
                     float(tskip), _p(hits), maxhits)
    if n < 0:
        n = -n - 1
    return hits[:2 * n].reshape(-1, 2)


def sample(y0, T, m=EQUAL, eta=ETA, n=2000):
    y0 = np.ascontiguousarray(y0, dtype=np.float64)
    m = np.ascontiguousarray(m, dtype=np.float64)
    out = np.zeros(n * 12)
    rc = _LIB.tb_sample(_p(m), _p(y0), float(T), float(eta), n, _p(out))
    if rc < 0:
        raise RuntimeError("sampling failed")
    return out.reshape(n, 12)


def minsep(y0, T, m=EQUAL, eta=ETA):
    y0 = np.ascontiguousarray(y0, dtype=np.float64)
    m = np.ascontiguousarray(m, dtype=np.float64)
    return _LIB.tb_minsep(_p(m), _p(y0), float(T), float(eta))


# ---------------------------------------------------------------- parameterizations

def ic_sd(vx, vy):
    """Suvakov-Dmitrasinovic symmetric start: collinear Euler configuration,
    bodies 1,2 with equal velocities, body 3 balancing. L = 0, P = 0."""
    return np.array([-1.0, 0.0, 1.0, 0.0, 0.0, 0.0,
                     vx, vy, vx, vy, -2 * vx, -2 * vy])


def ic_rot(vx, vy, w):
    """Same collinear configuration but with an extra rigid rotation rate w
    about the centre of mass. Gives L != 0 while keeping P = 0 and the
    reflection symmetry of the configuration."""
    r = np.array([[-1.0, 0.0], [1.0, 0.0], [0.0, 0.0]])
    v = np.array([[vx, vy], [vx, vy], [-2 * vx, -2 * vy]])
    v = v + w * np.stack([-r[:, 1], r[:, 0]], axis=1)
    return np.concatenate([r.ravel(), v.ravel()])


# ---------------------------------------------------------------- refinement

def gauss_newton(param_to_ic, p0, T0, m=EQUAL, eta=ETA_FINE, iters=60,
                 tol=1e-13, verbose=False, damp=1.0):
    """Solve phi_T(y0(p)) - y0(p) = 0 in least squares over (p, T).

    param_to_ic maps a short parameter vector to a 12-vector initial condition;
    its derivative is taken by central differences (cheap: dim(p) is 2 or 3).
    Convergence is quadratic once the residual is small.
    """
    p = np.array(p0, dtype=float)
    T = float(T0)
    npar = len(p)
    last = None
    for k in range(iters):
        y0 = param_to_ic(*p)
        yT, M = flow(y0, T, m=m, eta=eta, var=True)
        F = yT - y0
        res = np.linalg.norm(F)
        if verbose:
            print(f"  it{k:2d} |F|={res:.3e} T={T:.12f} p={p}")
        if res < tol:
            return p, T, res, M
        # dy0/dp by central differences
        J = np.zeros((12, npar + 1))
        for i in range(npar):
            h = 1e-7 * max(1.0, abs(p[i]))
            pp = p.copy(); pp[i] += h
            pm = p.copy(); pm[i] -= h
            dy0 = (param_to_ic(*pp) - param_to_ic(*pm)) / (2 * h)
            J[:, i] = M @ dy0 - dy0
        # d/dT of phi_T is the vector field at the endpoint
        f = np.zeros(12)
        f[:6] = yT[6:]
        for a in range(3):
            for b in range(3):
                if a == b:
                    continue
                d = yT[2 * b:2 * b + 2] - yT[2 * a:2 * a + 2]
                f[6 + 2 * a:8 + 2 * a] += m[b] * d / np.linalg.norm(d) ** 3
        J[:, npar] = f
        # damped least squares step
        try:
            dq, *_ = np.linalg.lstsq(J, -F, rcond=None)
        except np.linalg.LinAlgError:
            return p, T, res, None
        if k >= 10 and res > 1e-3:
            return p, T, res, M          # not converging: abandon this seed
        step = damp
        for _ in range(8):
            pn = p + step * dq[:npar]
            Tn = T + step * dq[npar]
            if Tn <= 0:
                step *= 0.5; continue
            try:
                yn, _ = flow(param_to_ic(*pn), Tn, m=m, eta=eta)
            except RuntimeError:
                step *= 0.5; continue
            rn = np.linalg.norm(yn - param_to_ic(*pn))
            if rn < res:
                p, T = pn, Tn
                break
            step *= 0.5
        else:
            return p, T, res, M
        if last is not None and abs(last - res) < 1e-18:
            break
        last = res
    y0 = param_to_ic(*p)
    yT, M = flow(y0, T, m=m, eta=eta, var=True)
    return p, T, np.linalg.norm(yT - y0), M


def full_newton(y0, T, m=EQUAL, eta=ETA_FINE, iters=40, tol=1e-13, verbose=False):
    """Refine without assuming any parameterization: least-norm correction to
    the full 12-vector plus period, using the pseudo-inverse. Symmetries make
    the system singular, so the minimum-norm solution is the right choice."""
    y0 = np.array(y0, dtype=float)
    T = float(T)
    for k in range(iters):
        yT, M = flow(y0, T, m=m, eta=eta, var=True)
        F = yT - y0
        res = np.linalg.norm(F)
        if verbose:
            print(f"  it{k:2d} |F|={res:.3e} T={T:.12f}")
        if res < tol:
            return y0, T, res, M
        f = np.zeros(12)
        f[:6] = yT[6:]
        for a in range(3):
            for b in range(3):
                if a == b:
                    continue
                d = yT[2 * b:2 * b + 2] - yT[2 * a:2 * a + 2]
                f[6 + 2 * a:8 + 2 * a] += m[b] * d / np.linalg.norm(d) ** 3
        J = np.zeros((12, 13))
        J[:, :12] = M - np.eye(12)
        J[:, 12] = f
        dq = np.linalg.pinv(J, rcond=1e-10) @ (-F)
        step = 1.0
        for _ in range(30):
            yn = y0 + step * dq[:12]
            Tn = T + step * dq[12]
            try:
                ye, _ = flow(yn, Tn, m=m, eta=eta)
            except RuntimeError:
                step *= 0.5; continue
            if np.linalg.norm(ye - yn) < res:
                y0, T = yn, Tn
                break
            step *= 0.5
        else:
            break
    yT, M = flow(y0, T, m=m, eta=eta, var=True)
    return y0, T, np.linalg.norm(yT - y0), M


# ---------------------------------------------------------------- diagnostics

def stability(M):
    """Eigenvalues of the monodromy matrix, and the Floquet stability index.
    Four eigenvalues are forced to 1 by the symmetries; the interesting pair
    is the largest-modulus one."""
    ev = np.linalg.eigvals(M)
    idx = np.argsort(-np.abs(ev))
    return ev[idx]


def scale_invariant_period(y0, T, m=EQUAL):
    """T |E|^{3/2} / (G^2 Mtot^{5/2}) — invariant under the scaling symmetry,
    so it is the right label for comparing orbits across the literature."""
    E = energy(y0, m)
    Mt = float(np.sum(m))
    return T * abs(E) ** 1.5 / Mt ** 2.5


def shape_sphere(traj, m=EQUAL):
    """Project onto the shape sphere (Jacobi coordinates, Hopf map).
    Returns unit vectors n(t); the free-group word of the orbit is read off
    from how n winds around the three binary-collision points on the equator."""
    r1 = traj[:, 0:2]; r2 = traj[:, 2:4]; r3 = traj[:, 4:6]
    # Jacobi: rho = r2 - r1, lam = (r3 - (m1 r1 + m2 r2)/(m1+m2)) scaled
    m1, m2, m3 = m
    mu = np.sqrt(m1 * m2 / (m1 + m2))
    nu = np.sqrt((m1 + m2) * m3 / (m1 + m2 + m3))
    rho = mu * (r2 - r1)
    lam = nu * (r3 - (m1 * r1 + m2 * r2) / (m1 + m2))
    w1 = rho[:, 0] + 1j * rho[:, 1]
    w2 = lam[:, 0] + 1j * lam[:, 1]
    n1 = (np.abs(w1) ** 2 - np.abs(w2) ** 2)
    z = 2 * w1 * np.conj(w2)
    n2 = z.real
    n3 = z.imag
    R = np.abs(w1) ** 2 + np.abs(w2) ** 2
    return np.stack([n1 / R, n2 / R, n3 / R], axis=1)


# ---------------------------------------------------------------- L != 0 machinery

_LIB.tb_scan_rot.argtypes = [_d, _d, ct.c_double, ct.c_double, ct.c_double,
                             ct.c_double, _d, ct.c_int]
_LIB.tb_scan_rot.restype = ct.c_int


def scan_rot(y0, tmax, m=EQUAL, eta=ETA, dthresh=0.1, tskip=0.5, maxhits=400):
    """Near-returns modulo a rigid rotation. Rows (t, d, theta)."""
    y0 = np.ascontiguousarray(y0, dtype=np.float64)
    m = np.ascontiguousarray(m, dtype=np.float64)
    hits = np.zeros(3 * maxhits)
    n = _LIB.tb_scan_rot(_p(m), _p(y0), float(tmax), float(eta), float(dthresh),
                         float(tskip), _p(hits), maxhits)
    if n < 0:
        n = -n - 1
    return hits[:3 * n].reshape(-1, 3)


def rotmat(theta):
    """Rotation by theta acting on the 12-vector (6 planar vectors)."""
    c, s = np.cos(theta), np.sin(theta)
    R = np.zeros((12, 12))
    for k in range(6):
        R[2 * k, 2 * k] = c;      R[2 * k, 2 * k + 1] = -s
        R[2 * k + 1, 2 * k] = s;  R[2 * k + 1, 2 * k + 1] = c
    return R


def _field(y, m):
    f = np.zeros(12)
    f[:6] = y[6:]
    for a in range(3):
        for b in range(3):
            if a == b:
                continue
            d = y[2 * b:2 * b + 2] - y[2 * a:2 * a + 2]
            f[6 + 2 * a:8 + 2 * a] += m[b] * d / np.linalg.norm(d) ** 3
    return f


def best_theta(y, y0):
    """Rotation angle that best maps y onto y0's frame."""
    z = y[0::2] + 1j * y[1::2]
    z0 = y0[0::2] + 1j * y0[1::2]
    return np.angle(np.sum(z * np.conj(z0)))


def rpo_newton(y0, T, theta, m=EQUAL, eta=ETA_FINE, iters=60, tol=1e-12,
               fix_theta=False, verbose=False):
    """Solve R(-theta) phi_T(y0) - y0 = 0.

    Unknowns are the full 12-vector, T, and (unless fixed) theta. The system is
    rank-deficient because of the translation / boost / rotation / time-shift /
    scaling symmetries, so take the minimum-norm pseudo-inverse step: it stays
    on the solution manifold nearest the seed instead of running off along a
    null direction.
    """
    y0 = np.array(y0, dtype=float)
    T = float(T)
    theta = float(theta)
    nu = 13 if fix_theta else 14
    res = np.inf
    for k in range(iters):
        yT, M = flow(y0, T, m=m, eta=eta, var=True)
        R = rotmat(-theta)
        F = R @ yT - y0
        res = np.linalg.norm(F)
        if verbose:
            print(f"  it{k:2d} |F|={res:.3e} T={T:.12f} theta={theta:.12f}")
        if res < tol:
            break
        J = np.zeros((12, nu))
        J[:, :12] = R @ M - np.eye(12)
        J[:, 12] = R @ _field(yT, m)
        if not fix_theta:
            # d/dtheta of R(-theta) y = -R(-theta+pi/2)... use the generator
            Jr = np.zeros((12, 12))
            for i in range(6):
                Jr[2 * i, 2 * i + 1] = 1.0
                Jr[2 * i + 1, 2 * i] = -1.0     # d/dtheta R(-theta)
            J[:, 13] = R @ Jr @ yT
        if k >= 12 and res > 1e-3:
            break
        dq = np.linalg.pinv(J, rcond=1e-9) @ (-F)
        step = 1.0
        for _ in range(8):
            yn = y0 + step * dq[:12]
            Tn = T + step * dq[12]
            thn = theta + (step * dq[13] if not fix_theta else 0.0)
            if Tn <= 0:
                step *= 0.5; continue
            try:
                ye, _ = flow(yn, Tn, m=m, eta=eta)
            except RuntimeError:
                step *= 0.5; continue
            rn = np.linalg.norm(rotmat(-thn) @ ye - yn)
            if rn < res:
                y0, T, theta = yn, Tn, thn
                break
            step *= 0.5
        else:
            break
    yT, M = flow(y0, T, m=m, eta=eta, var=True)
    res = np.linalg.norm(rotmat(-theta) @ yT - y0)
    return y0, T, theta, res, M


def rpo_multishoot(y0, T, theta, m=EQUAL, k=8, eta=ETA_FINE, iters=60,
                   tol=1e-11, fix_theta=False, verbose=False):
    """Multiple-shooting Newton for  R(-theta) phi_T(y0) = y0.

    Single shooting fails on long chaotic arcs: the flow map amplifies by
    orders of magnitude over one period, so the linear model is only valid in a
    tiny ball and the line search stalls. Splitting [0,T] into k segments keeps
    each Jacobian block near identity and makes the Newton step trustworthy.

    Unknowns: y_0..y_{k-1} (12 each), T, and optionally theta.
    Equations: phi_h(y_i) = y_{i+1}, and R(-theta) phi_h(y_{k-1}) = y_0.
    """
    nseg = k
    Y = np.zeros((nseg, 12))
    Y[0] = np.array(y0, dtype=float)
    h = T / nseg
    for i in range(1, nseg):
        Y[i], _ = flow(Y[i - 1], h, m=m, eta=eta)
    T = float(T)
    theta = float(theta)
    nun = 12 * nseg + (1 if fix_theta else 2)
    lam = 1e-10  # Levenberg damping, adapted below

    def residual(Y, T, theta):
        h = T / nseg
        F = np.zeros(12 * nseg)
        ends = []
        for i in range(nseg):
            ye, _ = flow(Y[i], h, m=m, eta=eta)
            ends.append(ye)
            if i < nseg - 1:
                F[12 * i:12 * i + 12] = ye - Y[i + 1]
            else:
                F[12 * i:12 * i + 12] = rotmat(-theta) @ ye - Y[0]
        return F, ends

    F, _ = residual(Y, T, theta)
    res = np.linalg.norm(F)
    for it in range(iters):
        if verbose:
            print(f"  ms it{it:2d} |F|={res:.3e} T={T:.12f} theta={theta:.12f}")
        if res < tol:
            break
        h = T / nseg
        J = np.zeros((12 * nseg, nun))
        F = np.zeros(12 * nseg)
        R = rotmat(-theta)
        Jr = np.zeros((12, 12))
        for i in range(6):
            Jr[2 * i, 2 * i + 1] = 1.0
            Jr[2 * i + 1, 2 * i] = -1.0
        for i in range(nseg):
            ye, M = flow(Y[i], h, m=m, eta=eta, var=True)
            f = _field(ye, m)
            r0, r1 = 12 * i, 12 * i + 12
            if i < nseg - 1:
                J[r0:r1, 12 * i:12 * i + 12] = M
                J[r0:r1, 12 * (i + 1):12 * (i + 1) + 12] = -np.eye(12)
                J[r0:r1, 12 * nseg] = f / nseg
                F[r0:r1] = ye - Y[i + 1]
            else:
                J[r0:r1, 12 * i:12 * i + 12] = R @ M
                J[r0:r1, 0:12] += -np.eye(12)
                J[r0:r1, 12 * nseg] = R @ f / nseg
                if not fix_theta:
                    J[r0:r1, 12 * nseg + 1] = R @ Jr @ ye
                F[r0:r1] = R @ ye - Y[0]
        res = np.linalg.norm(F)
        if res < tol:
            break
        # Damped least squares solved on the augmented matrix rather than the
        # normal equations: J is already ill-conditioned (~1e5) and forming
        # J'J would square that, capping attainable accuracy around 1e-6.
        colscale = np.maximum(np.linalg.norm(J, axis=0), 1e-12)
        # Near a periodic orbit J has a cluster of tiny-but-nonzero singular
        # values: the continuous symmetries (rotation, time-shift, scaling)
        # barely change the residual, so the plain minimum-norm step runs a long
        # way along directions that buy nothing and lands outside the region
        # where the linear model holds. Try the full Gauss-Newton step first,
        # then progressively truncated ones, backtracking on each, and keep the
        # best. Full GN wins near a solution; truncation rescues the rest.
        U, S, Vt = np.linalg.svd(J, full_matrices=False)
        best = None
        for rc in (1e-12, 1e-8, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2):
            keep = S > rc * S[0]
            if not keep.any():
                continue
            dq = Vt[keep].T @ ((U[:, keep].T @ (-F)) / S[keep])
            alpha = 1.0
            for _ in range(12):
                Yn = Y + alpha * dq[:12 * nseg].reshape(nseg, 12)
                Tn = T + alpha * dq[12 * nseg]
                thn = theta + (0.0 if fix_theta else alpha * dq[12 * nseg + 1])
                if Tn > 0:
                    try:
                        rn = np.linalg.norm(residual(Yn, Tn, thn)[0])
                    except RuntimeError:
                        rn = np.inf
                    if rn < res:
                        best = (Yn, Tn, thn, rn)
                        break
                alpha *= 0.5
            # the untruncated step is the quadratically convergent one; only
            # fall through to truncated variants if it bought nothing at all
            if best is not None:
                break
        improved = best is not None
        if improved:
            Y, T, theta, res = best
        if not improved:
            break
    F, _ = residual(Y, T, theta)
    return Y[0].copy(), T, theta, float(np.linalg.norm(F))


# --------------------------------------------- reversing-symmetry (L != 0) route

_LIB.tb_scan_sym.argtypes = [_d, _d, ct.c_double, ct.c_double, ct.c_double,
                             ct.c_double, _d, ct.c_int]
_LIB.tb_scan_sym.restype = ct.c_int


def ic_sym(x2, vy1, vy2):
    """A state in Fix(S): all three bodies on the x-axis, all velocities
    vertical. Centre of mass at the origin, total momentum zero, scale fixed
    by x1 = -1. Angular momentum is generically nonzero."""
    x1 = -1.0
    x3 = -(x1 + x2)
    vy3 = -(vy1 + vy2)
    return np.array([x1, 0.0, x2, 0.0, x3, 0.0,
                     0.0, vy1, 0.0, vy2, 0.0, vy3])


def scan_sym(y0, tmax, m=EQUAL, eta=ETA, gthresh=0.3, tskip=0.4, maxhits=400):
    """Times at which the trajectory comes back near Fix(S). Rows (tau, g)."""
    y0 = np.ascontiguousarray(y0, dtype=np.float64)
    m = np.ascontiguousarray(m, dtype=np.float64)
    hits = np.zeros(2 * maxhits)
    n = _LIB.tb_scan_sym(_p(m), _p(y0), float(tmax), float(eta), float(gthresh),
                         float(tskip), _p(hits), maxhits)
    if n < 0:
        n = -n - 1
    return hits[:2 * n].reshape(-1, 2)


def sym_residual(y_tau):
    """Distance from Fix(S), as the 4 independent components. The third body's
    y and vx follow from the centre-of-mass and momentum constraints."""
    return np.array([y_tau[1], y_tau[3], y_tau[6], y_tau[8]])


def sym_newton(x2, vy1, vy2, tau, m=EQUAL, eta=ETA_FINE, iters=25, tol=1e-13,
               verbose=False):
    """Square 4x4 Newton: drive the state at time tau back into Fix(S).

    Unknowns (x2, vy1, vy2, tau); equations y1 = y2 = vx1 = vx2 = 0 at tau.
    A hit gives an exactly periodic orbit of period 2*tau.
    """
    p = np.array([x2, vy1, vy2, tau], dtype=float)
    res = np.inf
    for k in range(iters):
        y0 = ic_sym(p[0], p[1], p[2])
        yt, M = flow(y0, p[3], m=m, eta=eta, var=True)
        F = sym_residual(yt)
        res = float(np.linalg.norm(F))
        if verbose:
            print(f"  it{k:2d} |F|={res:.3e} p={p}")
        if res < tol:
            break
        J = np.zeros((4, 4))
        for i in range(3):
            h = 1e-7 * max(1.0, abs(p[i]))
            pp = p.copy(); pp[i] += h
            pm = p.copy(); pm[i] -= h
            dy0 = (ic_sym(pp[0], pp[1], pp[2]) - ic_sym(pm[0], pm[1], pm[2])) / (2 * h)
            J[:, i] = sym_residual(M @ dy0)
        J[:, 3] = sym_residual(_field(yt, m))
        # Most grid seeds are not near any orbit. Without these cutoffs a dead
        # seed costs iters x line-search integrations - the dominant cost of
        # the whole search, by a wide margin.
        if (k >= 8 and res > 1e-4) or (k >= 15 and res > 1e-9):
            break
        # For a hierarchical configuration (tight pair, distant third body) the
        # outer body's two conditions are nearly insensitive to the parameters,
        # so J is effectively rank 2 and the exact Newton step runs off to
        # infinity along the near-null directions. Try the full step first,
        # then progressively truncated ones, backtracking on each, and take the
        # first that improves - the full step is the quadratically convergent
        # one wherever it works.
        U, S, Vt = np.linalg.svd(J)
        accepted = False
        for rc in (1e-13, 1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 1e-1):
            keep = S > rc * S[0]
            if not keep.any():
                continue
            dq = Vt[keep].T @ ((U[:, keep].T @ (-F)) / S[keep])
            alpha = 1.0
            for _ in range(18):
                pn = p + alpha * dq
                if pn[3] > 0.05:
                    try:
                        yn, _ = flow(ic_sym(pn[0], pn[1], pn[2]), pn[3], m=m, eta=eta)
                        rn = float(np.linalg.norm(sym_residual(yn)))
                    except RuntimeError:
                        rn = np.inf
                    if rn < res:
                        p = pn
                        accepted = True
                        break
                alpha *= 0.5
            if accepted:
                break
        if not accepted:
            break
    y0 = ic_sym(p[0], p[1], p[2])
    yt, _ = flow(y0, p[3], m=m, eta=eta)
    return p, float(np.linalg.norm(sym_residual(yt)))


# ---------------------------------------------------------------- topology

# On the shape sphere the syzygy (collinear) set is the equator n3 = 0, and the
# three binary-collision points sit on it at these longitudes.
COLLISION_LON = {"12": np.pi, "13": 5 * np.pi / 3, "23": np.pi / 3}


def syzygy_word(traj, m=EQUAL):
    """Free-homotopy word of the orbit in the thrice-punctured shape sphere.

    Every crossing of the equator contributes one letter, determined by which
    of the three arcs (delimited by the collision points) the crossing falls in
    and which way it goes. This word, up to cyclic permutation and inversion,
    is the standard topological label used to compare three-body orbits.

    The trajectory is treated as a closed loop: the duplicated endpoint is
    dropped and the last sample wraps to the first. Orbits in the symmetric
    slice *start* on the equator, so handling that boundary case is what makes
    the count independent of the phase at which the orbit is sampled.
    """
    n = shape_sphere(traj, m)
    if np.linalg.norm(n[-1] - n[0]) < 1e-6:
        n = n[:-1]
    N = len(n)
    lon = np.arctan2(n[:, 1], n[:, 0]) % (2 * np.pi)
    z = n[:, 2]
    # a sample sitting exactly on the equator is a boundary case; give it the
    # sign of the previous nonzero sample so the crossing is counted once
    sgn = np.sign(z)
    if np.any(sgn == 0):
        nz = np.nonzero(sgn)[0]
        if len(nz) == 0:
            return ""
        for i in range(N):
            if sgn[i] == 0:
                sgn[i] = sgn[nz[np.searchsorted(nz, i) - 1]]
    letters = []
    for i in range(N):
        j = (i + 1) % N
        if sgn[i] == sgn[j]:
            continue
        d0, d1 = abs(z[i]), abs(z[j])
        f = d0 / (d0 + d1) if (d0 + d1) > 0 else 0.5
        a0, a1 = lon[i], lon[j]
        if a1 - a0 > np.pi:
            a1 -= 2 * np.pi
        elif a0 - a1 > np.pi:
            a1 += 2 * np.pi
        ang = (a0 + f * (a1 - a0)) % (2 * np.pi)
        # arcs delimited by the collision longitudes 60, 180, 300 degrees
        if np.pi / 3 < ang <= np.pi:
            L = "a"
        elif np.pi < ang <= 5 * np.pi / 3:
            L = "b"
        else:
            L = "c"
        letters.append(L if sgn[i] > 0 else L.upper())
    return "".join(letters)


def reduce_word(wd):
    """Free reduction: cancel adjacent inverse pairs (a A -> empty)."""
    out = []
    for ch in wd:
        if out and out[-1] != ch and out[-1].lower() == ch.lower():
            out.pop()
        else:
            out.append(ch)
    return "".join(out)


def canonical_word(wd):
    """Least representative under cyclic rotation, for comparing orbits."""
    if not wd:
        return ""
    rots = [wd[i:] + wd[:i] for i in range(len(wd))]
    return min(rots)


def apply_S(y):
    """S : (x,y,vx,vy) -> (x,-y,-vx,vy), the spatial part of the reversing
    symmetry used to construct the L != 0 orbits."""
    z = np.array(y, dtype=float).copy()
    for p in range(3):
        z[2 * p + 1] *= -1.0        # y_p
        z[6 + 2 * p] *= -1.0        # vx_p
    return z


def check_symmetry(y0, T, m=EQUAL, eta=0.004, nsamp=17):
    """An S-symmetric periodic orbit must satisfy y(T - t) = S y(t) for all t.

    The Newton solve only imposes the two endpoint conditions, so this is an
    independent structural check on the whole trajectory, not a restatement of
    what was already enforced.
    """
    worst = 0.0
    for k in range(1, nsamp):
        t = T * k / nsamp
        a, _ = flow(y0, t, m=m, eta=eta)
        b, _ = flow(y0, T - t, m=m, eta=eta)
        worst = max(worst, float(np.linalg.norm(b - apply_S(a))))
    return worst


# Conventions used by Jankovic, Dmitrasinovic & Suvakov, Comput. Phys. Commun.
# 250 (2020) 107052 for the Broucke-Hadjidemetriou-Henon family: all orbits are
# rescaled to total energy E = -1/2, and angular momentum is quoted as the
# scale-invariant L_r = |L| |E|^{1/2}. Reporting in their units makes the
# numbers directly comparable with their Fig. 2 and tables.
def bhh_units(y0, T, m=EQUAL):
    E = abs(energy(y0, m))
    L = abs(angmom(y0, m))
    Tinv = T * E ** 1.5          # scale invariant
    Linv = L * E ** 0.5          # scale invariant
    half = 0.5
    return dict(T_Ehalf=Tinv / half ** 1.5, L_Ehalf=Linv / half ** 0.5,
                T_inv=Tinv, L_inv=Linv)


def continue_in_L(x2, vy1, vy2, tau, steps=60, m=EQUAL):
    """Follow the family away from a found orbit by nudging it and re-solving.

    Henon's first theorem says every zero-angular-momentum periodic orbit sits
    at the end of a one-parameter family with L != 0. So the sharpest question
    to ask of a new L != 0 orbit is whether its family reaches L = 0 — if it
    does, the orbit is the continuation of some already-known L = 0 solution;
    if the family turns around or terminates first, it is not.

    Returns the list of (L, T, Ts) actually reached along the branch.
    """
    p = np.array([x2, vy1, vy2, tau], dtype=float)
    track = []
    L0 = angmom(ic_sym(*p[:3]), m)
    for i in range(steps):
        y0 = ic_sym(p[0], p[1], p[2])
        L = angmom(y0, m)
        track.append((float(L), float(2 * p[3]),
                      float(scale_invariant_period(y0, 2 * p[3], m))))
        if abs(L) < 1e-4:
            break
        # push x2 in the direction that reduces |L|, then let Newton restore
        # periodicity; the family is one-dimensional so it follows along
        for trial in (0.004, 0.002, 0.001, 0.0005):
            for sgn in (-1.0, 1.0):
                q = p.copy()
                q[0] += sgn * trial * np.sign(L0)
                try:
                    qn, res = sym_newton(q[0], q[1], q[2], q[3], m=m, iters=25)
                except Exception:
                    continue
                if res < 1e-12:
                    Ln = angmom(ic_sym(qn[0], qn[1], qn[2]), m)
                    if abs(Ln) < abs(L) - 1e-9:
                        p = qn
                        break
            else:
                continue
            break
        else:
            break
    return track


# indices of the four independent Fix(S) conditions in the 12-vector:
# y1, y2, vx1, vx2  (the third body's follow from centre of mass and momentum)
SYM_ROWS = np.array([1, 3, 6, 8])


def sym_multishoot(x2, vy1, vy2, tau, m=EQUAL, k=None, eta=ETA_FINE,
                   iters=40, tol=1e-13, verbose=False):
    """Multiple-shooting version of the Fix(S) return condition.

    Single shooting stalls for tau beyond a few time units: the flow map
    amplifies enough over one arc that the linear model is valid only in a
    tiny ball, so the line search cannot make progress. Splitting [0, tau]
    into k arcs keeps every Jacobian block near identity.

    Unknowns: (x2, vy1, vy2), the k-1 interior points, and tau.
    Equations: continuity across each arc, plus the four Fix(S) conditions at
    tau. The system is square, which is the whole advantage of this slice.
    """
    if k is None:
        k = max(1, int(round(tau / 1.5)))
    p = np.array([x2, vy1, vy2], dtype=float)
    tau = float(tau)
    Y = np.zeros((k, 12))
    Y[0] = ic_sym(*p)
    h = tau / k
    for i in range(1, k):
        Y[i], _ = flow(Y[i - 1], h, m=m, eta=eta)
    nun = 3 + 12 * (k - 1) + 1
    neq = 12 * (k - 1) + 4

    def residual(p, Y, tau):
        h = tau / k
        F = np.zeros(neq)
        Y = Y.copy()
        Y[0] = ic_sym(*p)
        for i in range(k):
            ye, _ = flow(Y[i], h, m=m, eta=eta)
            if i < k - 1:
                F[12 * i:12 * i + 12] = ye - Y[i + 1]
            else:
                F[12 * (k - 1):] = ye[SYM_ROWS]
        return F

    F = residual(p, Y, tau)
    res = float(np.linalg.norm(F))
    for it in range(iters):
        if verbose:
            print(f"  ms it{it:2d} |F|={res:.3e} tau={tau:.10f}")
        if res < tol:
            break
        h = tau / k
        J = np.zeros((neq, nun))
        F = np.zeros(neq)
        Y[0] = ic_sym(*p)
        # d(initial state)/d(x2, vy1, vy2), by central differences on a cheap
        # closed-form map
        D0 = np.zeros((12, 3))
        for j in range(3):
            d = 1e-7 * max(1.0, abs(p[j]))
            pp = p.copy(); pp[j] += d
            pm = p.copy(); pm[j] -= d
            D0[:, j] = (ic_sym(*pp) - ic_sym(*pm)) / (2 * d)
        for i in range(k):
            ye, M = flow(Y[i], h, m=m, eta=eta, var=True)
            f = _field(ye, m)
            if i < k - 1:
                r0 = 12 * i
                if i == 0:
                    J[r0:r0 + 12, 0:3] = M @ D0
                else:
                    c = 3 + 12 * (i - 1)
                    J[r0:r0 + 12, c:c + 12] = M
                c1 = 3 + 12 * i
                J[r0:r0 + 12, c1:c1 + 12] += -np.eye(12)
                J[r0:r0 + 12, nun - 1] = f / k
                F[r0:r0 + 12] = ye - Y[i + 1]
            else:
                r0 = 12 * (k - 1)
                if i == 0:
                    J[r0:, 0:3] = (M @ D0)[SYM_ROWS]
                else:
                    c = 3 + 12 * (i - 1)
                    J[r0:, c:c + 12] = M[SYM_ROWS]
                J[r0:, nun - 1] = f[SYM_ROWS] / k
                F[r0:] = ye[SYM_ROWS]
        res = float(np.linalg.norm(F))
        if res < tol:
            break
        try:
            dq = np.linalg.lstsq(J, -F, rcond=None)[0]
        except np.linalg.LinAlgError:
            break
        alpha = 1.0
        for _ in range(14):
            pn = p + alpha * dq[:3]
            Yn = Y.copy()
            if k > 1:
                Yn[1:] = Y[1:] + alpha * dq[3:3 + 12 * (k - 1)].reshape(k - 1, 12)
            tn = tau + alpha * dq[nun - 1]
            if tn > 0.05:
                try:
                    rn = float(np.linalg.norm(residual(pn, Yn, tn)))
                except RuntimeError:
                    rn = np.inf
                if rn < res:
                    p, Y, tau, res = pn, Yn, tn, rn
                    break
            alpha *= 0.5
        else:
            break
    # the answer is only meaningful as a genuine single-shot orbit, so report
    # the residual of the undivided trajectory, not of the multiple-shooting system
    yt, _ = flow(ic_sym(*p), tau, m=m, eta=eta)
    return np.array([p[0], p[1], p[2], tau]), float(np.linalg.norm(yt[SYM_ROWS]))


def cyclic_reduce(wd):
    """Freely and cyclically reduce a syzygy word.

    The topological invariant of a closed orbit is the *conjugacy class* of a
    freely reduced word. A pair like 'Aa' means the shape-sphere curve dipped
    across the equator and came straight back through the same arc — a grazing
    crossing that is homotopically trivial and must cancel. Because the orbit
    is a loop, the first and last letters can cancel too.

    Skipping this step misclassifies orbits badly: 'AaAbAbAb' looks like a new
    topology but is just 'AbAbAb', a plain BHH satellite.
    """
    w = reduce_word(wd)
    while len(w) >= 2 and w[0] != w[-1] and w[0].lower() == w[-1].lower():
        w = reduce_word(w[1:-1])
    return w


def sym_jacobian(p, m=EQUAL, eta=0.004):
    """The 4x4 Jacobian of the Fix(S) conditions w.r.t. (x2, vy1, vy2, tau)."""
    y0 = ic_sym(p[0], p[1], p[2])
    yt, M = flow(y0, p[3], m=m, eta=eta, var=True)
    J = np.zeros((4, 4))
    for i in range(3):
        h = 1e-7 * max(1.0, abs(p[i]))
        pp = np.array(p, float); pp[i] += h
        pm = np.array(p, float); pm[i] -= h
        dy0 = (ic_sym(*pp[:3]) - ic_sym(*pm[:3])) / (2 * h)
        J[:, i] = sym_residual(M @ dy0)
    J[:, 3] = sym_residual(_field(yt, m))
    return J, sym_residual(yt)


def continue_family(p0, m=EQUAL, ds=0.01, steps=40, direction=1.0, eta=0.004):
    """Pseudo-arclength continuation along the family through a found orbit.

    The 4x4 system looks square, but by the cylinder theorem periodic orbits
    come in one-parameter families, so the Jacobian is rank 3 at a solution and
    there is a null direction to walk along. Stepping along it and re-solving
    traces the family. The point of doing this is Henon's first theorem: if the
    branch reaches L = 0, the orbit is the continuation of an already-known
    zero-angular-momentum solution rather than something separate.
    """
    p = np.array(p0, dtype=float)
    track = []
    prev = None
    for _ in range(steps):
        y0 = ic_sym(p[0], p[1], p[2])
        L = angmom(y0, m)
        E = energy(y0, m)
        track.append((float(L), float(E), float(2 * p[3])))
        J, _ = sym_jacobian(p, m=m, eta=eta)
        U, S, Vt = np.linalg.svd(J)
        v = Vt[-1]                       # null direction (smallest singular value)
        if prev is not None and np.dot(v, prev) < 0:
            v = -v                       # keep walking the same way
        prev = v
        q = p + direction * ds * v
        try:
            qn, res = sym_newton(q[0], q[1], q[2], q[3], m=m, eta=eta,
                                 iters=20, tol=1e-13)
        except Exception:
            break
        if not np.isfinite(res) or res > 1e-11:
            break
        if abs(qn[3]) < 0.1:
            break
        p = qn
    return track


def word_invariant(wd):
    """Canonical form of a syzygy word under everything that is not physical.

    The letters a/b/c name the three arcs of the equator, which depend on how
    the bodies happen to be labelled; swapping two bodies permutes them. The
    orbit can also be traversed backwards, which reverses the word and inverts
    every letter. None of that changes the orbit. So the real topological
    invariant is the minimum over all 6 relabellings, both traversal
    directions, and all cyclic rotations.
    """
    import itertools
    if not wd:
        return ""
    best = None
    for perm in itertools.permutations("abc"):
        m = dict(zip("abc", perm))
        m.update({k.upper(): v.upper() for k, v in zip("abc", perm)})
        w = "".join(m[ch] for ch in wd)
        for v in (w, "".join(c.swapcase() for c in reversed(w))):
            v = cyclic_reduce(v)
            for r in range(len(v)):
                cand = v[r:] + v[:r]
                if best is None or cand < best:
                    best = cand
    return best
