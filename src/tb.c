/* tb.c — planar three-body core: high-order integrator, variational equations,
 * return-proximity scanning.
 *
 * Units: G = 1. Masses passed in explicitly.
 * State layout y[12] = (x1,y1, x2,y2, x3,y3, vx1,vy1, vx2,vy2, vx3,vy3)
 * Variational block (optional) appended row-major: M[i][j] = dy_i(t)/dy_j(0)
 *   stored at y[12 + i*12 + j].
 *
 * Integrator: Gauss-Legendre implicit Runge-Kutta, s stages -> order 2s.
 * Symmetric, symplectic, A-stable. Coefficients computed at runtime to
 * machine precision (Legendre roots by Newton + Vandermonde solve), so there
 * are no hand-copied Butcher tables to get wrong.
 * Step size follows the local two-body free-fall timescale, which is what
 * keeps close encounters accurate.
 */

#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>

#define NB 3
#define NS 12
#define NV 144
#define NTOT 156
#define MAXS 8

/* ---------------------------------------------------------------- Legendre */

static void legendre(int n, double x, double *p, double *dp) {
    double p0 = 1.0, p1 = x;
    if (n == 0) { *p = 1.0; *dp = 0.0; return; }
    for (int k = 2; k <= n; k++) {
        double p2 = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
        p0 = p1; p1 = p2;
    }
    *p = p1;
    *dp = n * (x * p1 - p0) / (x * x - 1.0);
}

typedef struct {
    int s;
    double c[MAXS], b[MAXS], A[MAXS][MAXS];
} GL;

static void gl_init(GL *g, int s) {
    g->s = s;
    double x[MAXS], w[MAXS];
    for (int i = 0; i < s; i++) {
        double xi = cos(M_PI * (i + 0.75) / (s + 0.5)); /* Chebyshev-ish guess */
        for (int it = 0; it < 100; it++) {
            double p, dp;
            legendre(s, xi, &p, &dp);
            double d = -p / dp;
            xi += d;
            if (fabs(d) < 1e-16) break;
        }
        double p, dp;
        legendre(s, xi, &p, &dp);
        x[i] = xi;
        w[i] = 2.0 / ((1.0 - xi * xi) * dp * dp);
    }
    /* map [-1,1] -> [0,1], sort ascending */
    for (int i = 0; i < s; i++) { g->c[i] = 0.5 * (x[i] + 1.0); g->b[i] = 0.5 * w[i]; }
    for (int i = 0; i < s; i++)
        for (int j = i + 1; j < s; j++)
            if (g->c[j] < g->c[i]) {
                double t = g->c[i]; g->c[i] = g->c[j]; g->c[j] = t;
                t = g->b[i]; g->b[i] = g->b[j]; g->b[j] = t;
            }
    /* A: sum_j A_ij c_j^{k-1} = c_i^k / k,  k = 1..s   (Vandermonde per row) */
    for (int i = 0; i < s; i++) {
        double M[MAXS][MAXS + 1];
        for (int k = 0; k < s; k++) {
            for (int j = 0; j < s; j++) M[k][j] = pow(g->c[j], (double)k);
            M[k][s] = pow(g->c[i], (double)(k + 1)) / (k + 1.0);
        }
        /* gaussian elimination with partial pivoting */
        for (int k = 0; k < s; k++) {
            int piv = k;
            for (int r = k + 1; r < s; r++) if (fabs(M[r][k]) > fabs(M[piv][k])) piv = r;
            if (piv != k) for (int cc = k; cc <= s; cc++) { double t = M[k][cc]; M[k][cc] = M[piv][cc]; M[piv][cc] = t; }
            for (int r = k + 1; r < s; r++) {
                double f = M[r][k] / M[k][k];
                for (int cc = k; cc <= s; cc++) M[r][cc] -= f * M[k][cc];
            }
        }
        for (int k = s - 1; k >= 0; k--) {
            double sum = M[k][s];
            for (int j = k + 1; j < s; j++) sum -= M[k][j] * g->A[i][j];
            g->A[i][k] = sum / M[k][k];
        }
    }
}

/* ------------------------------------------------------------- derivatives */

/* n = NS (state only) or NTOT (state + 12x12 variational) */
static void deriv(const double *m, const double *y, double *dy, int n) {
    for (int i = 0; i < 6; i++) dy[i] = y[6 + i];
    for (int i = 0; i < 6; i++) dy[6 + i] = 0.0;

    double B[6][6];
    int withvar = (n == NTOT);
    if (withvar) memset(B, 0, sizeof(B));

    for (int p = 0; p < NB; p++) {
        for (int q = 0; q < NB; q++) {
            if (p == q) continue;
            double dx = y[2 * q] - y[2 * p];
            double dyy = y[2 * q + 1] - y[2 * p + 1];
            double d2 = dx * dx + dyy * dyy;
            double d = sqrt(d2);
            double d3 = d2 * d;
            double gm = m[q] / d3;
            dy[6 + 2 * p] += gm * dx;
            dy[6 + 2 * p + 1] += gm * dyy;
            if (withvar) {
                double d5 = d3 * d2;
                double e[2] = {dx, dyy};
                for (int a = 0; a < 2; a++)
                    for (int bb = 0; bb < 2; bb++) {
                        double t = m[q] * ((a == bb ? 1.0 / d3 : 0.0) - 3.0 * e[a] * e[bb] / d5);
                        B[2 * p + a][2 * q + bb] += t;
                        B[2 * p + a][2 * p + bb] -= t;
                    }
            }
        }
    }
    if (!withvar) return;

    /* dM/dt = [[0,I],[B,0]] M */
    const double *M = y + NS;
    double *dM = dy + NS;
    for (int i = 0; i < 6; i++)
        for (int j = 0; j < NS; j++)
            dM[i * NS + j] = M[(6 + i) * NS + j];
    for (int i = 0; i < 6; i++) {
        for (int j = 0; j < NS; j++) {
            double s = 0.0;
            for (int k = 0; k < 6; k++) s += B[i][k] * M[k * NS + j];
            dM[(6 + i) * NS + j] = s;
        }
    }
}

/* --------------------------------------------------------------- integrate */

static double timescale(const double *m, const double *y) {
    double tmin = 1e300;
    for (int p = 0; p < NB; p++)
        for (int q = p + 1; q < NB; q++) {
            double dx = y[2 * q] - y[2 * p], dyy = y[2 * q + 1] - y[2 * p + 1];
            double d = sqrt(dx * dx + dyy * dyy);
            double t = sqrt(d * d * d / (m[p] + m[q]));
            if (t < tmin) tmin = t;
        }
    return tmin;
}

/* one GL step, fixed-point iteration on stages. returns 0 on success */
static int gl_step2(const GL *g, const double *m, double *y, double h, int n, double ftol) {
    static __thread double Y[MAXS][NTOT], F[MAXS][NTOT], f0[NTOT];
    int s = g->s;
    /* predictor: first-order extrapolation along the field, which typically
     * halves the number of fixed-point sweeps compared with Y_i = y */
    deriv(m, y, f0, n);
    for (int i = 0; i < s; i++)
        for (int k = 0; k < n; k++) Y[i][k] = y[k] + h * g->c[i] * f0[k];
    int ok = 0;
    for (int it = 0; it < 60; it++) {
        double err = 0.0;
        for (int i = 0; i < s; i++) deriv(m, Y[i], F[i], n);
        for (int i = 0; i < s; i++) {
            for (int k = 0; k < n; k++) {
                double acc = 0.0;
                for (int j = 0; j < s; j++) acc += g->A[i][j] * F[j][k];
                double nv = y[k] + h * acc;
                double e = fabs(nv - Y[i][k]);
                if (e > err) err = e;
                Y[i][k] = nv;
            }
        }
        if (err < ftol) { ok = 1; break; }
    }
    if (!ok) return 1;
    for (int i = 0; i < s; i++) deriv(m, Y[i], F[i], n);
    for (int k = 0; k < n; k++) {
        double acc = 0.0;
        for (int i = 0; i < s; i++) acc += g->b[i] * F[i][k];
        y[k] += h * acc;
    }
    return 0;
}

static int gl_step(const GL *g, const double *m, double *y, double h, int n) {
    return gl_step2(g, m, y, h, n, 1e-15);
}

static GL g_gl;
static GL g_gl_scan;
static int g_gl_scan_ready = 0;
static int g_gl_ready = 0;
static void ensure_gl(int s) {
    if (!g_gl_ready || g_gl.s != s) { gl_init(&g_gl, s); g_gl_ready = 1; }
}

/* Integrate y (length n) from 0 to T. eta = step / local timescale.
 * Returns number of steps, or -1 on failure. */
int tb_flow(const double *m, const double *y0, double T, double eta, int withvar, double *yout) {
    int n = withvar ? NTOT : NS;
    ensure_gl(6);
    double y[NTOT];
    memcpy(y, y0, NS * sizeof(double));
    if (withvar) {
        memset(y + NS, 0, NV * sizeof(double));
        for (int i = 0; i < NS; i++) y[NS + i * NS + i] = 1.0;
    }
    double t = 0.0;
    long steps = 0;
    while (t < T) {
        double h = eta * timescale(m, y);
        if (t + h > T) h = T - t;
        if (h <= 0) break;
        int tries = 0;
        while (gl_step(&g_gl, m, y, h, n)) {
            h *= 0.5; tries++;
            if (tries > 40) return -1;
        }
        t += h;
        if (++steps > 20000000L) return -1;
    }
    memcpy(yout, y, n * sizeof(double));
    return (int)(steps > 2000000000L ? 2000000000L : steps);
}

/* ------------------------------------------------------------------ energy */

double tb_energy(const double *m, const double *y) {
    double E = 0.0;
    for (int p = 0; p < NB; p++)
        E += 0.5 * m[p] * (y[6 + 2 * p] * y[6 + 2 * p] + y[6 + 2 * p + 1] * y[6 + 2 * p + 1]);
    for (int p = 0; p < NB; p++)
        for (int q = p + 1; q < NB; q++) {
            double dx = y[2 * q] - y[2 * p], dyy = y[2 * q + 1] - y[2 * p + 1];
            E -= m[p] * m[q] / sqrt(dx * dx + dyy * dyy);
        }
    return E;
}

double tb_angmom(const double *m, const double *y) {
    double L = 0.0;
    for (int p = 0; p < NB; p++)
        L += m[p] * (y[2 * p] * y[6 + 2 * p + 1] - y[2 * p + 1] * y[6 + 2 * p]);
    return L;
}


/* Refine a sampled local minimum by fitting a parabola in a LOCAL time
 * coordinate. Fitting in absolute time is catastrophic: with t ~ 30 and steps
 * ~1e-2 the Lagrange coefficients scale like t^3/h^3 ~ 1e10 while the vertex
 * value is their difference, ~1e-3, so every significant digit cancels away.
 * Shifting the origin to the middle sample removes the cancellation entirely. */
static void parabola_min(double t0, double f0, double t1, double f1,
                         double t2, double f2, double *tstar, double *fstar) {
    double s0 = t0 - t1, s2 = t2 - t1;
    double den = s0 * s2 * (s0 - s2);
    *tstar = t1;
    *fstar = f1;
    if (fabs(den) < 1e-300) return;
    double a = ((f0 - f1) * s2 - (f2 - f1) * s0) / den;
    double b = ((f0 - f1) * s2 * s2 - (f2 - f1) * s0 * s0) / (-den);
    if (!(a > 0.0)) return;
    double ss = -b / (2.0 * a);
    if (ss <= s0 || ss >= s2) return;
    *tstar = t1 + ss;
    /* Report the *sampled* minimum, not the parabola's vertex value. Near a
     * real orbit the true minimum is ~0 while f1 ~ a*h^2, so the vertex value
     * is the difference of two nearly equal numbers and comes out negative as
     * often as not. f1 is a rigorous upper bound and never lies; the driver
     * re-evaluates the handful of surviving candidates exactly. */
}

/* ------------------------------------------------------- return-proximity scan */

static double dist12sq(const double *a, const double *b) {
    double s = 0.0;
    for (int i = 0; i < NS; i++) { double d = a[i] - b[i]; s += d * d; }
    return s;
}

/* Integrate to tmax, record local minima of |y(t)-y(0)| below dthresh.
 * hits: pairs (t, d). Returns count. */
int tb_scan(const double *m, const double *y0, double tmax, double eta,
            double dthresh, double tskip, double *hits, int maxhits) {
    if (!g_gl_scan_ready) { gl_init(&g_gl_scan, 4); g_gl_scan_ready = 1; }
    const GL *gs = &g_gl_scan;
    double y[NS];
    memcpy(y, y0, NS * sizeof(double));
    double t = 0.0;
    double dm2 = 1e300, dm1 = 1e300, tm2 = 0, tm1 = 0;
    int nh = 0;
    long steps = 0;
    while (t < tmax) {
        double h = eta * timescale(m, y);
        if (t + h > tmax) h = tmax - t;
        if (h <= 0) break;
        int tries = 0;
        while (gl_step2(gs, m, y, h, NS, 1e-13)) {
            h *= 0.5; tries++;
            if (tries > 40) return -nh - 1;
        }
        t += h;
        if (++steps > 5000000L) break;
        /* abort on escape: most of the initial-condition plane ejects a body,
         * and those trajectories can never return near y0 */
        {
            double maxsep = 0.0;
            for (int p = 0; p < NB; p++)
                for (int q = p + 1; q < NB; q++) {
                    double dx = y[2 * q] - y[2 * p], dyy = y[2 * q + 1] - y[2 * p + 1];
                    double dd = dx * dx + dyy * dyy;
                    if (dd > maxsep) maxsep = dd;
                }
            if (maxsep > 225.0) break;  /* 15^2 */
        }
        double d = dist12sq(y, y0);
        if (dm1 < dm2 && dm1 < d && dm1 < dthresh * dthresh && tm1 > tskip) {
            /* parabolic refinement through (tm2,dm2),(tm1,dm1),(t,d) */
            double tstar, dstar;
            parabola_min(tm2, dm2, tm1, dm1, t, d, &tstar, &dstar);
            if (nh < maxhits) { hits[2 * nh] = tstar; hits[2 * nh + 1] = sqrt(dstar); nh++; }
            else break;
        }
        dm2 = dm1; tm2 = tm1;
        dm1 = d; tm1 = t;
    }
    return nh;
}

/* Sample the trajectory at nsamp equally spaced times in [0,T] into out[nsamp*12] */
int tb_sample(const double *m, const double *y0, double T, double eta, int nsamp, double *out) {
    ensure_gl(6);
    double y[NS];
    memcpy(y, y0, NS * sizeof(double));
    double t = 0.0;
    int k = 0;
    memcpy(out, y, NS * sizeof(double)); k = 1;
    while (k < nsamp) {
        double tnext = T * (double)k / (double)(nsamp - 1);
        while (t < tnext) {
            double h = eta * timescale(m, y);
            if (t + h > tnext) h = tnext - t;
            if (h <= 0) break;
            int tries = 0;
            while (gl_step(&g_gl, m, y, h, NS)) { h *= 0.5; if (++tries > 40) return -1; }
            t += h;
        }
        memcpy(out + k * NS, y, NS * sizeof(double));
        k++;
    }
    return k;
}

/* smallest pairwise separation over [0,T] */
double tb_minsep(const double *m, const double *y0, double T, double eta) {
    ensure_gl(6);
    double y[NS];
    memcpy(y, y0, NS * sizeof(double));
    double t = 0.0, best = 1e300;
    while (t < T) {
        double h = eta * timescale(m, y);
        if (t + h > T) h = T - t;
        if (h <= 0) break;
        int tries = 0;
        while (gl_step(&g_gl, m, y, h, NS)) { h *= 0.5; if (++tries > 40) return -1; }
        t += h;
        for (int p = 0; p < NB; p++)
            for (int q = p + 1; q < NB; q++) {
                double dx = y[2 * q] - y[2 * p], dyy = y[2 * q + 1] - y[2 * p + 1];
                double d = sqrt(dx * dx + dyy * dyy);
                if (d < best) best = d;
            }
    }
    return best;
}

/* ------------------------------------------------- relative-periodic scanning
 *
 * With L != 0 an orbit that closes in shape returns rotated, so the plain
 * return distance never gets small. Minimise over the rotation angle instead:
 * writing the 6 planar vectors of the state as complex z_k,
 *   min_Theta |e^{-i Theta} z - z0|^2 = |z|^2 + |z0|^2 - 2 |sum_k z_k conj(z0_k)|
 * attained at Theta = arg(sum_k z_k conj(z0_k)).
 */
static double dist_rot(const double *y, const double *y0, double *theta) {
    double sr = 0.0, si = 0.0, n = 0.0, n0 = 0.0;
    for (int k = 0; k < 6; k++) {
        double a = y[2 * k], b = y[2 * k + 1];
        double c = y0[2 * k], d = y0[2 * k + 1];
        sr += a * c + b * d;      /* Re( z * conj(z0) ) */
        si += b * c - a * d;      /* Im( z * conj(z0) ) */
        n += a * a + b * b;
        n0 += c * c + d * d;
    }
    double mag = sqrt(sr * sr + si * si);
    if (theta) *theta = atan2(si, sr);
    double v = n + n0 - 2.0 * mag;
    return v > 0 ? v : 0.0;       /* squared distance */
}

/* hits are triples (t, d, theta) */
int tb_scan_rot(const double *m, const double *y0, double tmax, double eta,
                double dthresh, double tskip, double *hits, int maxhits) {
    if (!g_gl_scan_ready) { gl_init(&g_gl_scan, 4); g_gl_scan_ready = 1; }
    const GL *gs = &g_gl_scan;
    double y[NS];
    memcpy(y, y0, NS * sizeof(double));
    double t = 0.0;
    double dm2 = 1e300, dm1 = 1e300, tm2 = 0, tm1 = 0, thm1 = 0;
    int nh = 0;
    long steps = 0;
    while (t < tmax) {
        double h = eta * timescale(m, y);
        if (t + h > tmax) h = tmax - t;
        if (h <= 0) break;
        int tries = 0;
        while (gl_step2(gs, m, y, h, NS, 1e-13)) {
            h *= 0.5; tries++;
            if (tries > 40) return -nh - 1;
        }
        t += h;
        if (++steps > 5000000L) break;
        {
            double maxsep = 0.0;
            for (int p = 0; p < NB; p++)
                for (int q = p + 1; q < NB; q++) {
                    double dx = y[2 * q] - y[2 * p], dyy = y[2 * q + 1] - y[2 * p + 1];
                    double dd = dx * dx + dyy * dyy;
                    if (dd > maxsep) maxsep = dd;
                }
            if (maxsep > 225.0) break;
        }
        double th;
        double d = dist_rot(y, y0, &th);
        if (dm1 < dm2 && dm1 < d && dm1 < dthresh * dthresh && tm1 > tskip) {
            double tstar, dstar;
            parabola_min(tm2, dm2, tm1, dm1, t, d, &tstar, &dstar);
            if (nh < maxhits) {
                hits[3 * nh] = tstar;
                hits[3 * nh + 1] = sqrt(dstar);
                hits[3 * nh + 2] = thm1;
                nh++;
            } else break;
        }
        dm2 = dm1; tm2 = tm1;
        dm1 = d; tm1 = t; thm1 = th;
    }
    return nh;
}

/* --------------------------------------------- reversing-symmetry section
 *
 * S : (x,y,vx,vy) -> (x,-y,-vx,vy) composed with time reversal is a reversing
 * symmetry of the flow that PRESERVES angular momentum. Its fixed set is
 * "all bodies on the x-axis, all velocities vertical". A trajectory starting
 * in Fix(S) that returns to Fix(S) at time tau is exactly periodic with
 * period 2*tau. Track g(t)^2 = sum y_i^2 + sum vx_i^2 and report its minima.
 */
static double gsym(const double *y) {
    double s = 0.0;
    for (int p = 0; p < NB; p++) {
        s += y[2 * p + 1] * y[2 * p + 1];   /* y_p   */
        s += y[6 + 2 * p] * y[6 + 2 * p];   /* vx_p  */
    }
    return s;
}

/* hits are pairs (tau, g) */
int tb_scan_sym(const double *m, const double *y0, double tmax, double eta,
                double gthresh, double tskip, double *hits, int maxhits) {
    if (!g_gl_scan_ready) { gl_init(&g_gl_scan, 4); g_gl_scan_ready = 1; }
    const GL *gs = &g_gl_scan;
    double y[NS];
    memcpy(y, y0, NS * sizeof(double));
    double t = 0.0;
    double dm2 = 1e300, dm1 = 1e300, tm2 = 0, tm1 = 0;
    int nh = 0;
    long steps = 0;
    while (t < tmax) {
        double h = eta * timescale(m, y);
        if (t + h > tmax) h = tmax - t;
        if (h <= 0) break;
        int tries = 0;
        while (gl_step2(gs, m, y, h, NS, 1e-13)) {
            h *= 0.5; tries++;
            if (tries > 40) return -nh - 1;
        }
        t += h;
        if (++steps > 5000000L) break;
        {
            double maxsep = 0.0;
            for (int p = 0; p < NB; p++)
                for (int q = p + 1; q < NB; q++) {
                    double dx = y[2 * q] - y[2 * p], dyy = y[2 * q + 1] - y[2 * p + 1];
                    double dd = dx * dx + dyy * dyy;
                    if (dd > maxsep) maxsep = dd;
                }
            if (maxsep > 225.0) break;
        }
        double d = gsym(y);
        if (dm1 < dm2 && dm1 < d && dm1 < gthresh * gthresh && tm1 > tskip) {
            double tstar, dstar;
            parabola_min(tm2, dm2, tm1, dm1, t, d, &tstar, &dstar);
            if (nh < maxhits) { hits[2 * nh] = tstar; hits[2 * nh + 1] = sqrt(dstar); nh++; }
            else break;
        }
        dm2 = dm1; tm2 = tm1;
        dm1 = d; tm1 = t;
    }
    return nh;
}
