# The 3-parameter scan failed, and why

The 169,136-point sweep of the (x2, vy1, vy2) slice produced 1,450,024
near-returns to Fix(S) and **not one of them refined to an orbit**. The reason
is worth writing down, because it is the single most important constraint on
this whole problem and it is not obvious up front.

## The solver was not at fault
Checked directly against a solution I can write down in closed form. Euler's
collinear configuration — three equal masses at x = -1, 0, +1 rotating rigidly
with omega = sqrt(1.25) — lies exactly in this slice, at
`ic_sym(0, -sqrt(1.25), 0)`, with tau = pi/omega:

    Fix(S) residual at the exact tau : 1.04e-13
    closure over the full period     : 3.85e-13
    Newton from the exact point      : 7.25e-15
    Newton from a 0.01 perturbation  : 3.11e-14  (converged to a *different*,
                                                  genuine nearby orbit)

So the integrator, the Fix(S) condition and the Newton solver are all correct,
and the basin of convergence is wide — order 1e-2 in parameter space.

## Two things poisoned the seed ranking
**Near-collision configurations.** With x1 = -1 and x3 = -(x1 + x2), binary
collisions sit at x2 = -1, 0.5, 2. Points near those have a tight pair, an
energy like E = -9.65, and a fast-spinning binary that throws off a dense
forest of very sharp, very deep near-returns. Ranking seeds by depth selected
those almost exclusively — the deepest seed in the whole scan had
minsep = 0.011. Filtering on initial separations removes the class for free.

**Hierarchical configurations.** These are worse, because they are not junk —
the BHH family itself is hierarchical — but the 4x4 Jacobian for a tight
pair plus a distant third body is effectively rank 2: the outer body's two
conditions barely respond to the parameters. Measured singular values at such
a seed: `3.3e4, 63, 1.9e-5, 5e-6`. The exact Newton step is then ~1e2 in
parameter space and the line search cannot rescue it. Fixed by taking the step
through a truncated SVD, but the deeper issue remains: a shallow near-return in
a hierarchical region usually is *not* near an exact orbit. The fast binary
re-enters Fix(S) constantly while the slow outer body only approximately does,
and fixing that means shifting the period ratio — a large move.

## The binding constraint is resolution
After filtering to balanced, collisionless configurations, the deepest
near-return anywhere in 1.45M hits was g = 2.6e-3, and those still did not
refine. Grid spacing was dx2 = 0.033, dvy = 0.046. Newton needs to start within
roughly 1e-2, and it needs a *genuine* dip, not a shallow one.

The arithmetic is unforgiving: usable spacing is ~1e-3 per axis, so a
3-dimensional sweep is ~1e9 points. That is exactly why the published searches
fix L and scan two-dimensional slices at 1000 x 1000 — and why Jankovic et al.
say a full sweep of the subspace "would last too long to be practically
implemented". I had read that sentence as a statement about their compute
budget. It is a statement about dimension.

## The fix
For x1 = -1, x3 = -(x1 + x2), vy3 = -(vy1 + vy2), angular momentum is exactly

    L = (x2 - 2) vy1 + (2 x2 - 1) vy2

(verified against the general formula to 10 digits). Fixing L therefore
determines vy2 from (x2, vy1), leaving a 2-D slice that can be scanned at
700 x 700 over a *wide* range rather than the narrow windows near known
progenitors that the published searches used.

Validation anchor: at L = 2 sqrt(1.25), Euler's solution sits in the slice at
(x2, vy1) = (0, -sqrt(1.25)) — so that scan has a known answer inside it, and
finding it is a test of the whole fine-scan pipeline end to end.
