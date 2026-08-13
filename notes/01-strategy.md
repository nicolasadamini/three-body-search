# Strategy

## Goal
Find a periodic solution of the Newtonian three-body problem that is (a) verified
to machine precision and (b) not simply a re-derivation of a catalogued orbit.

## Where NOT to look
The equal-mass, zero-angular-momentum planar case is exhaustively mined:

- Chenciner & Montgomery 2000 — figure-eight.
- Suvakov & Dmitrasinovic 2013 — 13 new families from the collinear "Euler slice"
  r = (-1,0),(1,0),(0,0), v1 = v2 = (vx,vy), v3 = -2 v1. That slice has P = 0 and L = 0.
- Li & Liao 2017/2018 — 695, then 1349 families in that same slice.
- Li & Liao 2019 — 30000+ free-fall (zero initial velocity) orbits.

Anything found by scanning that 2-parameter slice is almost certainly already
in one of those catalogues. I use it only to validate the pipeline end-to-end.

## Where TO look: L != 0
Essentially every large catalogue restricts to L = 0, because L = 0 makes
inertial-frame periodicity easy to hit. With L != 0 a generic orbit that closes
in shape does *not* close in the inertial frame: it comes back rotated.

Formally, let R(T) be rotation by T about the centre of mass. Look for
**relative periodic orbits** (RPOs):

    phi_T(y0) = R(Theta) y0

The flow is equivariant under rotation, so iterating gives

    phi_{qT}(y0) = R(q Theta) y0

Therefore if the *rotation number* nu = Theta / 2pi is rational, nu = p/q, the
orbit closes exactly in the inertial frame with period q*T. Not approximately —
exactly, as an identity of the flow.

RPOs form a 2-parameter family modulo symmetry (scale + one shape parameter),
and nu varies continuously along it. So nu = p/q is a codimension-1 condition:
a countable dense set of genuine L != 0 periodic orbits sits inside each RPO
family. That is the target.

## Pipeline
1. Scan a 3-parameter slice ic_rot(vx,vy,w) — the Euler slice plus a rigid
   rotation rate w, which gives L = 2w exactly and keeps P = 0.
   Detect returns using the **rotation-minimised** distance
       d(t)^2 = min_Theta |R(-Theta) y(t) - y0|^2
   which has the closed form  sum|z|^2 + sum|z0|^2 - 2|sum z_k conj(z0_k)|
   over the 6 planar vectors written as complex numbers z_k.
   The minimiser is Theta = arg(sum z_k conj(z0_k)).
2. Newton-refine each seed to an exact RPO with Theta free -> read off nu.
3. Pick the nearest rational p/q with small q, fix Theta = 2pi p/q, re-run
   Newton. The gauge freedoms (translation, boost, rotation, time-shift,
   scaling) make the system rank-deficient, so use the minimum-norm
   pseudo-inverse step rather than a square solve.
4. Verify independently: integrate the full q*T at a tighter tolerance and a
   different step size, and check the return distance, dE/E, dL/L, and the
   minimum pairwise separation (to confirm it is collisionless).

## Numerics
- Gauss-Legendre implicit RK, 6 stages, order 12, symplectic and symmetric.
  Butcher coefficients computed at runtime from Legendre roots, so there is no
  hand-copied table to mistype.
- Step size h = eta * min_pairs sqrt(d^3 / (m_i + m_j)) — the local two-body
  free-fall timescale. This is what keeps close encounters accurate.
- Variational equations integrated alongside the state (156 ODEs) to get both
  the Newton Jacobian and the monodromy matrix for free.

## Validation already passed
Figure-eight recovered from the literature seed:
  T = 6.3259139829260933,  |phi_T(y0) - y0| = 8e-14,  dE/E = 5e-16
  monodromy spectrum entirely on the unit circle -> linearly stable, which is
  the known result for the figure-eight. Machinery is trustworthy.
