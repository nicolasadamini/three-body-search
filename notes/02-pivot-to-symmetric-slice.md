# Why the first L != 0 attempt failed, and the fix

## What went wrong
I scanned the 3-parameter slice `ic_rot(vx, vy, w)` for relative periodic
orbits and got ~9900 near-returns, some as close as d = 4e-3. Not one of them
refined. The Newton solver was not at fault — multiple shooting drives a
figure-eight perturbed by 1e-2 down to 1e-12 — so the seeds themselves were bad.

Dimension count explains it. In the 12-dim phase space, fix the centre of mass
and total momentum: 8 dimensions left. The set of points lying on *some*
relative periodic orbit is

    2 (family parameters E, L)  +  1 (position along the orbit)
                                +  1 (rotation orbit)   =  4-dimensional.

The `ic_rot` slice pins all three positions and leaves only 3 velocity
parameters, so it is 3-dimensional. 3 + 4 = 7 < 8: **two generic subsets of
those dimensions do not intersect.** The near-returns were genuine near-misses
with no exact orbit anywhere near them. Confirmed numerically — at the stalling
point the Gauss-Newton step predicted a residual of 3e-13 but required moving
|dq| = 0.32 through state space, far outside the linear regime.

Lesson: check that the search slice can actually contain the target before
spending compute on it.

## The fix: a reversing symmetry that preserves L
Let S act by reflecting in the x-axis and reversing time:

    S : (x, y, vx, vy)  ->  (x, -y, -vx, vy)

Angular momentum is *preserved* by S, not flipped:
L = sum m (x vy - y vx) -> sum m (x vy - (-y)(-vx)) = L.
So S-symmetric orbits may have L != 0 — which is exactly what the standard
zero-angular-momentum catalogues exclude.

Fix(S) = states with every body on the x-axis and every velocity purely
vertical.

S is a reversing symmetry of the flow: phi_{-t} . S = S . phi_t. So if
y(0) in Fix(S) then y(-t) = S y(t), and if additionally y(tau) in Fix(S) then

    y(-tau - t) = S y(tau + t) = y(tau - t)   for all t

i.e. **y is exactly periodic with period T = 2 tau**, in the inertial frame.
No rotation number, no rational-approximation step.

## The resulting system is square
Initial state (equal masses, centre of mass at origin, scale fixed by x1 = -1):

    positions   (-1, 0), (x2, 0), (1 - x2, 0)
    velocities  (0, vy1), (0, vy2), (0, -vy1 - vy2)

Free parameters: x2, vy1, vy2. Angular momentum
L = -vy1 + x2 vy2 + (1 - x2)(-vy1 - vy2), generically nonzero.

Condition at t = tau: the state is back in Fix(S), i.e.

    y1(tau) = y2(tau) = 0,   vx1(tau) = vx2(tau) = 0

(the third body's components follow from centre of mass and momentum).

**4 unknowns (x2, vy1, vy2, tau), 4 equations.** A square, well-conditioned
Newton system with isolated solutions — as opposed to the previous rank-
deficient least-squares mess. This is the classical Broucke/Henon construction
for symmetric orbits, and it is the right tool here.
