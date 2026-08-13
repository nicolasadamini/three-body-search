# Verification protocol

A claimed periodic orbit is only as good as the evidence. Every orbit reported
here has to pass all of the following, and the numbers are recorded per orbit.

1. **Closure.** |phi_T(y0) - y0| < 1e-10, computed at a step size five times
   finer than the one the Newton solver used (eta = 0.0025 vs 0.012). Refining
   at one tolerance and verifying at another is what distinguishes a real
   solution from a fixed point of my own discretisation error.

2. **Conserved quantities.** Relative energy drift over one period < 1e-11 and
   absolute angular-momentum drift < 1e-11. The integrator is symplectic and
   symmetric, so systematic drift would indicate a coding error, not truncation.

3. **Collisionless.** Minimum pairwise separation over the period > 0.02.
   Near-collision "orbits" are numerically meaningless at this step size and
   are also not what anyone means by a periodic solution.

4. **Symmetry consistency.** The orbit is produced by the reversing symmetry
   construction, so it must satisfy y(T - t) = S y(t) to the same tolerance.
   This is an independent structural check that is not enforced by the Newton
   iteration itself (which only imposes the two endpoint conditions).

5. **Invariants recorded**, all independent of the scaling / rotation /
   time-shift symmetries so they can be compared against published values:
   - Ts = T |E|^{3/2} / (G^2 Mtot^{5/2})   (scale-invariant period)
   - Ls = |L| |E|^{1/2} / (G Mtot^{5/2})   (scale-invariant angular momentum)
   - the canonical syzygy word on the shape sphere
   - the monodromy spectrum (linear stability)

6. **Independent re-integration.** For the headline orbit, re-integrate at
   several step sizes and confirm the closure error scales like the integrator
   order rather than sitting at a floor, and confirm the orbit persists over
   many periods.

## On the word convention
Letters are assigned by which of the three equatorial arcs (delimited by the
binary-collision longitudes 60, 180, 300 degrees) an equator crossing falls in,
upper-to-lower hemisphere giving the lower-case letter. Different papers pick
different conventions, so the word is used here to *distinguish* orbits from
each other, and the raw syzygy count is quoted alongside it. Validation: the
figure-eight comes out as canonical word AcBaCb with 6 syzygies per period,
independent of the phase at which the orbit is sampled.
