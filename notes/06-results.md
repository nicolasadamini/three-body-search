# Results

## What was run
Three fine two-dimensional scans of the collinear-orthogonal (BHH) slice at
fixed angular momentum, each 700 x 700 over a wide window
(x2 in [-0.42, 0.28], vy1 in [-2, 2]), rather than the narrow windows near
known progenitors used in the published searches:

| L (at x1 = -1) | near-returns found | best sampled depth |
|---|---|---|
| 2.2360679775 (Euler's value) | 153,991 | 1.8e-3 |
| 1.6 | 403,972 | 4.5e-3 |
| 1.1 | 346,985 | 2.8e-3 |

Refining 5,700 clustered seeds gave **235 converged orbits**, 212 passing the
quality filter, **69 distinct** after deduplicating on the scale-invariant
invariants (Ts, Ls, reduced topological word).

## Classification
| count | family |
|---|---|
| 68 | Broucke-Hadjidemetriou-Henon progenitor or topological satellite |
| 1 | not matched to any family I could test against |

The 68 are genuine, fully verified orbits, but they are known territory. What
is new about them is only precision: closure of 1e-13 to 1e-12 against the
1e-10 to 1e-9 reported for the published BHH satellites.

**Correction worth recording.** My first classification reported six unmatched
orbits. That was wrong: I was testing the *raw* syzygy word instead of the
freely and cyclically reduced one. A word like `AaAbAbAb` contains the inverse
pair `Aa` — a grazing equator crossing that is homotopically trivial — and
reduces to `AbAbAb`, an ordinary BHH satellite. Five of the six collapsed this
way once reduction was applied. Only one survived.

## The one orbit that is not BHH-type

    reduced syzygy word   BaCaCaBcBc      (10 letters, not a repeated 2-block)
    T                     8.660804196695548
    E                    -2.185087567015
    L                    +1.614469838822
    T |E|^{3/2}           27.97445
    |L| |E|^{1/2}          2.38652
    at E = -1/2:          T = 79.12368,  L = 3.37504
    minimum separation    0.283564        (collisionless)
    max |Floquet|         433.9           (strongly unstable)

Initial condition, G = 1, m1 = m2 = m3 = 1, centre of mass at the origin:

    r1 = (-1.0000000000000000, 0)   v1 = (0, -0.7893380188042549)
    r2 = (+0.2629624965543723, 0)   v2 = (0, -0.5133366950924851)
    r3 = (+0.7370375034456278, 0)   v3 = (0, +1.3026747138967401)

### Evidence it is real
- Re-refined independently at eta = 0.004, 0.002 and 0.001. The half-period
  comes out `4.33040209834785 / ...791 / ...777` — **agreement to 13
  significant digits across three different discretisations**. A solution
  fitted to one discretisation does not survive that test.
- Closure |phi_T(y0) - y0| = 4.6e-12 to 7.7e-12 across those step sizes.
  It does not improve further because the Floquet multiplier is 434: an
  initial-condition error of 1e-14 shows up as 4e-12 after one period.
- Relative energy drift 3.3e-15, angular-momentum drift 2.2e-15.
- Structural check, not enforced by the solver: y(T - t) = S y(t) holds to
  8.3e-12 over the whole trajectory.
- Topological word identical (`BaCaCaBcBc`) at four sampling resolutions from
  3,000 to 20,000 points.
- Minimum separation 0.2836 — nowhere near a collision.

### What I cannot claim
**I cannot claim this orbit is new to the literature.** What I can say
precisely is that it is not zero-angular-momentum, and its topology is not a
power of the BHH single-loop word, so it is neither a BHH progenitor nor one of
its topological satellites — the two families the modern L != 0 catalogue
covers. Ruling out more than that would need the historical tables of Broucke
(1975), Hadjidemetriou and Henon (1976, 1977) and the ~100 satellites of
Jankovic et al., which I could not check against offline.

A further test came out inconclusive. By Henon's first theorem every L = 0
orbit sits at the end of a one-parameter family with L != 0, so the sharpest
question is whether this orbit's branch reaches L = 0 — if it did, the orbit
would be the continuation of an already-known solution. But the 4x4 Jacobian is
rank 4 at the solution (singular values `627, 30.9, 0.30, 0.047`), so the orbit
is isolated within the scale-fixed slice and there is no null direction to walk
along. Pseudo-arclength continuation just returns to the same point. Settling
this needs continuation in the full phase space, which I did not do.

## Coverage
Three angular momenta out of a continuum, one two-dimensional slice each. The
space is nowhere near exhausted — and the resolution argument in
`notes/05-...` says it cannot be swept in three dimensions at all. Each
additional L is a fresh two-dimensional scan.
