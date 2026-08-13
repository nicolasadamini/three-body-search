# Final results

Supersedes the three-slice numbers in `notes/06-results.md`.

## Coverage
Nine two-dimensional scans of the collinear-orthogonal (BHH) slice, each
700 x 700 over x2 in [-0.42, 0.28], vy1 in [-2, 2], at fixed angular momentum:

| L (at x1 = -1) | near-returns | converged orbits |
|---|---|---|
| 0.60 | 179,664 | 42 |
| 0.90 | 288,795 | **288** |
| 1.10 | 346,985 | 108 |
| 1.35 | 390,647 | 5 |
| 1.60 | 403,972 | 24 |
| 1.85 | 348,725 | 6 |
| 2.236 | 153,991 | 103 |
| 2.60 | 21,742 | 44 |
| 3.00 | 7 | 0 |

**620 converged**, 537 passing the quality filter, **143 distinct** after
deduplicating on the scale-invariant invariants.

The yield is wildly uneven — 288 at L = 0.9 against 5 at L = 1.35 from a larger
scan — and collapses entirely by L = 3.0, where almost nothing is bound. Which
L you pick matters far more than I assumed when choosing these nine values
essentially arbitrarily.

## Classification
| count | family |
|---|---|
| 134 | BHH progenitor or topological satellite |
| 6 | elliptic Euler (classical, 1767) |
| **3** | not matched to any known family |

The six elliptic-Euler entries all have T|E|^{3/2} = 22.21441 to seven digits,
as they must: that quantity is constant along the Kepler family. A free
consistency check that fell out of the classification.

## The three unmatched orbits

| word | T\|E\|^{3/2} | \|L\|\|E\|^{1/2} | Floquet | min sep | nearest published |
|---|---|---|---|---|---|
| `AbAbAcBcBc` | 27.9251 | 2.3722 | **3.26** | 0.186 | 23.7% away |
| `BaCaCaBcBc` | 27.9744 | 2.3865 | 433.90 | 0.284 | 24.1% away |
| `AcBaBaBaBcAcBaBaBaBc` | 27.6409 | 0.5352 | 115.72 | 0.045 | 59.3% away |

None is a repeated single generator, so none is a BHH orbit or satellite.

**Worth following up:** all three sit at T|E|^{3/2} between 27.6 and 28.0,
within 1.5% of each other, while the BHH orbits found alongside them spread
from 20 to over 160. That could be coincidence with n = 3, or it could mean the
three are related — members of one family I have sampled at three points. I
have not tested it and am not claiming it.

## The best one
Lowest Floquet multiplier, so the most robust and the easiest to reproduce:

    word           AbAbAcBcBc
    T              13.199686935235091
    E              -1.647987914447
    L              +1.847884956751
    min separation 0.186029
    Floquet        3.262330   (only mildly unstable)

    r1 = (-1.0000000000000000, 0)   v1 = (0, -0.8980426503293036)
    r2 = (-0.1247761161012554, 0)   v2 = (0, +0.0482209677646451)
    r3 = (+1.1247761161012555, 0)   v3 = (0, +0.8498216825646585)

Evidence:
- half-period agrees to 13 significant digits across step sizes 0.004, 0.002
  and 0.001 (`6.59984346761749 / ...780 / ...755`)
- closure 0.9e-12 to 2.3e-12 across those step sizes
- **survives 10 full periods with closure 3.8e-9** — the low Floquet multiplier
  means this orbit is genuinely robust, unlike the `BaCaCaBcBc` one which
  diverges completely over the same span
- structural symmetry identity y(T-t) = S y(t) holds to 1.1e-11
- topological word identical at 4,000 / 9,000 / 18,000 sample points

## Status of the novelty question
Ruled out, on evidence:
- **All 75 tabulated BHH satellites** — reconstructed, verified 75/75 with my
  own integrator, none matches (closest 0.99% overall, 23.7% for these three).
- **The whole BHH family, progenitors included** — by topology. Both the 2020
  paper and Li & Liao independently characterise it by free-group word `a^k`,
  and none of the three is of that form.
- **Lagrange-Euler topology** — their word is the identity; these are not.
- **Two of the three Davoust-Broucke topological classes** — classes 1 and 3
  are the two just excluded.

Still open:
- Davoust-Broucke class 2, quasi-isosceles orbits (Stromgren family A2).
- Isolated orbits published only in theses or on personal web pages, which the
  2020 paper itself lists as a known gap in Section 6.2.4.

---

# Family test: the two `AbAbAcBcBc` orbits are isolated, not one family

Eight fixed-L slices spanning and extending past the two known members, each
700 x 700, with seeds filtered to balanced (min/max separation > 0.22)
collisionless configurations and tau in [2.5, 12] — the window both members
occupy.

| L | orbits | distinct | family present? | best minsep | |
|---|---|---|---|---|---|
| 1.60 | 31 | 9 | **YES** | 0.2836 | control |
| 1.65 | 25 | 6 | no | 0.0369 | |
| 1.70 | 15 | 5 | no | 0.2443 | |
| 1.75 | 9 | 5 | no | 0.2771 | |
| 1.80 | 6 | 6 | no | 0.3801 | |
| 1.85 | 8 | 7 | **YES** | 0.4862 | control |
| 1.90 | 23 | 12 | no | 0.5731 | |
| 1.95 | 27 | 13 | no | 0.5731 | |

**Both controls pass.** The pipeline recovers the known member at L = 1.6
(T = 8.6608) and at L = 1.85 (T = 13.1997), so it demonstrably finds this class
of orbit when one is present. The six absences are therefore real negatives, not
search failures — and the intermediate slices were not blind, returning
well-separated orbits with minsep up to 0.573.

## Why the first attempt gave a false negative
The initial ladder recovered *only* near-collision orbits (every one with
minsep <= 0.011) at L = 1.65 and 1.70. That was a seed-selection artifact: the
fixed-L scan applies no collision filter, and near-collision configurations
throw off a dense forest of very sharp, very deep near-returns that take every
top-ranked seed slot. Adding the balance filter changed L = 1.6 from 24 to 31
converged orbits and made the control pass. Worth remembering: a negative result
from a ranked search is only as good as what the ranking let through.

## Verdict
This agrees with an independent line of evidence. The 4x4 Jacobian at the
`BaCaCaBcBc` orbit has singular values `627, 30.9, 0.30, 0.047` — full rank 4,
no null direction — and pseudo-arclength continuation returns to the same point.
Both the geometry and the scan say the same thing: **isolated**.

So the correct claim is **two distinct isolated orbits that share a topological
class**, not a new family. They are strikingly close in the scale-invariant
plane (27.974 vs 27.925, and 2.387 vs 2.372 — 0.18% and 0.6% apart) while
differing 14% in angular momentum, which is what made the family hypothesis
worth testing.

**Caveat, stated honestly:** "isolated" here means isolated *within the
S-symmetric collinear-orthogonal slice*. A branch connecting them could exist
outside that slice, where this search cannot see. Settling that needs
continuation in the full phase space, which is not done.
