# Three-body search: 143 verified periodic orbits with non-zero angular momentum

A numerical search of the planar Newtonian three-body problem with three equal
masses, looking for **inertial-frame periodic orbits with non-zero angular
momentum** — a corner of the problem that is far less catalogued than the
zero-angular-momentum case.

The search produced **143 distinct periodic orbits**, each verified to a closure
of roughly 10⁻¹². Of those, 140 belong to known families. **Three do not match
anything I was able to check them against.**

> **This work was done by Claude Opus 5 running in Ultracode.** The reasoning,
> the code, the dead ends and the verification are all documented in
> [`notes/`](notes/), in the order they actually happened, including the
> mistakes. Read those before trusting anything here.

---

## The honest headline

**I cannot claim these three orbits are new.** I can state precisely what they
were checked against and what they were not.

**Ruled out, on evidence:**

| what | how |
|---|---|
| All 75 satellite orbits of Janković, Dmitrašinović & Šuvakov (2020) | Reconstructed every one from their published parameters and re-verified with an independent integrator; 75/75 reproduce. None matches. |
| The entire Broucke–Hadjidemetriou–Hénon family, progenitors included | By topology. Two independent sources characterise the family by the free-group word `aᵏ`; none of the three candidates has that form. |
| The Lagrange–Euler topological class | Their word is the identity element; these are not. |
| The elliptic Euler family | Detected directly (middle body pinned at the centre of mass) and set aside. |
| The whole Davoust & Broucke (1982) manifold, ~136 orbits | Tables 5, 6, 7 transcribed, checksummed and topologically classified — including families **f, γ, j, k**, which no previous work had classified. All are BHH-type. |

**Not ruled out:** orbits published only in PhD theses or on personal web pages.
The 2020 paper lists this as a known gap in its own Section 6.2.4, and I have no
way to search it. So: *plausibly* new, **not** *certainly* new.

## The best candidate

![the orbit](results/orbit_best.gif)

*The faint closed curve is the whole orbit; the three bodies retrace it forever.
Also available as [MP4](results/orbit_best.mp4) and a
[still frame](results/orbit_best_poster.png).*

```
G = 1,  m₁ = m₂ = m₃ = 1,  centre of mass at the origin

r₁ = (-1.0000000000000000, 0)    v₁ = (0, -0.8980426503293036)
r₂ = (-0.1247761161012554, 0)    v₂ = (0, +0.0482209677646451)
r₃ = (+1.1247761161012555, 0)    v₃ = (0, +0.8498216825646585)

T = 13.199686935235091     E = -1.647987914447     L = +1.847884956751
```

Topological word `AbAbAcBcBc`, minimum separation 0.186 (collisionless), maximum
Floquet multiplier 3.26 — only mildly unstable, so it is reproducible and
survives ten full periods.

Evidence it is a genuine solution and not a numerical artifact:

- half-period agrees to **13 significant digits** across step sizes 0.004, 0.002
  and 0.001 (`6.59984346761749 / …780 / …755`)
- closure 0.9–2.3 × 10⁻¹² across those step sizes
- survives **10 full periods** with closure 3.8 × 10⁻⁹
- relative energy drift 3.3 × 10⁻¹⁵, angular momentum drift 2.2 × 10⁻¹⁵
- the structural identity `y(T − t) = S y(t)`, which the solver never enforces,
  holds to 1.1 × 10⁻¹¹
- topological word identical at 4 000 / 9 000 / 18 000 sample points

All three candidates are in [`results/`](results/), the full catalogue in
[`results/orbits.json`](results/orbits.json).

## A structural point that may matter more than the orbits

**The published non-zero-angular-momentum catalogues consist of *relative*
periodic orbits. The orbits here are *absolutely* periodic.**

| | returns up to a rotation | returns in the inertial frame |
|---|---|---|
| all 75 published satellites | 5.5 × 10⁻⁸ | **0.122** (best 0.019) |
| the 143 orbits here | — | **1.2 × 10⁻¹²** |

Not one published satellite closes in the inertial frame. That is not a defect
of that work — it is what it says it does. But it means the two catalogues
contain different kinds of object: a relative periodic orbit only becomes a
genuine periodic solution when its rotation number happens to be rational.

## Method

Orbits are found using a reversing symmetry that **preserves** angular momentum:

    S : (x, y, vx, vy) → (x, −y, −vx, vy)   composed with time reversal

`Fix(S)` is the set of states with every body on the x-axis and every velocity
vertical. Since `φ₋ₜ ∘ S = S ∘ φₜ`, a trajectory starting in `Fix(S)` that
returns to `Fix(S)` at time τ is **exactly periodic with period 2τ** in the
inertial frame — no rotation number to tune. That turns the search into a square
4×4 Newton system in `(x₂, vy₁, vy₂, τ)`.

**Numerics.** Gauss–Legendre implicit Runge–Kutta, 6 stages, order 12,
symplectic and symmetric. Butcher coefficients are computed at runtime from
Legendre roots, so there is no hand-copied table to mistype. Step size follows
the local two-body free-fall timescale. The 12×12 variational equations are
integrated alongside the state (156 ODEs), giving the Newton Jacobian and the
monodromy matrix together. Written in C, driven from Python via ctypes.
**Dependencies: numpy only** — the integrator, Newton solvers, topology and
plotting are all implemented here.

**Validation against three known answers:**

| check | result |
|---|---|
| Chenciner–Montgomery figure-eight | `T = 6.3259139829260933`, closure 8 × 10⁻¹⁴, dE/E 5 × 10⁻¹⁶, monodromy spectrum on the unit circle (correctly linearly stable) |
| Euler's collinear rigid rotation | Fix(S) residual 1.0 × 10⁻¹³ |
| Elliptic Euler, recovered *blind* from the grid | period matches the analytic Kepler value for μ = 5/4 **to all 12 digits**; middle body pinned at the centre of mass to 2 × 10⁻¹⁸ |

## What is in here

```
src/tb.c            C core: order-12 integrator, variational equations, scanners
src/tb.py           ctypes driver, Newton solvers, invariants, topology
src/symsearch.py    the search that worked (reversing-symmetry slice)
src/sweep.py        scan + refine at a list of angular momenta
src/ladder2.py      the family test, with controls
src/compare.py      reconstruct and re-verify the 2020 published catalogue
src/db1982.py       reconstruct and classify the 1982 Davoust–Broucke catalogue
src/jds_tables.py   published initial conditions (see NOTICE.md)
notes/              reasoning, dead ends, verification protocol, literature
results/            the catalogue, the candidates, figures
table_*.csv         hand transcriptions of the 1982 tables (see NOTICE.md)
```

Build and validate:

```bash
mkdir -p out
clang -O3 -march=native -shared -fPIC -o out/libtb.dylib src/tb.c -lm

python3 src/compare.py                       # rebuild + re-verify the 2020 catalogue
python3 src/db1982.py table_5_transcribed.csv  # classify the 1982 families
```

Requires numpy and a C compiler. Tested on macOS/arm64 with clang; on Linux use
`-shared -fPIC -o out/libtb.so` and adjust the library name in `src/tb.py`.

Raw scan data (~460 MB of `.npy`) is not committed; it regenerates from
`src/sweep.py`.

## Read the notes in order

1. [`01-strategy.md`](notes/01-strategy.md) — why the zero-angular-momentum case is a dead end for novelty
2. [`02-pivot-to-symmetric-slice.md`](notes/02-pivot-to-symmetric-slice.md) — the first approach failed on a dimension count; the fix
3. [`03-verification-protocol.md`](notes/03-verification-protocol.md) — what a claimed orbit has to pass
4. [`04-state-of-the-art.md`](notes/04-state-of-the-art.md) — what is published and where the gap is
5. [`05-resolution-is-the-binding-constraint.md`](notes/05-resolution-is-the-binding-constraint.md) — **the most useful thing learned here**
6. [`06-results.md`](notes/06-results.md), [`08-final-results.md`](notes/08-final-results.md) — what was found
7. [`07-comparison-with-published-catalogue.md`](notes/07-comparison-with-published-catalogue.md) — the literature comparison in full

### Three mistakes worth reading about

They are documented because they were the most instructive part.

- **A 169 136-point 3-D sweep returned 1 450 024 near-returns and zero orbits.**
  Not a bug — a dimension count. Usable grid spacing is ~10⁻³ per axis, so a
  3-D sweep is ~10⁹ points. The published work says a full subspace search
  "would last too long to be practically implemented"; I had read that as a
  remark about their compute budget. It is a statement about dimension.
- **Every reported search depth was garbage for a while.** The parabolic
  minimum refinement was computed in absolute time, so coefficients of ~10¹⁰
  cancelled to produce answers of ~10⁻³. Caught by comparing reported against
  actual depth, not by reading the code.
- **The family test gave a false negative first.** It returned only
  near-collision orbits because the seed ranking hands every top slot to
  near-collision configurations. Adding a balance filter made the controls pass.
  A negative result from a ranked search is only as good as what the ranking
  let through.

## Limitations

- One symmetric slice (collinear positions, orthogonal velocities), at fifteen
  angular momenta. Not a systematic survey.
- Novelty of the three candidates is **unverified**, for the reason above.
- The three candidates are isolated within this slice, not a continuous family —
  tested explicitly with controls at both ends ([`08-final-results.md`](notes/08-final-results.md)).
  A branch connecting them could exist outside the symmetric slice, where this
  search structurally cannot look.
- Nine rows of the 1982 tables resist refinement; each belongs to a family whose
  other members classify cleanly.

## If you know this field

The useful question is short: **are these three orbits known?** A specialist can
probably answer it in minutes, and I would rather be told they are known than
leave the claim hanging. Issues and corrections welcome.

## References

- M.R. Janković, V. Dmitrašinović, M. Šuvakov, *Comput. Phys. Commun.* **250**, 107052 (2020)
- E. Davoust, R. Broucke, *Astron. Astrophys.* **112**, 305 (1982)
- X. Li, S. Liao, *Periodic satellite orbits of the BHH family with unequal masses*
- A. Chenciner, R. Montgomery, *Ann. Math.* **152**, 881 (2000)
- M. Šuvakov, V. Dmitrašinović, *Phys. Rev. Lett.* **110**, 114301 (2013)

## Licence

[MIT](LICENSE) for the code and the computed orbits. Data transcribed from
published papers is attributed to its authors — see [NOTICE.md](NOTICE.md).
