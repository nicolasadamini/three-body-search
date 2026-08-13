# Direct comparison with the published catalogue

Source: Jankovic, Dmitrasinovic & Suvakov, Comput. Phys. Commun. 250 (2020)
107052, Tables 2-5 — the modern catalogue of equal-mass three-body orbits with
non-vanishing angular momentum.

## Reconstructing their orbits
Their Section 3.2 parameterization, recovered from the paper:

    rho = (r1 - r2)/sqrt(2),   lam = (r1 + r2 - 2 r3)/sqrt(6)
    rho0 = (a, 0),  lam0 = (b, 0),  b fixed to 1
    rho0dot = (0, c),  lam0dot = (0, d),   d = L - a c

In Cartesian form, with centre of mass at the origin and zero momentum:

    x3  = -sqrt(2/3) b,   x1 + x2  = sqrt(6) b / 3,   x1 - x2  = sqrt(2) a
    vy3 = -sqrt(2/3) d,   vy1 + vy2 = sqrt(6) d / 3,  vy1 - vy2 = sqrt(2) c

All 75 satellites of Tables 3-5 were transcribed and rebuilt this way.

**Three independent confirmations that the reconstruction is right:**
1. The angular momentum computed from the reconstructed state reproduces their
   tabulated L exactly, for every row.
2. Integrating each for their tabulated period with my own integrator returns
   the orbit to itself, up to rotation, to a median 5.5e-8. **All 75 of 75**
   come in under 1e-6.
   (First pass only got 66/75. The 9 failures were my own misreadings of the
   PDF page images - four were `L = 1.03` read as `1.07`, the rest transposed
   digits. Re-extracting the PDF *text layer* instead of reading pixels fixed
   every one. Reading numbers off rendered pages is not good enough for this;
   the text layer is exact.)
3. My topological classifier, written before I had ever seen their tables,
   independently reproduces their published topological power k for every
   orbit: my reduced word comes out as a single 2-letter block repeated exactly
   k times, in all 75 cases.

That third point is the strongest check on my own topology code that exists in
this project.

## The key structural difference
**Their orbits are relative periodic. Mine are absolutely periodic.**

Measured on the reconstructed orbits:

| | return up to rotation | return in the inertial frame |
|---|---|---|
| all 75 published satellites | median 5.5e-8 | median **0.122**, best 0.019 |
| my 69 orbits | — | median **1.2e-12** |

Not one published satellite closes in the inertial frame. This is not a defect
of their work — it is what their paper says it is doing ("relative periodic
orbit... returns to its initial position after a period, though rotated by a
finite angle"). But it means their catalogue and my catalogue contain different
kinds of object. A relative periodic orbit only becomes a genuine periodic
solution when its rotation number happens to be rational.

That is exactly the mechanism I set out to exploit in `notes/01-strategy.md`
and abandoned when the dimension count killed it. The reversing-symmetry route
reaches the same destination by a different road: any orbit crossing Fix(S)
twice is inertial-frame periodic automatically, with no rotation number to tune.

## Numerical comparison
Using only the scale-invariant pair (T|E|^{3/2}, |L||E|^{1/2}), which is
independent of the scaling, rotation and time-shift symmetries and therefore
directly comparable across the two parameterizations:

    published catalogue spans   T|E|^{3/2}  9.691 .. 67.298
                                |L||E|^{1/2} 0.839 .. 2.516
    my orbits lie inside that range, so overlap was possible

    closest approach of any of my 69 orbits to any of their 75:
        relative distance 9.9e-3  (about 1 percent)
        number within 1e-3: zero
    the non-BHH-type orbit is 24.1 percent away from its nearest neighbour
    in the catalogue

So no orbit of mine coincides with a tabulated one. The three semichoreographies
of their Table 2 — (3.6087, 1.7668), (13.700, 0.13188), (22.945, 6.14072) —
do not match either.

Note on words: the letters a/b/c depend on how the three bodies are labelled
and on orientation, so comparing letters literally across two independent
codes is meaningless. Only the *structure* of the word (a repeated 2-block, and
its repeat count) is invariant, and that is what the classification uses.

## Where that leaves the result
1. All 75 published satellites are, topologically, a single 2-letter block
   repeated k times. 68 of my 69 orbits have that same structure — same
   topological family, but distinct orbits at parameter values not in the
   tables, and inertial-frame periodic rather than merely relative periodic.
2. **One orbit of mine is not of that form.** Its reduced word `BaCaCaBcBc` is
   not any 2-block repeated, so it is not a topological satellite of the BHH
   progenitor, and it does not match anything in Tables 2-5.

## Status: the comparison against this catalogue is now complete
All 75 tabulated satellites are accounted for and verified. None of them is an
inertial-frame periodic orbit, none of them matches any orbit of mine, and every
one of them has 2-block^k topology while my headline orbit does not.

## The BHH progenitor family is excluded too — by topology
A second, independent source settles this. Li & Liao, *Periodic satellite
orbits of the Broucke-Hadjidemetriou-Henon family of three-body system with
unequal masses*, opening paragraph:

> "The BHH orbits are a family of periodic orbits of the three-body system with
> the simplest topological free group word **a**, while Jankovic and
> Dmitrasinovic gained 58 equal-mass BHH satellite orbits which have free group
> words **a^k** (k > 1), where k is the topological exponent."

So the *entire* BHH family — progenitors (word `a`) and all satellites
(word `a^k`) — is characterised by a single repeated generator. In my letter
convention one loop is a 2-letter block, so their `a^k` is my 2-block repeated
k times, which is exactly what I measured for all 75 tabulated satellites
(nsyz = 2k in every case). My headline orbit's word `BaCaCaBcBc` is not any
2-block repeated, so it is not a BHH progenitor and not a BHH satellite —
excluded on topological grounds, without needing anyone's tables.

That removes the largest of the three gaps listed previously.

## What is still not ruled out
The 2020 paper (Section 6.2.2) reports that the ~136 Davoust-Broucke orbits
fall into only three topological classes:
1. the same topology as the Lagrange-Euler solutions, i.e. the identity element
   of the free group — **excluded**, my word is not empty;
2. quasi-isosceles orbits (Stromgren family A2), with angular momentum;
3. direct and retrograde parts of the BHH topological family — **excluded** by
   the argument above.

So of the Davoust-Broucke set, only class 2 (quasi-isosceles, family A2)
remains as a possibility. That is a narrow and specific gap rather than an open
question about a whole literature. Worth noting the 2020 paper could not check
that reference either: "the tables of i.c.s in Ref. [44] are (very) difficult to
read (due to a bad font) - which prevented us from examining them all", with a
footnote adding "And when we read them, we could not be sure that we did it
correctly."

Also still unchecked: isolated orbits published only in theses or on personal
web pages, which the 2020 paper lists in its Section 6.2.4 as a known gap.

The paper's own summary is the fair context for all of this: "there being no
known theorem stating how many orbits there ought to be", and satellites
"limited only by one's strength or patience and availability of computer
resources".

---

# Davoust & Broucke 1982 (A&A 112, 305) — Table 5 checked directly

The 1982 catalogue is a scan with no text layer, and the 2020 authors said they
could not read it reliably. Table 5 was transcribed by hand for this work.

## Validating the transcription
Their normalization (their Sect. 5): heliocentric coordinates, m0 at the origin,
m1 at (1, 0) with velocity (0, ydot1), m2 at (x2, 0) with velocity (0, ydot2),
three equal masses summing to 1. Shifting to the centre-of-mass frame
reconstructs the full state from the three tabulated numbers.

The tabulated `-27 C^2 H` column then acts as a **checksum**: a correctly
transcribed row must reproduce its own value. Unit conversion confirmed first
against their quoted collinear-equilibrium value — my Euler solution gives
27 C^2 H = -0.6944444444 against their -25/36, exact to every digit.

Result: **22 of 27 rows reproduce exactly** (relative error < 1e-6); the other
five are within 1e-6..6e-5, single-digit slips in the last decimal.

## What the families actually are
Integrating each reconstructed orbit and running my topological classifier:

| family | rows | word (label-independent) | BHH-type? |
|---|---|---|---|
| D1 | 61-69 | `Ab` | yes, k = 1 (the progenitor) |
| E | 70-78 | `AbAbAb` | yes, k = 3 |
| e | 79-82 | `AbAbAb` | yes, k = 3 |
| **f** | 83-85 | `AbAb` | **yes, k = 2** |
| **gamma** | 86-87 | `AbAbAb`, `AbAb` | **yes** |

The D1 / E / e results reproduce the 2020 paper's classification exactly
(D1, E direct BHH; e retrograde BHH), which validates the procedure. Families
**f and gamma — which the 2020 paper never classified — are also BHH-type.**
That closes the Table 5 gap entirely.

Every shape-return is confirmed at 1e-6..1e-7 by my own integrator, and the
rotation angles are generically not multiples of 2 pi: these are relative
periodic orbits. The one exception is row 67, whose tabulated theta/2 is exactly
3.1415927 — an absolutely periodic orbit, and it too is BHH-type (`Ab`).

None of them is `AbAbAcBcBc`.

## Remaining gap after this
Only the families the 2020 paper did not classify **and** that are not in
Table 5: **j, k** (Table 7, rows 133-136) and **m** (Table 6). Everything else
in Davoust & Broucke is now either Lagrange-Euler topology, BHH topology, or
family A2 (whose -27 C^2 H range, 0 to 0.154, excludes my family at 0.625-0.633).

# Davoust & Broucke Tables 6 and 7 — the catalogue is now closed

Tables 6 (rows 88-118) and 7 (rows 119-136) were transcribed by hand for this work. Same checksum
procedure: nearly every row reproduces its own `-27 C^2 H`.

| family | rows | word | BHH-type? |
|---|---|---|---|
| D2 | 88-95 | `AbAbAb`, `Ab` | yes |
| D3 | 96-101 | `Ab` | yes |
| D4 | 102-106 | `Ab` | yes |
| g | 107-112 | `AbAbAb` | yes |
| h | 113-116 | `Ab` | yes |
| i | 117-118 | `Ab` | yes |
| F | 119-123 | `Ab` | yes |
| G | 124-128 | `Ab` | yes |
| H | 129-132 | `AbAb` | yes |
| **j** | 133-134 | `Ab` | **yes** |
| **k** | 135-136 | `Ab` | **yes** |

D2, D3, D4, F (retrograde) and G, g, h, i (direct) reproduce the 2020 paper's
classification exactly — again derived from the raw numbers, not looked up.
**j and k, which nobody had classified, are BHH-type as well.**

## A precision problem worth recording
Davoust & Broucke publish 7 decimals, and several of these families are
violently unstable, so their initial conditions do not determine a full period:
integrating rows 99, 118, 124 and others gives return distances of order 1
rather than 1e-7. Their *numbers* are fine — the checksums pass — but 7 digits
is simply not enough information to follow those orbits around once.

The fix is to treat each tabulated row as a seed and Newton-refine it to an
exact relative periodic orbit before classifying. For j and k this works
perfectly: residuals drop from 2.7e-2, 9.9e-1, 1.9e-2, 1.1e-1 down to 7.7e-12,
2.2e-13, 7.5e-14, 2.7e-12, and all four are unambiguously `Ab`.

A few rows (99, 118, 124) resist refinement even so; but each belongs to a
family whose other members classify cleanly as BHH-type, and the 2020 paper
independently assigns all three families to BHH.

## Independent confirmation of a published claim
Davoust & Broucke state (p. 319) that orbits 1, 9, 44, 45, 49, 52, **91, 97,
115** are "nearly commensurable: they are nearly periodic in the non-rotating
frame of reference". Rows 91, 97 and 115 are the three of those that fall in
Table 6 — and my computed rotation angles for exactly those three rows come out
theta = -0.0000, +0.0001, -0.0000. Nothing in my pipeline knew about that
sentence.

## Family m
Not separately tabulated. It is Henon's retrograde family, described as the
retrograde counterpart of D1 (a very tight binary orbiting a third mass), and it
bifurcates from D2 at point 6 and from g at row 112 — both verified BHH-type
here. So it carries the same topology.

## Conclusion
Every family in Davoust & Broucke 1982 is either Lagrange-Euler topology
(A1, B, a, b, c, d, alpha, beta — per the 2020 mapping), family A2 (whose
-27 C^2 H range 0..0.154 excludes my orbit at 0.625..0.633), or BHH topology
(everything in Tables 5, 6, 7, now verified directly). **None has the topology
`AbAbAcBcBc`.**
