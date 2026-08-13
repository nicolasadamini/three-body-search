# What is already known, and where the gap is

Primary reference: M.R. Jankovic, V. Dmitrasinovic, M. Suvakov, *A guide to
hunting periodic three-body orbits with non-vanishing angular momentum*,
Computers in Physics Communications **250** (2020) 107052.

## The slice I chose is the classical BHH slice
Their Section 2.2 defines the Broucke-Hadjidemetriou-Henon setup as exactly the
configuration I arrived at independently from the reversing-symmetry argument:

    r1 = (x1, 0), r2 = (x2, 0), r3 = (x3, 0)      collinear on the x-axis
    v1 = (0, y1'), v2 = (0, y2'), v3 = (0, y3')   velocities orthogonal to it

They call it the "collinear orthogonal configuration". So `ic_sym` is the BHH
slice — good, because it is known to be productive, and it means my results are
directly comparable with theirs. They note explicitly that letting the velocity
x-components be nonzero "would increase the dimensionality of the search phase
space by two and thus greatly increase the difficulty of search" — the same
dimension-counting problem that killed my first attempt, seen from the other side.

## What they actually covered — and did not
Two limitations are stated in the paper itself:

- **Coverage.** "a detailed search of the complete subspace would last too long
  to be practically implemented in a reasonably short time. Consequently, we
  searched only in the immediate vicinity of (previously discovered) progenitor
  BHH orbits, and, even with this limitation, we found around 100 new orbits."
  Their Table 1 lists every scan performed: **eleven fixed values of L**
  (0.65, 0.7, 0.8, 0.85, 0.9, 0.935548917, 1.0, 1.03, 1.07, 1.1, 1.5), each in a
  narrow window, mostly a in [0.1, 0.3] and c in [-3, -1].

- **Precision.** "The periods T of the orbits could not be reliably established
  to better than the seven significant digits", and their return proximity is
  "typically of the order of O(1e-10) - O(1e-9)".

They also make no completeness claim: "infinitely many orbits remaining to be
discovered".

## Where that leaves this search
1. **Coverage.** My scan is a systematic 44 x 62 x 62 = 169,136-point sweep of
   the entire slice with no restriction on L, rather than eleven L-slices near
   known progenitors. L comes out of the scan instead of being fixed going in.
2. **Precision.** Closure verified at ~1e-13 with dE/E ~ 1e-15, three to four
   orders of magnitude tighter than the published BHH satellite solutions, at a
   step size five times finer than the one used to find them.
3. **Region.** Their satellites have high topological power (k = 3..58, 84) and
   correspondingly long periods. A scan capped at tmax = 40 targets the
   short-period end instead.

## How to tell a BHH orbit from something else
The BHH progenitor traces a single loop around one binary-collision point on
the shape sphere; its satellites are the k-th powers of that loop (free-group
word a^k). Such a curve crosses the equator exactly twice per loop, once on
each side of the collision point, so in my letter convention its word is a
single two-letter block repeated k times. Any orbit whose canonical word is not
of that form is not a BHH progenitor or satellite. (Validation: the
figure-eight, which is not BHH-type, gives AcBaCb and is correctly rejected.)
