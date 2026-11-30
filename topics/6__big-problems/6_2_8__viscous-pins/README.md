# One polar pin per vortex in viscous Navier–Stokes: charts with a life cycle

**Tree [6.2.8-O](../../../docs/TREE.md)** · open · 6 Big open problems › 6.2 Navier–Stokes · also at 2.3 (polar), 3 (quantum bridges), 1.5 (a wall per map)

> **Names:** some words on this page (pin, wall, chart, birth, death, Wick angle) also mean something else in standard
> math, physics or computing. [NAMING-COLLISIONS.md](../../../docs/NAMING-COLLISIONS.md) says which meaning is in play.

**open (Nov 30, 2026).** Written as the journey, in the order the work happened, misses included.

Asked for by Brennan on the Nov 30 call, right after [6.2.7](../6_2_7__vortex-pins/README.md): "using the trick of
putting polar coordinates on the vortices can we use that same trick to look at navier stokes". Later on the same call
he widened it: "having a new polar coordinate on each vortex means that we need a way to have a life cycle of a
coordinate system. Because anytime a vortex gets created, it needs a new coordinate system. And each time a vortex goes
away, that coordinate system goes away", one environment "but it can have a variable number of coordinate systems".
And: "We could use something from quantum mechanics a wick rotation ... this might be the reverse case. I'm trying to
figure out how to model 3D flows from something in quantum."

Checks: [`checks.py`](checks.py) → [`checks_output.txt`](checks_output.txt), **30 of 30 pass** in about 2.5 s
(numpy; every check under a second). Runs: [`runs.py`](runs.py) → [`runs_results.json`](runs_results.json) and
[`snapshots.npz`](snapshots.npz) (about a minute). Pictures: [`figures.py`](figures.py) → [`figures/`](figures/)
(about 6 s). Helpers and the solver: [`vpins.py`](vpins.py). No Lean in this pass.

Plain names, as on 6.2.7: a law element acts as y = m·x + b with **slope m = 1 + k·a** and **intercept b = a**. A turn
by α about a point c is m = e^{iα}, b = c(1 − m): the element a = b on dial **k = −1/c**, whose **wall** −1/k is c.
That centre is the **pin**. A **chart** is the pin's own polar coordinates (log r, θ). Spin means vorticity; a vortex's
total spin is its circulation G.

## Result first

**The per-vortex charts carry over to viscous Navier–Stokes, as a good description with a life cycle, not as an exact
one.**

1. **One viscous vortex is exactly one chart.** For a Lamb–Oseen vortex the pin never moves, the flow is a pure turn in
   its chart, and viscosity only widens the core (s² grows by 4νt, which composes by plain adding). Viscosity also takes
   the infinite spin off the pin: the turn rate there is G/(2πs²) instead of a point vortex's blow-up. A stretched
   Burgers vortex is one chart too, with a slope m off the unit circle: each circle's step is a spiral y = m·x + b about
   the pin, |m| < 1.
2. **Several vortices: right to a few percent while apart, wrong only while merging.** Round charts give the velocity to
   2–8% while vortices are apart, each pin moves as the other charts say, and the error peaks (23–26%) only during a
   merger. Two equal vortices merge once core/separation passes about 0.24, as the literature has it.
3. **The number of charts changes, so the charts need rules for four events.** Birth (a shear layer rolls up: 2 → 4
   charts), death (a weak vortex stripped), merge (the crowd: 6 → 3), split (merge backwards). Counted as peaks of the
   spin field, every birth or death comes with a saddle (maxima + minima − saddles = 0 on every frame).
4. **The law gives the merge rule, exactly, for where and how much, but not for the shape.** Turn generators add: two
   turns about c₁, c₂ at rates G₁, G₂ are one turn about the spin-weighted mean pin, and equal and opposite turns are a
   pure shift (k = 0). Navier–Stokes puts the merged vortex exactly there (the centre of vorticity is conserved), and
   the spins add plainly (1 + 1 = 2). The merged vortex's shape is lossy: nearly half of its spread (angular impulse) goes into
   spiral arms that a round chart doesn't hold.
5. **The quantum bridges each keep half of what Navier–Stokes needs.** Madelung gives one chart per zero of ψ (that
   is where quantum vortices live) but no viscosity, and spin only in whole steps, so same-spin quantum vortices can't
   merge. Wick and Cole–Hopf give viscosity but no vortices. With ν = ħ/2m these two are one map with its log turned a
   quarter turn, **φ = ψ^i**, and that quarter turn swaps a vortex for a sink. The Burgers vortex sits between: a turn
   near its core, a sink far out, with the core's angle set by G/(4πν). Navier–Stokes needs vortices and viscosity at
   once, plus pressure, which none of the bridges supplies.

**Does this open a lead?** Not for the Navier–Stokes problem itself: 2D Navier–Stokes is already known to stay smooth,
and the 3D difficulty (vortex stretching) is untouched except for the one stretched vortex Burgers wrote down. It does
open a narrow lead for the "field of walls" that 6.2.7 and [1.5.5](../../1__dials/1_5_5__fractals-through-the-law/README.md)
left open: any rule that makes the dial vary from place to place now has a spec to meet. Its walls must move as each
other's charts say, widen at 4ν, and fuse at the spin-weighted mean with spins adding, and that spec is testable with
this page's runs. The φ = ψ^i reading is a clean way to say how far "reverse Wick" goes, and where it stops.

Is it new? The fluid mechanics, the merge criterion, the topology and every bridge are known (sources below). What is
ours is the reading in the law's letters, the generator form of the merge rule, the φ = ψ^i phrasing of
Madelung-versus-Cole–Hopf as a quarter turn of each chart, and the measured error budget of the per-pin picture on these
runs.

---

## 1. Where 6.2.7 stopped

6.2.7 found that one pin per vortex is exact for point vortices (one number each gives the whole flow) and that pins at
group centres are worse than one. Its viscous part was only Lamb–Oseen blobs placed by hand: "a viscous crowd deforms
its blobs as it moves, which this page does not model." The earlier Navier–Stokes pages (6.2.1 to 6.2.6) worked on 3D
spin, helices, two crossing planes and blow-up hunts; none put a chart on each viscous vortex. 2.3.2 had put all of
Navier–Stokes under "polar view adds nothing", with one origin. So the job was to run real viscous Navier–Stokes and see
whether the per-vortex charts stay exact, stay roughly right, or break.

I wrote a small solver for that (standard pseudo-spectral 2D Navier–Stokes on a periodic box, `Box` in `vpins.py`) and a
pin finder: peaks of the spin field, each grid point given to its nearest peak, each lump read off as a pin, a total
spin G and a core size s.

**A miss on the way.** My first pin finder measured each core from the spread of its lump (√⟨r²⟩). Faint ripples far
from the vortex, too small to see, inflated it, and the "per-pin picture" looked 9% wrong on a field that was
exactly six blobs. Reading the core off the peak instead (s = √(G/(π·peak)), exact for Lamb–Oseen) fixed it: 0.2%.

## 2. One viscous vortex: still exactly one chart

![One viscous pin](figures/1-one-viscous-pin.png)

*Figure 1. (a) A Lamb–Oseen vortex spreads, s² = s0² + 4νt, while its pin stays put and its total spin stays 1.
(b) Turn rate against distance: a point vortex spins infinitely fast at its pin; the viscous one levels off at
G/(2πs²). (c) In the pin's polar chart every flow line is flat: a pure turn.*

- The solver's Lamb–Oseen vortex spreads exactly as s² = s0² + 4νt (A1, error 4·10⁻⁵), and its pin does not move (A2).
- In its own chart the flow has no radial part at all (A3): exactly what 6.2.7 found for point vortices.
- **Viscosity takes the blow-up off the wall** (A4). In the law's letters the pin is the wall −1/k. A point vortex turns
  infinitely fast there; a viscous one turns rigidly near the pin at the finite rate G/(2πs²). Near the pin the whole
  disc moves as one law element y = m·x + b.
- **Spreading composes by adding s²** (A5): two time units then three is the same as five. That is the heat flow's
  semigroup, the law at k = 0 acting on s².

## 3. The Burgers vortex: a stretched pin

![Burgers](figures/2-burgers-stretched-pin.png)

*Figure 2. (a) Burgers vortex: an inflow −γr/2 (from stretching along the axis) plus the swirl; tracers spiral in and
the core stays the same size. (b) In the pin's log chart, log r falls at one steady rate for every tracer. (c) The angle
of log m for each circle's step: near 90° (a turn) at the core, 180° (a sink) far out.*

The Burgers vortex is the one exact 3D Navier–Stokes vortex with stretching that a single chart can hold.

- It is steady because inflow balances viscous spreading when s² = 4ν/γ (B1, residual at rounding level).
- **One short step of each circle is one spiral map y = m·x + b about the pin, with |m| < 1** (B2: |m| = 0.995 for the
  step tried, error falling as dt²). The wall is still the pin; stretching moves the slope off the unit circle. Its
  size is the squeeze, its angle the turn.
- **In the log chart the inflow is a single shift:** log r falls by γt/2 for every circle alike (B3). Taking logs turns
  the law into adding (the lift), and here it turns the whole inflow into one constant.
- **A dial from turn to sink** (B4): log m = (−γ/2 + iW)dt points at 97° from the inflow axis at the core and at 180°
  far out. At the core, tan of that angle is exactly G/(4πν), the vortex's Reynolds number. That number comes back in
  section 9.

## 4. Two vortices: pins move as each other's charts say, then merge

![A merging pair](figures/3-a-merging-pair.png)

*Figure 3. Two equal vortices, separation 1, cores 0.15, Reynolds number G/ν = 2000. Top: the spin field with the pins
(circles) and the fixed centre (+). (a) The pins keep their distance until core/separation ≈ 0.24, then fall
together. (b) Velocity error of the "two round charts" picture. (c) Charts 2 → 1; total spin 2 throughout; the centre
drifts by under 3·10⁻⁴.*

- **While apart, two round charts give the velocity to within 8%** (C1; 2–8% in the larger run). The error grows as the
  cores swell, because a neighbour squeezes each core into an oval that a round chart can't hold.
- **Each pin moves with the flow of the other pin's chart** (C2, within 2% in the box). This is Kirchhoff's rule from
  6.2.7, now in a viscous flow.
- **They merge once core/separation passes about 0.24** (figure 3a). The literature puts the critical ratio at about
  0.24 for this core definition (Meunier, Ehrenstein, Leweke and Rossi 2002). A pair started at 0.30 merges in the run (C3).
- **The merged pin lands on the circulation-weighted mean of the two pins** (C4 within a grid step; E1 to 10⁻³ in the
  larger run) **and the spins add, 8 + 8 = 16** (C5).
- **An opposite-spin pair has no pin** (E3): it walks straight at 91% of the point-vortex speed G/(2πd) (the box and
  the finite cores take the rest), slowing as its cores overlap and cancel. In the law's letters that is k = 0 again.

## 5. The crowd of 6.2.7, viscous

![The crowd](figures/4-the-crowd.png)

*Figure 4. The six-vortex crowd of 6.2.7 (scaled 2.5×, spins 2×, cores 0.15, ν = 10⁻³). Top: snapshots with the charts
(circles). (a) Charts of each spin: 6 → 3. (b) Velocity error of the per-pin picture. (c) Every critical point of the
spin field, faint ones included: maxima + minima − saddles stays exactly 0.*

- **Early on, every pin moves with the other pins' charts** (E5: median error 4%; the worst, 31%, is the weak −1.4 vortex
  being torn by a strong neighbour).
- **The per-pin picture is good to 8% early, up to 26% while charts merge, and 6–8% once they settle** (E4).
- **The chart count is not fixed** (D4): six charts fall to three by t = 10. Opposite pairs fly off as dipoles, two
  same-spin vortices merge, and the weakest is stripped into a filament and dies.

This is the point Brennan made on the call: one environment, a varying number of coordinate systems.

## 6. A life cycle for charts: four events

![Chart life cycle](figures/5-chart-life-cycle.png)

*Figure 5. Top: a double shear layer rolls up; each ridge gives birth to a second chart (2 → 4). Bottom: (a) along the
pin axis, the dip between two peaks (a saddle) fills in until one peak is left; (b) the four events; (c) the law's
generators add: two turns are one turn about the weighted pin (+); (d) chart counts over time in the three runs.*

What counts as a chart. A chart is a peak of the spin field (either sign) that stands clear of its surroundings: its
height above the saddle where its lump joins a bigger one exceeds a threshold. That is the merge tree (persistence) of
the spin field, a standard tool in topological data analysis. The four events then have exact meanings:

| event | what happens to the peaks | seen here | what is conserved |
|---|---|---|---|
| **birth** | a peak and a saddle appear together | shear layer rolls up, 2 → 4 (D3) | total spin |
| **death** | a peak and a saddle cancel | weak vortex stripped in the crowd | total spin (it leaves as filament) |
| **merge** | two peaks and the saddle between become one peak | the pair (D2), the crowd | total spin; spin-weighted mean pin |
| **split** | one peak becomes two with a saddle between | not seen (rare in 2D) | the same two, run backwards |

- **The count always balances** (D1): on every crowd frame, maxima + minima − saddles = 0, the Euler characteristic of
  the box (a torus). That is Morse theory, in Banchoff's form for a triangulated grid. So charts are never born or
  killed alone; each birth or death comes with a saddle, a seam between charts.
- **The law gives the merge rule.** A turn about c at rate G is the vector field ż = iG(z − c). These add exactly
  (D5): iG₁(z − c₁) + iG₂(z − c₂) = i(G₁ + G₂)(z − c̄) with c̄ = (G₁c₁ + G₂c₂)/(G₁ + G₂). When G₁ + G₂ = 0 the sum is a
  pure shift (k = 0, the dipole). Finite turns composed by the law land near c̄, missing in proportion to the angle
  (D6; this is 6.2.7's D4). Navier–Stokes then promotes the generator rule to an exact one for the merged vortex,
  because it conserves the centre of vorticity (E1).
- **What the law doesn't give: the shape.** The merged pair's spread grows exactly as angular impulse says,
  I₀ + 4νGt (E2, to 1%). If all of it sat in one round core, that core would be 0.60 wide. The round core it actually
  has is 0.44, which holds only about 55% of the spread. The rest is in spiral arms (figure 3, t = 28 to 40). So a merge keeps where and how much, and it loses
  shape into filaments that slowly diffuse.

**Counting charts, and Fock space.** The state of this picture is a number of charts plus each chart's pin, spin and
core: one configuration space for each count, glued together by the four events. Total spin is conserved across every
event, like a charge. In classical fluids this is a variable-number gas of vortices, the setting of Onsager's 1949
statistical hydrodynamics and, for vortex–antivortex pairs, of the Kosterlitz–Thouless transition. A Fock space proper
also allows superpositions of different counts, which only a quantum fluid has; there the charge is a whole number
(section 9). So "Fock-style counting" fits as bookkeeping (occupation numbers that change at events, with a conserved
charge), not as linear quantum superposition. That's a bound on the analogy, kept.

## 7. Where the charts stop

- **Exact:** one isolated vortex (Lamb–Oseen, Burgers); the generator rule for merges; where a merged vortex lands and
  its total spin.
- **Good to a few percent:** separated viscous vortices, round cores, pins moving by each other's charts.
- **Breaks:** during merger (23–26%), for weak vortices torn by strong ones, and for the shape of what comes out of a
  merge.
- **Untouched:** 3D. Vortex lines stretch and twist; the Burgers vortex is the only stretched case a single chart
  holds, and the Clay problem lives in what it doesn't.

## 8. Is this new? The literature on charts and events

Every ingredient is in print. Viscous vortices that follow Kirchhoff's rule with Lamb–Oseen profiles while apart are a
theorem (Gallay 2011, for weak viscosity). The single Oseen vortex attracts all 2D flows with nonzero total spin
(Gallay and Wayne 2005). The merge criterion near 0.24 is measured (Meunier et al. 2002). Tracking features through
"continuation, creation, dissipation, bifurcation and amalgamation" is exactly the four events, from flow visualization
(Silver and Wang 1997); merge trees and persistence are from computational topology (Edelsbrunner, Letscher and
Zomorodian 2002; Carr, Snoeyink and Axen 2003). Vortex counts falling as vortices merge in decaying 2D turbulence follow a
power law (Carnevale et al. 1991). Weak vortices stripped by strong ones: Legras and Dritschel (1993).

## 9. Brennan's reverse Wick: the quantum bridges

![Quantum bridges](figures/6-quantum-bridges.png)

*Figure 6. (a) φ = z^i, which is ψ^i for the quantum vortex ψ = z: Cole–Hopf reads it as a vortex. (b) A real power, the
quarter turn back: a sink. (c) What each bridge keeps and loses.*

Three known bridges run between quantum mechanics and fluids:

- **Madelung (1927):** write ψ = √ρ·e^{iS}; Schrödinger becomes an inviscid, compressible fluid with velocity (ħ/m)∇S.
  Spin can live only at zeros of ψ, and around each zero the phase winds by a whole number. **Each zero carries
  its own polar chart:** near it ψ ∝ (z − c)ⁿ, whose phase is n·θ in c's chart. Superfluid vortices (Gross–Pitaevskii)
  are exactly these.
- **Wick rotation (1954):** t → −iτ turns Schrödinger into the heat equation: spreading, viscosity-like.
- **Cole–Hopf (Hopf 1950, Cole 1951):** u = −2ν∇log φ turns viscous Burgers into the heat equation for φ. Nelson's
  stochastic mechanics (1966) runs the reverse: Schrödinger from diffusion with diffusion constant ħ/2m.

What the checks show:

- **One map, turned a quarter turn** (F1). With ν = ħ/2m, Cole–Hopf's φ and Madelung's ψ give the same flow exactly when
  **φ = ψ^i**, that is, log φ = i·log ψ. In a pin's chart, log(z − c) = log r + iθ, so multiplying by i swaps the
  chart's two axes. A turn (the θ direction) becomes a radial flow (the log r direction) and back (F2). **The
  quarter turn of the log is what turns a vortex into a sink.** This is the per-chart form of "Cole–Hopf is
  Madelung in imaginary time".
- **Where Cole–Hopf stops** (F3, F4). A real φ that solves the heat equation gives a genuine viscous Burgers flow, but
  that flow has no vorticity at all: it is a gradient. Complex φ = Π(z − cⱼ)^{iGⱼ/(4πν)} gives the point-vortex flow
  exactly (one factor per pin), but that φ is harmonic away from the pins, so the heat equation leaves it still, while
  the real vortices orbit. Cole–Hopf can hold the charts but not their motion.
- **Where Madelung stops** (F5). Quantum spin comes in whole steps: two same-spin quantum vortices can't fuse into one,
  and they orbit forever. Opposite ones annihilate in pairs (a death with its antivortex). Classical merging (spin
  1 + 1 → one vortex of spin 2) needs spin to be any real number. Madelung also has no viscosity.
- **The Burgers vortex is the half-way case** (B4). Its log m points between turn and sink, and at the core
  tan(angle) = G/(4πν). The same G/(4πν) is the Cole–Hopf exponent of a vortex chart above. In quantum units
  (ν = ħ/2m, G = 2πnħ/m) it equals the winding number n.

**Verdict on reverse Wick for 3D flows.** It runs as far as this: quantum mechanics hands you one chart per vortex for
free (the zeros of ψ), and the Wick side hands you viscosity. But they come from the two different ends of a quarter
turn, and Navier–Stokes needs both at once, plus pressure keeping the flow incompressible, which neither end supplies.
The known ways of putting them together are honest partial answers: complex Ginzburg–Landau turns the diffusion constant
part way, a partial Wick angle, and keeps vortices with dissipation (Aranson and Kramer 2002); damped Gross–Pitaevskii
does the same for superfluids (Choi, Morgan and Burnett 1998); quantum turbulence reproduces Kolmogorov's spectrum at
large scales (Nore, Abid and Brachet 1997); "Schrödinger's smoke" (Chern et al. 2016) simulates incompressible inviscid
flow with a two-component ψ; and a hydrodynamic Schrödinger equation adds viscosity-like terms by hand (Meng and Yang
2023). None of them derives Navier–Stokes. Brennan's instinct that 3D flow might come "from something in quantum" is
the same idea those papers chase. This page says where the gap is: the partial Wick angle that keeps vortices loses
real-valued spin, and the one that gets viscosity loses vortices.

## Assumptions

- **2D, periodic box, small runs.** N = 128 grid (64 in the quick checks), Reynolds numbers G/ν of 2000–4000. The box
  makes the total spin effectively zero-mean, which slows the pair's orbit and the dipole a few percent against free-space
  formulas; the checks compare against the box's own flow (C2, E5) where that matters.
- **Charts are found by a threshold.** A chart is a persistent peak (height above its saddle > a set value; 0.5 for the
  pair, 1.0 for the crowd and shear layer, 10% of the peak in C3). Counts of faint charts depend on it; the four-event
  structure and the Morse balance (D1, which counts every critical point) do not.
- **Round charts.** The per-pin picture uses round Lamb–Oseen cores with each pin's measured spin and peak; ovals and
  arms are left out on purpose, and the error figures measure what that costs.
- **One layout each.** The crowd is 6.2.7's six vortices; the merge criterion is read off one slowly diffusing pair, not
  a sweep.
- **The Burgers vortex is taken as its exact axisymmetric formula,** not run in 3D.
- **Checked numerically only.** D5 and F1/F2 are exact identities and could go into Lean (with complex numbers built by
  hand in core Lean); this pass did not add them.

## Known vs new

| Claim | Status | Source |
|---|---|---|
| Lamb–Oseen vortex is exact, s² = s0² + 4νt; Burgers vortex steady at s² = 4ν/γ | known | Oseen 1912; Lamb 1932; Burgers 1948 |
| Viscous vortices follow Kirchhoff with Oseen profiles while well separated | known (theorem) | Gallay, Arch. Ration. Mech. Anal. 200 (2011), arXiv 0908.2518 |
| Every 2D flow with nonzero total spin ends as one Oseen vortex | known (theorem) | Gallay and Wayne, Comm. Math. Phys. 255 (2005) |
| Equal co-rotating vortices merge past core/separation ≈ 0.24 | known (measured) | Meunier, Ehrenstein, Leweke, Rossi, Phys. Fluids 14 (2002); Meunier, Le Dizès, Leweke, C. R. Physique 6 (2005) |
| Centre of vorticity conserved; angular impulse grows by 4νGt | known | e.g. Saffman, Vortex Dynamics (1992) |
| Feature events: continuation, creation, dissipation, bifurcation, amalgamation | known | Silver and Wang, IEEE TVCG 3 (1997) |
| Merge trees, persistence; PL Morse index sums to the Euler characteristic | known | Edelsbrunner, Letscher, Zomorodian 2002; Carr, Snoeyink, Axen 2003; Banchoff 1967 |
| Vortex counts fall in decaying 2D turbulence; weak vortices stripped | known | Carnevale et al., PRL 66 (1991); Legras and Dritschel 1993 |
| Madelung, Wick, Cole–Hopf, Nelson; quantized vortices at zeros of ψ | known | Madelung 1927; Wick 1954; Hopf 1950; Cole 1951; Nelson 1966; Onsager 1949; Feynman 1955 |
| Vortex = i × source in the complex potential | known | any fluids text |
| Partial bridges: CGL, damped GP, quantum turbulence, Schrödinger's smoke, hydrodynamic Schrödinger | known | Aranson and Kramer, RMP 74 (2002); Choi, Morgan, Burnett, PRA 57 (1998); Nore, Abid, Brachet, PRL 78 (1997); Chern et al., ACM TOG 35 (2016); Meng and Yang, Phys. Rev. Research 5 (2023) |
| Viscous core = the wall without its blow-up; spreading = the k = 0 law on s² | ours (a reading) | A4, A5 |
| Burgers step = spiral law element with |m| < 1, wall on the pin; core angle tan = G/(4πν) | ours (a reading; the number is the known vortex Reynolds number) | B2, B4 |
| Merge rule as the law's generators adding (weighted pin, k = 0 for a dipole), made exact by impulse conservation | ours (a reading of known conservation) | D5, D6, E1 |
| φ = ψ^i: Cole–Hopf and Madelung as a quarter turn of each chart's log, swapping vortex and sink | ours (a phrasing of the known imaginary-time link) | F1, F2 |
| Error budget of round per-pin charts: 2–8% apart, 23–26% at merger, 6–8% after | ours (measured on these runs) | figures 3, 4; C1, E4 |

## Open

- **A field of walls, with a spec.** A dial that varies by place, with walls at the pins, must reproduce: pins moving by
  each other's charts (C2, E5), walls widening at 4ν (A5), and walls fusing at the spin-weighted mean with spins adding
  (D5, E1). Whether one rule does all three is the open question this page sharpens.
- **Oval charts.** Adding each chart's second moment (an oval instead of a circle) should cut most of the 2–8% error
  while apart; that is the moment-model idea in vortex dynamics, untried here.
- **A partial Wick angle that keeps real spin.** Every known bridge either quantizes spin or loses vortices. A dial
  between them that keeps classical merging would be the reverse-Wick lead proper; none is known to me.
- **3D.** Charts on vortex lines (tubes), with reconnection as a fifth event. Untried.
- **Lean.** D5 and F1/F2 are short identities.

## Files

| File | What |
|---|---|
| [`vpins.py`](vpins.py) | Lamb–Oseen and Burgers formulas, turns as y = m·x + b, the 2D Navier–Stokes solver, pin finder, merge-tree chart count, Morse counts, Madelung and Cole–Hopf velocities |
| [`runs.py`](runs.py) | the four runs (pair, dipole, crowd, shear layer) |
| [`runs_results.json`](runs_results.json), [`snapshots.npz`](snapshots.npz) | saved run output (pins, spins, cores, errors, counts; a few spin-field snapshots) |
| [`checks.py`](checks.py) | 30 checks in groups A to F |
| [`checks_output.txt`](checks_output.txt) | saved output |
| [`figures.py`](figures.py) | the six figures |
