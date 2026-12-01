# Can the stretch come free from clock sync?

**Tree [4.4.29.21-O](../../../../../docs/TREE.md)** · open · 4 Gravity, spacetime, time › 4.4 The time study › [4.4.29 the hunt](../README.md) · also at 4.2 (gravity)

> Brennan, Dec 1, 2026. 21:07: syncing two clocks puts both out of step with their neighbours, "they're all in this dance together". 21:31, "Yes, absolutely", to: can the stretching come for free from clock sync? Of the added rule of 4.4.29.20: "Yes, it feels like a patch." 21:35, on a fixed spacetime budget per cell: "probably correct", but it "could be reworded in a different way that ... hints more at the underlying mechanics". 21:36: "I don't think it's just bookkeeping. I think it's kind of like action ... where it's just going to do the thing that's the cheapest."

**Result. Not from syncing rates, however the sync ripples. Yes, if what each point syncs is a whole frame, its clock and its three rulers together, and the sync cost is the cheapest-shape kind that doesn't charge for moving points.** Then space stretches by exactly as much as clocks slow (γ = 1) with no number tuned, and Brennan's fixed spacetime budget per cell comes out of it rather than going in: where nothing pushes on the rulers, the cheapest shape has rate × length = 1, and inside a star, where pressure pushes on them, the budget breaks, just as general relativity says. The catch is honest and small: axiom 2 gives each point its own clock; this needs each point to carry its own rulers too, synced with the clock as one piece. That is a change to an axiom, so it is Brennan's call. It is also known physics: it is the route Fierz and Pauli (1939), Feynman and Deser took to general relativity.

![The dance ripples outward; rate sync gives a stretch far too small; frame sync's γ is free until the cost is fair to moving points; the fixed budget per cell; one cheapest cost over the net; three ways compared](figures/ss1_sync_stretch.png)

## The journey

**1. Brennan's dance (panel 1).** Hold one clock slow and let every other clock step toward its neighbours' average. The offset ripples outward, five cells after ten steps, thirteen after a hundred, and settles into Newton's 1/r. So his hunch about the dance is right: sync makes an effect far away. The question is whether it stretches anything.

**2. Syncing rates alone can't stretch space enough (panel 2).** Let every link's length be free too, with a spring holding it at 1 and a sync cost that weakens on longer links. The links do stretch, but by the square of the clock slope: U²/r⁴, where general relativity needs U itself, 1/r. The reason is one of the axioms. With no shared clock, only differences between clocks are real; add the same amount to every clock and nothing changes. So sync can only ever see slopes, never a clock's offset itself, and a stretch that follows U needs the offset (Lean: `shift_blind`). That is why the rule of 4.4.29.20 felt like a patch: it ties the length to the offset, which sync of rates can't see.

**3. Syncing whole frames (panel 3).** One complex dial is one time and three space directions (C47), so a "clock" at that level can be a whole frame: a clock and three rulers. Sync frames instead of rates, with the most general sync cost that every moving observer agrees on: four free numbers. With the four numbers free, γ comes out free too (0, 1/4, −1/6, 7/30 for different choices), so the test can tell. Then ask one thing only: the cost must not charge for moving points, because moving points is only relabelling (4.4.29.20 proved that moving points changes no shape). That fixes the cost's numbers (exact computer algebra), to the one known as Fierz–Pauli, and the static mass then gives ruler part = clock part: **γ = 1** (Lean: `frame_sync_gamma_one`). The mass pushes only on the clock part; the rulers come along because a frame's clock and rulers sync as one.

**4. The fixed spacetime budget (panel 4).** Schwarzschild's solution keeps rate × radial length fixed (g_tt·g_rr = −1, with r the radius read from sphere areas). As a rule on its own it works only with the right clock rate. With the rate the axioms give (e^(−M/r), from the lift), it bends light fully but turns Mercury only two thirds. With rate² = 1 − 2M/r it is exactly Schwarzschild, horizon and all. And it fails inside a star: at the centre of a dense uniform star it is 0.31, not 1, because it needs pressure equal to minus the density, which matter doesn't have (Jacobson, 2007). Applied in every direction it is the patch of 4.4.29.20. So the budget isn't a rule to add; it is a pattern that shows up where nothing pushes on the rulers.

**5. One cheapest cost over the net (panel 5).** Put clock jumps and cell-size jumps into one cost on the lattice: a·dΦ² + b·dΨ² + c·dΦ·dΨ, with the mass slowing clocks. Its cheapest shape has γ = −c/(2b) at every node, exactly. So "cheapest" alone does not fix γ; two numbers in the cost do (1, 0.5, 0, −1 for different choices). Frame sync's fair cost is the one with c = −2b and no clock stiffness of its own: 8Ψ(2Φ − Ψ) per wave, which gives γ = 1 (Lean: `cheapest_ratio`), and the budget then follows at first order wherever nothing pushes on Ψ. Its size term is negative, so the "cheapest" shape is a balance point rather than a bottom, the way mechanics' action and general relativity's own action work. Brennan's "kind of like action" is the right word.

## What the checks found (one-time run, saved)

| Test | Rule-it-out (written first) | Found | Verdict |
|---|---|---|---|
| T1: sync of rates only | Pass for free stretch only if cells stretch like U | Ripples to 1/r (Newton), but cells stretch like U² (second order) | **No** |
| T2a: frame sync, cost free | γ must be free, or the test can't tell | γ = 0, 1/4, −1/6, 7/30 for different costs | Test can tell |
| T2b: frame sync, cost fair to moving points | Must force γ = 1 with nothing tuned | Fierz–Pauli cost; ruler part = clock part, γ = 1 | **Yes** |
| T3: fixed budget per cell | Must give γ = 1 and β = 1 with nothing tuned | Along the pull with the lift's rate: Mercury 2/3. With rate² = 1 − 2M/r: exact Schwarzschild. Fails inside stars (0.31) | Not a rule; a consequence |
| T4: one cheapest cost, clocks and sizes | Must fix γ = 1 with nothing tuned | γ = −c/(2b); fixed only by frame sync's fairness | Cheapest + fair = yes |

Full printout: [checks_output.txt](checks_output.txt).

## Wordings for the budget, hinting at the mechanism

Brennan asked for a way to say it that hints at what's underneath. Three, tied to the theory's own words; none is added to anything:

1. **The log:** "Each cell writes its log at a fixed pace through spacetime: when its clock slows, the same entries spread over more room."
2. **The frame:** "A cell's clock and its rulers are synced as one piece: slow the clock and the rulers give by the same amount."
3. **The cheapest shape:** "The net settles where clock jumps and size jumps balance: a slowed clock is paid back by a stretched cell."

## What it means for the hunt

- The stretch can come for free, but not from sync as it stands: it needs each point to carry rulers as well as a clock. That is a widening of axiom 2 (own clock → own frame). With it, γ = 1, the budget, and its failure inside matter all follow, and the same cost predicts gravity waves at light speed with two polarisations. Its known completion, letting the frames' own sync count toward the cost (Deser, 1970), is full general relativity, with a horizon and GR's shadow, unlike the patch.
- β (Mercury's second-order piece) is not reached by a quadratic cost. The lift's exponential rate gives β = 1 in the isotropic form (4.4.29.18), consistent with general relativity to that order. Taken literally in the radial budget, the lift's rate gives β = 2; that tension is open.
- Not added to the axioms: the question for Brennan is whether each point's clock should become a whole frame.

## Assumptions

- Linear (weak) fields for T2 and T4; a static point mass that pushes only on the clock part (no pressure). Couplings to energy follow the borrowed piece "every mass slows its clock the same way" (docs/AXIOMS.md, section 4).
- T1's spring and sync costs are one simple choice; the U² scaling follows from the shift symmetry for any cost built from differences.
- T2's "same for every moving observer" uses the dial's boosts (velocity addition is the operation, C10) and one complex dial = 1 + 3 (C47, checked numerically only).
- T2 is exact computer algebra (sympy); T3 is exact geodesics to 40 digits; T4 is a 25³ lattice solved directly.
- The frame step (a clock plus three rulers per point) is an assumption beyond axiom 2, not derived here.

## Lean

`FusedAlgebra/Topics/Lean_4_4_29_21__SyncStretch.lean` (core Lean, no mathlib): `shift_blind`, `frame_sync_gamma_one`, `cheapest_ratio`. The γ = 1 of a rate × length = 1 rule to first order is `SpaceCurve.first_order_stretch` (4.4.29.20).

## Known vs new

- **Known:** Fierz–Pauli (1939), the unique fair quadratic cost for a symmetric tensor field; Feynman's *Lectures on Gravitation* (1962) and Weinberg (1964) on why a spin-2 field gives full light bending; Deser (1970), self-coupling gives full GR; frames as the variable (Kibble 1961; teleparallel gravity); g_tt·g_rr = −1 needs T^t_t = T^r_r (Jacobson, *Class. Quantum Grav.* 24, 2007); Schwarzschild's uniform-density interior (1916); the conformal-factor problem of GR's action (Gibbons, Hawking and Perry, 1978).
- **Reframing:** "only differences between clocks are real" as the reason rate sync can't stretch space; the budget as a consequence of the cheapest fair cost rather than a rule; local clocks becoming local frames at the complex-dial level.
- **New (to the theory, small):** the negative result for rate sync with its Lean form, and the comparison of the three routes on one page.

## Files

- [checks.py](checks.py) → [checks_output.txt](checks_output.txt), [results.json](results.json): the one-time run (about 10 seconds; numpy, scipy, sympy, mpmath).
- [figure.py](figure.py) → [figures/ss1_sync_stretch.png](figures/ss1_sync_stretch.png).
