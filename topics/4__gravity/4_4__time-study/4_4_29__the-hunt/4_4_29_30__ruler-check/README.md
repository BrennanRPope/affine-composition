# The ruler check: does whole-frame sync give the near-hole ruler stretch?

**Tree [4.4.29.30-O](../../../../../docs/TREE.md)** · open · 4 Gravity, spacetime, time › 4.4 The time study › [4.4.29 the hunt](../README.md) · also at 4.2 (gravity)

> Brennan, Dec 2, 2026, 03:52: "Start the ruler check". Background: the spin check ([4.4.29.29](../4_4_29_29__spin-check/README.md), C79) found that the flagged exponential frame (C74) rings too low and fades too fast for GW250114, and that the miss sits in how far rulers stretch near the hole: the second-order term c in rulers e^(2U − cU²) must be at least 1/3, and the patch has 0. The question here is whether the frame-sync axiom we already have can supply that stretch, with nothing added.

**Result. Yes: whole-frame sync, kept fair to relabelling at every order, gives the near-hole stretch by itself, and it gives exactly Einstein's (c = 1/2). That frame rings exactly as GW250114 did; the exponential patch is the same frame with gravity's own energy counted a second time, as a negative source.**

- **What the sync gives (R1, panel 1).** The sync cost that charges nothing for sliding points around, the working assumption 4.4.29.21 already used at lowest order, has one field equation in four dimensions: Einstein's (Lovelock's theorem). For clock e^(−U) and rulers e^(U − cU²/2), empty space satisfies it at second order only when c = 1/2. Any other c needs an extra source of (2c − 1) times Newton's field energy.
- **To every order (R2, panel 2).** The exact empty-space solution is Schwarzschild's. Its clock agrees with the lift's e^(−U) through second order (so Mercury's 42.98″ stands). Its rulers have c = 1/2. Clock rate times ruler length is 1 − U²/4 exactly in these coordinates: the budget leaks, and it reaches zero at the horizon. The exponential's throat is gone.
- **The ringing (R3, panel 3).** The spinning solution is Kerr's, so no borrowed recipe is needed, and the ringing's tone and length are Kerr's at every mass and spin. GW250114's fit allows that. Stopping at the c = 1/2 term with the exponential clock above it is not enough: that gives +2.6% at zero spin and about +10% at spin 0.68.
- **What the patch is (R4).** The exponential frame, fed into the same fair equation, needs an energy density of −(∇U)² e^(−2U)/8π with a field's stresses. That is gravity's own energy, which Einstein's equation already counts, added again with a minus sign (4.4.29.27 found the same source). Fairness alone doesn't forbid an added source, so the axioms don't rule the patch out. They just don't call for it.

![The extra source the fair sync cost needs in empty space, (2c − 1) times Newton's field energy: −1 for the exponential patch, 0 for frame sync's c = 1/2, inside GW250114's allowed c ≥ 1/3; the clock-ruler budget, held at 1 by the patch and leaking as 1 − U²/4 under frame sync down to zero at the horizon; the ringing at spin 0.68, −15% tone and 0.68 of the cycles for the patch, Kerr's exactly for frame sync](figures/rc1_ruler_check.png)

![AI-made illustration: on the left, the retired exponential patch, a funnel narrowing to a throat whose ringing is too short; on the right, whole-frame sync, a funnel ending at a horizon whose ringing lines up with GW250114](figures/rc0_illustration_gemini.png)

*An illustration, not a plot: made by Brennan with Gemini (Dec 2, 2026) to picture this result. The numbers are in the plot above.*

## The journey

**1. Where 4.4.29.21 stopped.** The whole-frame sync page found the stretch at first order: sync a whole frame (a clock and three rulers), use the cheapest cost that doesn't charge for relabelling, and the cost is Fierz–Pauli's, which makes space stretch as much as clocks slow (γ = 1). Fierz–Pauli is the lowest-order piece. It says nothing about U², which is where the spin check found the miss. The axioms page already noted where the next order might come from: "frame sync's own self-coupling past first order (Deser's completion gives general relativity instead)". This page does that check.

**2. The same rule, one order up (R1).** The rule, a cost fair to relabelling, is stated without an order, so the natural reading is that it holds at every order. Lovelock (1971) proved that in four dimensions the only field equation built locally from the frames, with at most two derivatives and fair to relabelling, is Einstein's (up to a cosmological constant). Deser (1970) reached the same place from the other side, letting Fierz–Pauli's field feel its own energy until nothing changes.

So we took the family the spin check used, clock e^(−U) and rulers e^(U − cU²/2) with U = M/r, and computed Einstein's tensor symbolically to second order in M. All three components come out proportional to (2c − 1)M²/r⁴. Empty space needs c = 1/2, which is Einstein's value, inside GW250114's c ≥ 1/3. First order is empty for every c, which is why 4.4.29.21 couldn't see this.

**3. The whole solution (R2).** In these coordinates (isotropic), the round empty-space solution of the fair equation is Schwarzschild's, and it is the only one (Birkhoff). Its clock log is −M/r − M³/12r³, so the lift's e^(−U) holds through second order, which is all Mercury needs (β = 1). Its ruler log is M/r − M²/4r² + …, so c = 1/2. The clock-ruler budget is (1 − U/2)(1 + U/2) = 1 − U²/4, exactly. It runs to zero at U = 2, the horizon, where the clock stops. The patch held that budget at 1, and that is what removed the horizon and made the ringing fail.

**4. The ringing (R3).** With the fair equation the spinning hole is Kerr's (Kerr 1963), and with a horizon it is the only stationary one (Carter, Robinson). The spin check needed a borrowed recipe for spin; this doesn't. Kerr's ringing is Kerr's: tone 0% and cycles 1.00 against what was seen. GW250114's joint fit gives δf₂₂₀ = 0.02 ± 0.02 and δτ₂₂₀ = −0.01 +0.10/−0.09, and zero sits inside both.

We also checked the shortcut, keeping the exponential clock but giving the rulers only the c = 1/2 term. From the spin check's curves, that rings +2.6% high at zero spin and about +10% at spin 0.68. The match needs the fair equation at every order, not one term.

**5. What the exponential is, in this light (R4).** Put the exponential frame into the fair equation exactly. It needs an energy density −M² e^(−2M/r)/8πr⁴, a radial stress of the same size and a side stress of the opposite sign. That is −(∇U)² e^(−2U)/8π with a field's stress pattern, Newton's field energy round a mass to leading order, with a minus sign. Einstein's equation already counts gravity's own energy in its nonlinear part. So the exponential is that frame plus gravity's energy counted a second time. The many-body page found the same source from the other direction. Fairness to relabelling doesn't forbid adding a source, so this doesn't rule the patch out. It says the axioms, as written, don't call for it.

## What it means

- The near-hole stretch doesn't need a new axiom. The frame-sync axiom with the fairness assumption it already carries gives it, and gives Einstein's value.
- Taken at every order, the frame sync reproduces general relativity in empty space. That is known math (Deser, Lovelock). What is ours is the route: the frames come from one complex dial (C47), and the sync from axioms 2 and 3.
- The cost is the throat. With Einstein's frame there is a horizon again. The pages built on the exponential's throat (4.4.29.26's tide past the throat, and 4.4.29.28's record held behind it, C77) assumed no horizon.
- The flagged exponential patch (C74) stays where it is until Brennan decides. This page changes no axiom and no core result.

## Raw or borrowed

| Comparison | What it stands on | Raw or borrowed |
|---|---|---|
| Ringdown tone and cycles | LVK fits the signal with Einstein's equations, which are this frame's equations, so their reading is our reading | not borrowed in the testing rule's sense; the values are still taken from their paper, not refitted from the strain |
| c ≥ 1/3 | 4.4.29.29's bound, from the same GW250114 values | as there |

## Assumptions

- Axioms 2 and 3 widened to frames, with the working assumption 4.4.29.21 lists: the sync cost charges nothing for relabelling. Here it is taken at every order, not only the lowest.
- Lovelock's conditions: the cost is local in the frames, has at most two derivatives, and lives in four dimensions. Higher-derivative costs would add terms that matter only at much higher curvature.
- Empty space outside the hole, no cosmological constant (it is far too small to matter here).
- The ringing of a Kerr hole is Kerr's by definition; the comparison with GW250114 uses the published δ values.
- Checked symbolically and numerically; nothing here is proved in Lean.

## Known vs new

- **Known:** Lovelock 1971 (Einstein's equation is the only fair two-derivative one in four dimensions); Deser 1970 (self-coupled Fierz–Pauli gives general relativity; also Gupta 1954, Kraichnan 1955, Feynman); Birkhoff, Kerr, Carter and Robinson; Schwarzschild's isotropic form; the exponential metric's source as a negative scalar-field energy (Papapetrou, Yilmaz, and later work on it as a wormhole).
- **Ours (reframing):** reading the fair cost as the frame-sync axiom's own working assumption carried to every order, so the near-hole stretch comes out of axioms 2 and 3 with nothing added; and the reading of the exponential patch as gravity's energy counted twice.
- Row C80 in [CLAIMS.md](../../../../../docs/CLAIMS.md).

## Checks

`python3 tools/run_checks.py topics/4__gravity/4_4__time-study/4_4_29__the-hunt/4_4_29_30__ruler-check/checks.py` (about a minute) writes `checks_output.txt` and `results.json`; `python3 figure.py` in this folder redraws the figure.

## Sources

- D. Lovelock, J. Math. Phys. 12, 498 (1971).
- S. Deser, Gen. Rel. Grav. 1, 9 (1970); S. N. Gupta, Phys. Rev. 96, 1683 (1954); R. H. Kraichnan, Phys. Rev. 98, 1118 (1955).
- R. P. Kerr, Phys. Rev. Lett. 11, 237 (1963); B. Carter, Phys. Rev. Lett. 26, 331 (1971); D. C. Robinson, Phys. Rev. Lett. 34, 905 (1975).
- LIGO–Virgo–KAGRA, [arXiv:2509.08099](https://arxiv.org/abs/2509.08099) (GW250114's ringdown bounds).
