# Reality Check: Root Composition

**0 of 60 targets met (derived).** A target counts only when the theory proves it in Lean from its own starting points (and any number it predicts lands in the measured range). The targets and their sources are in [TARGETS.md](https://github.com/BrennanRPope/reality-check/blob/main/TARGETS.md). This page is written by Reality Check's workflow on every run.

![A progress bar split by label, then one square per target in its label's colour](reality-check.svg)

**Progress, by label.** Every answer gets one coloured label for how much of it is the theory's own. The score counts only Derived; the rest show how far along each journey is. An idea that came from another theory counts as Derived once it is proved in Lean from this theory's own starting points, and keeps a credit note saying where it came from; it stays Unproven while it is put in by hand or rests on outside results.

| | Label | Targets | Means | Answers |
|---|---|---|---|---|
| ![](fit-derived.svg) | **Derived** | 0 | fully proved in Lean from the theory's own starting points; the only label that counts |  |
| ![](fit-partlyDerived.svg) | **Partly derived** | 16 | some steps are the theory's own (in Lean, or checked by a script); the rest is open | 16 partly shown |
| ![](fit-adapted.svg) | **Adapted** | 7 | made to fit: an outside idea reworked into the theory's terms, or a piece chosen to match | 3 adapted, 4 forced fit |
| ![](fit-unproven.svg) | **Unproven** | 9 | leaned on without proof here: another theory's result, data processed through another theory, or an unproved guess | 9 unproven |
| ![](fit-ruledOut.svg) | **Ruled out** | 0 | the theory as it stands predicts something else |  |
| ![](fit-notYet.svg) | **Not yet** | 28 | nothing yet | 28 not yet |

## Matter and particles

| Id | What reality shows | Label | Where it stands |
|---|---|---|---|
| M1 | Some particles last indefinitely: the electron and the proton have never been seen to decay. | ![](fit-partlyDerived.svg) Partly derived (partly shown) | Kept turns last on a cold net but never move (C75, C99); on a warm net they move but none lasts, and no travelling bump keeps its shape (4.4.29.33, C100). The light-speed writer with a turn weight both lasts and moves in a counted sense (Dec 5): one tick keeps its total weight on a ring, and every wave in it moves below light speed (proved). Its shape spreads, as a free electron's does, it rests on axiom 6's tick and axiom 7's complex values (both flagged), and nothing yet bars it from decaying into lighter things, so not yet derived. Originally from the Feynman checkerboard (Feynman and Hibbs 1965) and quantum walks (Meyer 1996). Lean: `LeaningHelix.Walker.step_keeps`, `LeaningHelix.Walker.tick_square`, `LeaningHelix.Walker.speed_below`. |
| M2 | Unstable particles decay at random, each kind with its own fixed half-life, so a sample falls off exponentially. | ![](fit-partlyDerived.svg) Partly derived (partly shown) | The cheapest kept turn cannot decay (proved). No half-lives or exponential decay yet. Lean: `KeptTurns.cheapest_cannot_decay`. |
| M3 | Particles come in a few discrete kinds, and every particle of a kind has the same mass. | ![](fit-notYet.svg) Not yet | The axioms fix no mass: a lone turn's cost grows without limit, and the only gap comes from an unproven knob (C89). |
| M4 | Charge comes in whole steps of the electron's charge; quarks carry thirds and are never seen alone. | ![](fit-adapted.svg) Adapted (forced fit) | Turn counts are whole by construction; charge in thirds comes from three coils chosen to match (C94, forced fit). Originally from the quark model (Gell-Mann and Zweig, 1964). |
| M5 | Matter particles have spin one half: a full turn flips their sign and only two full turns bring them back. | ![](fit-partlyDerived.svg) Partly derived (partly shown) | A held turn flips at one full turn and returns at two (proved). The light-speed writer's turning arrays, built from the operation's turns and their undo, need four real parts in full space, Dirac's four-part form (proved, Dec 4; built on flagged axiom 6's undo). A writer that lasts and moves exists in one dimension (M1), not yet in full space. Originally from Dirac (1928). Lean: `Whirl.two_pi_lift`, `Whirl.four_pi_lift`, `LeaningHelix.Zigzag.space_wave`, `LeaningHelix.Zigzag.one_plane_too_small`. |
| M6 | Two identical spin-½ particles never share a state (exclusion), while whole-spin particles bunch. | ![](fit-notYet.svg) Not yet | Nothing yet on exclusion or bunching. |
| M7 | Particles of one kind are exactly identical: swapping two changes nothing measurable. | ![](fit-notYet.svg) Not yet | Waits on a lasting particle (M1). |
| M8 | Every particle has an antiparticle with the same mass and opposite charge, and a pair can annihilate into light. | ![](fit-partlyDerived.svg) Partly derived (partly shown) | Every kept turn has an opposite at the same cost (C89), and on a warm net a pair always meets and unwinds (4.4.29.33.3.1). Light from it, and masses to compare, wait on M1. |
| M9 | Matter comes in three copies (generations) that differ only in mass. | ![](fit-notYet.svg) Not yet | Nothing yet. |
| M10 | Quarks are confined: they come in colourless threes and pairs, and pulling them apart makes new particles, not free quarks. | ![](fit-adapted.svg) Adapted (forced fit) | Quarks never alone comes out with coils chosen to match, but three quarks don't cancel and there is no string (C92, C94, C97). Originally from quark confinement (the quark model and QCD). |
| M11 | Particles have definite sizes: the electron shows none down to about 10⁻¹⁸ m, while the proton's charge radius is about 0.84 fm. | ![](fit-unproven.svg) Unproven | A particle's width comes only from an unproven size-holding knob (C86, C89); without it, about 7 cells (C91). Originally from the Ginzburg–Landau size-holding cost (1950). |
| M12 | The universe holds far more matter than antimatter. | ![](fit-notYet.svg) Not yet | Nothing yet. |

## Forces

| Id | What reality shows | Label | Where it stands |
|---|---|---|---|
| F1 | Charges pull or push as 1/r², and light is a wave of the same field. | ![](fit-partlyDerived.svg) Partly derived (partly shown) | Boosting the wave equation is a step of the operation (proved, a reframing of known math). The 1/r² pull and the field itself are not derived. Lean: `Electromagnetism.wave_cross_zero_iff`. |
| F2 | The weak force acts only on left-handed matter (parity is broken). | ![](fit-notYet.svg) Not yet | Nothing yet. |
| F3 | The strong force binds quarks into protons and neutrons, weakens at short range and strengthens at long range. | ![](fit-adapted.svg) Adapted (forced fit) | Binding grows with the log of distance, not in step with it; the coils were chosen to match (C92, C94, C97). Originally from QCD's confinement and asymptotic freedom (Gross, Wilczek and Politzer, 1973). |
| F4 | Forces are carried by whole-spin particles: the photon, the W and Z, and gluons. | ![](fit-notYet.svg) Not yet | Nothing yet. |
| F5 | Particles get their masses from a field whose quantum is a spin-0 boson. | ![](fit-notYet.svg) Not yet | Nothing yet. |

## Gravity

| Id | What reality shows | Label | Where it stands |
|---|---|---|---|
| G1 | Everything falls the same way, whatever it is made of. | ![](fit-partlyDerived.svg) Partly derived (partly shown) | Gravity enters as each place's clock rate, which anything with a clock reads the same way (C69, C70). That matter is made of the net's turns isn't shown. |
| G2 | Gravity pulls as 1/r² at long range, grows with mass and never cancels. | ![](fit-unproven.svg) Unproven | Comes with Einstein's equation, which the relabelling-fair frame gives; fairness to sliding points in 4D is unproven (C80, C81). Originally from Einstein's general relativity (1915). |
| G3 | Light grazing the Sun bends. | ![](fit-unproven.svg) Unproven | 1.751 arcseconds with nothing tuned (C69), but on the working assumption that relabelling points costs nothing, which at this order makes the theory general relativity; and the measured value is fitted through PPN's γ. Both make it unproven, so a Lean proof of the number would not make it count. Originally from Einstein's general relativity (1915). Lean: `SyncStretch.frame_sync_gamma_one`. Predicts 1751000 microarcseconds (measured range 1750800 to 1751500). |
| G4 | Mercury's orbit turns faster than Newton's pull from the other planets explains. | ![](fit-unproven.svg) Unproven | 42.98 arcseconds a century (C69), on the same working assumption as G3, and the measured residual comes from ephemerides fitted in the PPN framework, so it is unproven twice over. Originally from Einstein's general relativity (1915). Predicts 4298 hundredths of an arcsecond per century (measured range 4290 to 4306). |
| G5 | Clocks run slower lower down in a gravitational field. | ![](fit-unproven.svg) Unproven | The price of energy at a place is its clock rate (proved), which reads as the gravitational redshift (C70), compared with raw clock measurements. But that every mass slows clocks the same way is put in, the unproven piece of docs/AXIOMS.md section 4, so the slowing itself is unproven. Originally from Einstein's equivalence principle (1907–1911). Lean: `BudgetPrice.shadow_price_is_potential`. |
| G6 | Orbiting pairs lose energy to gravitational waves, which travel at light speed with two polarizations. | ![](fit-unproven.svg) Unproven | Waves come with Einstein's equation from the relabelling-fair frame (C80), which borrows fairness to sliding points (C81). Originally from Einstein's gravitational waves (1916). |
| G7 | Black holes exist: they merge, ring down and cast shadows, and a merger never shrinks the horizon. | ![](fit-unproven.svg) Unproven | The spinning hole is Kerr's and rings as GW250114 did, through the relabelling-fair frame (C80, C81). The earlier exponential patch rang about 15% low and was retired (C79). Originally from Kerr's spinning black hole (1963). |
| G8 | A spinning mass drags the space round it. | ![](fit-unproven.svg) Unproven | Comes with the Kerr solution (C80). Originally from Lense and Thirring (1918) and Kerr (1963). |
| G9 | Galaxies spin faster at their edges than their visible matter explains. | ![](fit-notYet.svg) Not yet | Nothing yet. |

## Light, the speed limit and moving frames

| Id | What reality shows | Label | Where it stands |
|---|---|---|---|
| L1 | There is one top speed, the same for every observer. | ![](fit-adapted.svg) Adapted | Adapted (Dec 5 review): `l1` proves the goal for the pieces this sheet hands over, but the proof is special relativity's Doppler-factor algebra line for line, and the step that ties it to the operation (composing velocities is the operation, compose_is_operation) isn't used in it. Read the lift as the Doppler factor squared and the operation's wall is light speed (C114, C10); deriving the velocity kit from the axioms, rather than reading it, is what would make this derived. c = 1 is a choice of units. Originally from Einstein (1905); Bondi's k-calculus (1964). Lean: `RootCompositionCheck.l1`, `LeaningHelix.Doppler.below_iff`, `LeaningHelix.Doppler.light_iff_wall`, `LeaningHelix.Doppler.compose_is_operation`. |
| L2 | The laws are the same in every moving frame: there is no preferred frame. | ![](fit-unproven.svg) Unproven | Fairness to turning frames comes from the axioms; fairness to sliding points in 4D stays unproven (C81). Originally from Einstein's general covariance (1915). |
| L3 | Space has three directions and time has one. | ![](fit-partlyDerived.svg) Partly derived (partly shown) | Complex values give one time and three space directions (C47, C82), but only with flagged axioms 6 and 7. |
| L4 | Nothing outruns light, and causes come before their effects. | ![](fit-partlyDerived.svg) Partly derived (partly shown) | Proved in Lean for the displacements this sheet hands over (`l4`, Dec 5): in the log a change spreads at most one cell per row, so every influence stays inside the light cone, and one does travel (C56). Partly derived, not derived: the log's local two-row write is axiom 6's tick, whose flag is still on (C113, C121), and forward in time means forward in rows, since reading back is the same write with memory dial 1/μ and which side is the future is one bit the axioms don't fix (C102; C25 open). Once the tick's flag comes off by derivation, the proof stands as it is, and what is left is whether counting rows forward is enough for causes before effects (C102). Lean: `RootCompositionCheck.l4`, `GrownHelix.light_cone`, `AppendOnly.readBack_is_write`. |
| L5 | Moving clocks run slow and moving rulers shorten. | ![](fit-adapted.svg) Adapted | Adapted (Dec 5 review): `l5` proves the goal for the pieces this sheet hands over, but the clock rate 2D/(D² + 1) is put in as the kit's clock rather than derived from the axioms, and the proof is special relativity's algebra line for line (C114). The leaning clock's rate is positive below light and its square is 1 − speed². Originally from Einstein (1905). Lean: `RootCompositionCheck.l5`, `LeaningHelix.Doppler.rate_pos`, `LeaningHelix.Doppler.rate_sq`, `LeaningHelix.Wall.clock_stops_near_wall`. |
| L6 | Two boosts in different directions leave a rotation (Thomas precession). | ![](fit-partlyDerived.svg) Partly derived (partly shown) | Two boosts leave the Thomas twist with tan(ω/2) from the operation's cross term (proved, a reframing; C11). Shares L1's chosen dial. Originally from Thomas (1926). Lean: `TwistedBoosts.twist_half_angle`. |

## Quantum behaviour

| Id | What reality shows | Label | Where it stands |
|---|---|---|---|
| Q1 | Order matters: measuring position then momentum is not the same as measuring them the other way round. | ![](fit-partlyDerived.svg) Partly derived (partly shown) | Maps on different dials don't commute (proved; C06). Measurement itself isn't built from the axioms. Lean: `CircleOp.LawNonComm.order_gap`, `CircleOp.LawNonComm.quat_order_matters`. |
| Q2 | Single particles interfere with themselves, even sent one at a time. | ![](fit-partlyDerived.svg) Partly derived (partly shown) | Feynman's path sum is the operation at k = i (C15, C61, C65); a single particle to interfere waits on M1. Originally from Feynman's path integral (1948). Lean: `Checkerboard.circ_chain`. |
| Q3 | Odds are the squared size of an amplitude (the Born rule). | ![](fit-partlyDerived.svg) Partly derived (partly shown) | For a pair read at two ends, the rule is forced to the half turn (1 + cos θ)/2 (C72), on flagged axioms 6 and 7. Not shown in general. Lean: `Entanglement.half_turn_trades_nothing`. |
| Q4 | Amplitudes need complex numbers; real ones are not enough. | ![](fit-adapted.svg) Adapted (forced fit) | Complex values are picked out by axioms 1 to 3 together with flagged axioms 6 and 7 (C82, checked numerically). FORCED FIT: axioms 6 and 7 are the two readings found to make complex values fall out, so using them to get complex values is a fit to this target, not a derivation. Originally from quantum mechanics' complex amplitudes (Schrödinger, 1926). |
| Q5 | Entangled pairs beat Bell's limit of 2, up to 2√2, and still send no signal. | ![](fit-partlyDerived.svg) Partly derived (partly shown) | The axioms alone stay within Bell's 2 (proved; C71). The half-turn rule reaches exactly 2√2, never more, and sends no signal (proved Dec 2; C72). Getting the half-turn rule still needs flagged axioms 6 and 7 (C98) and the append-only log (C25, a hypothesis), so it can't count yet. Originally from Bell (1964) and Tsirelson (1980). Lean: `Entanglement.chshFixed_pm`, `Entanglement.half_turn_never_more`, `Entanglement.half_turn_reaches`, `Entanglement.half_turn_no_signal`. |
| Q6 | A measurement gives one definite result. | ![](fit-notYet.svg) Not yet | An append-only log keeps one record (C25, a hypothesis); collapse fits it only as bookkeeping (C60). |
| Q7 | Energy comes in quanta set by Planck's constant, and bound systems have discrete levels. | ![](fit-adapted.svg) Adapted | Energy is read as a turning rate (C14, a position): Planck's and Einstein's E = ħω reworked into the operation's quantum dial, so adapted, not derived. No discrete levels yet. Originally from Planck (1900) and Einstein (1905). |
| Q8 | The electron's magnetic moment is g/2 = 1.00115965218059(13). | ![](fit-notYet.svg) Not yet | Nothing yet. |
| Q9 | Position and momentum can't both be sharp: the product of their spreads is at least ħ/2. | ![](fit-notYet.svg) Not yet | Nothing yet. |

## Time, heat and information

| Id | What reality shows | Label | Where it stands |
|---|---|---|---|
| T1 | Time has a direction: we remember the past, not the future. | ![](fit-notYet.svg) Not yet | The operation gives no arrow of time (proved; C27, C35). An arrow comes only from the log being append-only (C25), a hypothesis. Lean: `GrownHelix.undo_comp`, `TwoWayDial.time_symmetric`. |
| T2 | The entropy of a closed system never falls (the second law). | ![](fit-notYet.svg) Not yet | Carnot's step is a step of the operation (C18), but the second law isn't derived. |
| T3 | Erasing a bit of information costs at least kT ln 2 of heat. | ![](fit-notYet.svg) Not yet | Nothing yet. |
| T4 | Closed quantum systems lose no information: their evolution can be undone. | ![](fit-partlyDerived.svg) Partly derived (partly shown) | Proved in Lean for the closed system this sheet hands over (`t4`, Dec 5): two rows of the log on any dial, off the wall, ticking by next = now ∘ step ∘ pull, are undone exactly by the same tick run the other way, for every pull read off the current row, a meeting or not; the operation's self-writing rule (C28) is the case of one meeting with the neighbours. Partly derived, not derived: the proof doesn't use the flagged reading that a pull is a meeting, but it does use that a frame's tick reads its last two entries and the pull only the current row. That two-entry form is axiom 6's tick part, whose flag is still on (C113, C121): its reason for two entries, that the tick is a turn, holds only when the pull is a meeting. And that the universe is such a log is a hypothesis (C25). The part with nothing flagged under it is narrower: any turn at one cell that can't tell where its zero sits is undone (C119), which covers a cell turning alone and no pull between cells, so it is not the theory's whole evolution and isn't offered as met. Lean: `RootCompositionCheck.t4`, `RootCompositionCheck.tickNext_back`, `RootCompositionCheck.meeting_tick_writes`, `OwnZeroTick.tick_from_zero`, `OwnZeroTick.tick_from_rest`, `GrownHelix.writes_mirror`, `GrownHelix.writes_prev_unique`, `NoSharedZero.rezero_undone`, `AppendOnly.history_from_two`. |

## What is conserved

| Id | What reality shows | Label | Where it stands |
|---|---|---|---|
| C1 | Energy is conserved. | ![](fit-partlyDerived.svg) Partly derived (partly shown) | A lossless net keeps its starting cost (C91). No energy tied to time yet. |
| C2 | Momentum is conserved. | ![](fit-notYet.svg) Not yet | Nothing yet. |
| C3 | Angular momentum is conserved. | ![](fit-notYet.svg) Not yet | Nothing yet. |
| C4 | Electric charge is conserved. | ![](fit-partlyDerived.svg) Partly derived (partly shown) | Kept-turn counts add up across any split (proved), so the total is kept. That kept turns are electric charge isn't shown. Lean: `KeptTurns.total_append`. |

## The universe as a whole

| Id | What reality shows | Label | Where it stands |
|---|---|---|---|
| K1 | The universe expands: farther galaxies recede faster. | ![](fit-notYet.svg) Not yet | Nothing yet. |
| K2 | The expansion is speeding up. | ![](fit-notYet.svg) Not yet | Nothing yet. |
| K3 | Space is filled with light from a hot, even early universe, the same in every direction to 1 part in 10⁵. | ![](fit-notYet.svg) Not yet | Nothing yet. |
| K4 | The light elements formed in the first minutes: about a quarter of ordinary matter is helium. | ![](fit-notYet.svg) Not yet | Nothing yet. |
| K5 | Galaxies and clusters grew from small early ripples. | ![](fit-notYet.svg) Not yet | Nothing yet. |
| K6 | Space is close to flat on the largest scales. | ![](fit-notYet.svg) Not yet | Nothing yet. |

## The numbers nature picked

| Id | What reality shows | Label | Where it stands |
|---|---|---|---|
| N1 | Electromagnetism's strength, the fine-structure constant α. | ![](fit-notYet.svg) Not yet | Nothing yet. |
| N2 | The proton is 1836.15267343 times as heavy as the electron. | ![](fit-notYet.svg) Not yet | Nothing yet. |
| N3 | The muon is 206.7682830 times as heavy as the electron. | ![](fit-notYet.svg) Not yet | The only knob-free try, squared turn counts, misses the muon's and tau's ratios by about 5% (C89). |
| N4 | Gravity is extremely weak: between two protons it is about 10³⁶ times weaker than their electric push. | ![](fit-notYet.svg) Not yet | The cell fixes only cell/tick = c; its size needs ħ and G (C53). |
| N5 | The vacuum's energy (the cosmological constant) is tiny, about 10⁻¹²² in Planck units. | ![](fit-notYet.svg) Not yet | Nothing yet. |
