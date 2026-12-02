# Reality Check: where Root Composition stands

Reality Check is a list of 60 things we know about reality, from particles to the whole universe, kept in its own public repo so any theory of everything can be run against it: [github.com/BrennanRPope/reality-check](https://github.com/BrennanRPope/reality-check) (Brennan, Dec 2, 2026: "anything we know about reality that we're trying to match to this theory of everything"). This page is Root Composition's answer sheet. **0 of 60 targets are met**: a target counts only when it is proved in Lean from the theory's own starting points, so the check fails on purpose until the theory is finished.

![Root Composition against Reality Check: one square per target, coloured by how far the theory gets](reality-check.svg)

| How far | Targets |
|---|---|
| partly shown | 18 |
| borrowed | 10 |
| forced fit | 4 |
| not yet | 28 |

## Run it

On GitHub: the **Actions** tab, then **Reality Check**, then **Run workflow**. It builds the library, fetches the targets from the Reality Check repo, prints every target as MET or OPEN and fails while any is open. That red mark is the to-do list, not a broken build; normal CI never runs it.

Locally, with the library built (`bash lean-library/build.sh`) and the Reality Check repo checked out next to this one, the steps are the ones in `.github/workflows/reality-check.yml`.

## The best next target

**M1, something that lasts and moves.** Masses (M3), identical particles (M7), exclusion (M6), spin on a particle (M5), antiparticles' masses (M8), decay rates (M2) and sizes (M11) all need a lasting object first. Today kept turns last on a cold net but never move, and move on a warm net but never last (C75, C99, C100).

## Every target

The wording of each target is the Reality Check repo's ([TARGETS.md](https://github.com/BrennanRPope/reality-check/blob/main/TARGETS.md)); the answers are in `lean-library/RootCompositionRealityCheck.lean`, and this page is written from it by `tools/reality_check.py`. Claim ids (C..) point to [CLAIMS.md](CLAIMS.md).

### Matter and particles

| Id | What reality shows | Root Composition | Where it stands |
|---|---|---|---|
| M1 | Some particles last indefinitely: the electron and the proton have never been seen to decay. | partly shown | Kept turns last on a cold net but never move (C75, C99); on a warm net they move but none lasts, and no travelling bump keeps its shape (4.4.29.33, C100). No thing yet both lasts and moves. |
| M2 | Unstable particles decay at random, each kind with its own fixed half-life, so a sample falls off exponentially. | partly shown | The cheapest kept turn cannot decay (proved). No half-lives or exponential decay yet. Lean: `KeptTurns.cheapest_cannot_decay`. |
| M3 | Particles come in a few discrete kinds, and every particle of a kind has the same mass. | not yet | The axioms fix no mass: a lone turn's cost grows without limit, and the only gap comes from a borrowed knob (C89). |
| M4 | Charge comes in whole steps of the electron's charge; quarks carry thirds and are never seen alone. | forced fit | Turn counts are whole by construction; charge in thirds comes from three coils chosen to match (C94, forced fit). |
| M5 | Matter particles have spin one half: a full turn flips their sign and only two full turns bring them back. | partly shown | A held turn flips at one full turn and returns at two (proved), but there is no lasting particle to carry it (M1). Lean: `Whirl.two_pi_lift`, `Whirl.four_pi_lift`. |
| M6 | Two identical spin-½ particles never share a state (exclusion), while whole-spin particles bunch. | not yet | Nothing yet on exclusion or bunching. |
| M7 | Particles of one kind are exactly identical: swapping two changes nothing measurable. | not yet | Waits on a lasting particle (M1). |
| M8 | Every particle has an antiparticle with the same mass and opposite charge, and a pair can annihilate into light. | partly shown | Every kept turn has an opposite at the same cost (C89), and on a warm net a pair always meets and unwinds (4.4.29.33.3.1). Light from it, and masses to compare, wait on M1. |
| M9 | Matter comes in three copies (generations) that differ only in mass. | not yet | Nothing yet. |
| M10 | Quarks are confined: they come in colourless threes and pairs, and pulling them apart makes new particles, not free quarks. | forced fit | Quarks never alone comes out with coils chosen to match, but three quarks don't cancel and there is no string (C92, C94, C97). |
| M11 | Particles have definite sizes: the electron shows none down to about 10⁻¹⁸ m, while the proton's charge radius is about 0.84 fm. | borrowed | A particle's width comes only from a borrowed size-holding knob (C86, C89); without it, about 7 cells (C91). |
| M12 | The universe holds far more matter than antimatter. | not yet | Nothing yet. |

### Forces

| Id | What reality shows | Root Composition | Where it stands |
|---|---|---|---|
| F1 | Charges pull or push as 1/r², and light is a wave of the same field. | partly shown | Boosting the wave equation is a step of the operation (proved, a reframing of known math). The 1/r² pull and the field itself are not derived. Lean: `Electromagnetism.wave_cross_zero_iff`. |
| F2 | The weak force acts only on left-handed matter (parity is broken). | not yet | Nothing yet. |
| F3 | The strong force binds quarks into protons and neutrons, weakens at short range and strengthens at long range. | forced fit | Binding grows with the log of distance, not in step with it; the coils were chosen to match (C92, C94, C97). |
| F4 | Forces are carried by whole-spin particles: the photon, the W and Z, and gluons. | not yet | Nothing yet. |
| F5 | Particles get their masses from a field whose quantum is a spin-0 boson. | not yet | Nothing yet. |

### Gravity

| Id | What reality shows | Root Composition | Where it stands |
|---|---|---|---|
| G1 | Everything falls the same way, whatever it is made of. | partly shown | Gravity enters as each place's clock rate, which anything with a clock reads the same way (C69, C70). That matter is made of the net's turns isn't shown. |
| G2 | Gravity pulls as 1/r² at long range, grows with mass and never cancels. | borrowed | Comes with Einstein's equation, which the relabelling-fair frame gives; fairness to sliding points in 4D is borrowed (C80, C81). |
| G3 | Light grazing the Sun bends. | borrowed | 1.751 arcseconds with nothing tuned (C69), but on the working assumption that relabelling points costs nothing, which at this order makes the theory general relativity; and the measured value is fitted through PPN's γ. Both make it borrowed, so a Lean proof of the number would not make it count. Lean: `SyncStretch.frame_sync_gamma_one`. |
| G4 | Mercury's orbit turns faster than Newton's pull from the other planets explains. | borrowed | 42.98 arcseconds a century (C69), on the same working assumption as G3, and the measured residual comes from ephemerides fitted in the PPN framework, so it is borrowed twice over. |
| G5 | Clocks run slower lower down in a gravitational field. | borrowed | The price of energy at a place is its clock rate (proved), which reads as the gravitational redshift (C70), compared with raw clock measurements. But that every mass slows clocks the same way is put in, the borrowed piece of docs/AXIOMS.md section 4, so the slowing itself is borrowed. Lean: `BudgetPrice.shadow_price_is_potential`. |
| G6 | Orbiting pairs lose energy to gravitational waves, which travel at light speed with two polarizations. | borrowed | Waves come with Einstein's equation from the relabelling-fair frame (C80), which borrows fairness to sliding points (C81). |
| G7 | Black holes exist: they merge, ring down and cast shadows. | borrowed | The spinning hole is Kerr's and rings as GW250114 did, through the relabelling-fair frame (C80, C81). The earlier exponential patch rang about 15% low and was retired (C79). |
| G8 | A spinning mass drags the space round it. | borrowed | Comes with the Kerr solution (C80). |
| G9 | Galaxies spin faster at their edges than their visible matter explains. | not yet | Nothing yet. |

### Light, the speed limit and moving frames

| Id | What reality shows | Root Composition | Where it stands |
|---|---|---|---|
| L1 | There is one top speed, the same for every observer. | partly shown | Velocity addition is the operation, and its walls are the light cone ±c (proved, a reframing). The dial that gives a finite top speed is chosen, not derived. Lean: `Relativity.dop_vel`, `Relativity.landscape_walls`. |
| L2 | The laws are the same in every moving frame: there is no preferred frame. | borrowed | Fairness to turning frames comes from the axioms; fairness to sliding points in 4D stays borrowed (C81). |
| L3 | Space has three directions and time has one. | partly shown | Complex values give one time and three space directions (C47, C82), but only with flagged axioms 6 and 7. |
| L4 | Nothing outruns light, and causes come before their effects. | partly shown | In the log a change spreads at most one cell per step, a light cone (proved; C56). That causes come first rests on the log being append-only (C25, a hypothesis). Lean: `GrownHelix.light_cone`. |
| L5 | Moving clocks run slow and moving rulers shorten. | partly shown | Follows from velocity addition at the chosen dial (C10), so it shares L1's gap. |
| L6 | Two boosts in different directions leave a rotation (Thomas precession). | partly shown | Two boosts leave the Thomas twist with tan(ω/2) from the operation's cross term (proved, a reframing; C11). Shares L1's chosen dial. Lean: `TwistedBoosts.twist_half_angle`. |

### Quantum behaviour

| Id | What reality shows | Root Composition | Where it stands |
|---|---|---|---|
| Q1 | Order matters: measuring position then momentum is not the same as measuring them the other way round. | partly shown | Maps on different dials don't commute (proved; C06). Measurement itself isn't built from the axioms. Lean: `CircleOp.LawNonComm.order_gap`, `CircleOp.LawNonComm.quat_order_matters`. |
| Q2 | Single particles interfere with themselves, even sent one at a time. | partly shown | Feynman's path sum is the operation at k = i (C15, C61, C65); a single particle to interfere waits on M1. Lean: `Checkerboard.circ_chain`. |
| Q3 | Odds are the squared size of an amplitude (the Born rule). | partly shown | For a pair read at two ends, the rule is forced to the half turn (1 + cos θ)/2 (C72), on flagged axioms 6 and 7. Not shown in general. Lean: `Entanglement.half_turn_trades_nothing`. |
| Q4 | Amplitudes need complex numbers; real ones are not enough. | forced fit | Complex values are picked out by axioms 1 to 3 together with flagged axioms 6 and 7 (C82, checked numerically). FORCED FIT: axioms 6 and 7 are the two readings found to make complex values fall out, so using them to get complex values is a fit to this target, not a derivation. |
| Q5 | Entangled pairs beat Bell's limit of 2, up to 2√2, and still send no signal. | partly shown | The axioms alone stay within Bell's 2 (proved; C71). The half-turn rule reaches exactly 2√2, never more, and sends no signal (proved Dec 2; C72). Getting the half-turn rule still needs flagged axioms 6 and 7 (C98) and the append-only log (C25, a hypothesis), so it can't count yet. Lean: `Entanglement.chshFixed_pm`, `Entanglement.half_turn_never_more`, `Entanglement.half_turn_reaches`, `Entanglement.half_turn_no_signal`. |
| Q6 | A measurement gives one definite result. | not yet | An append-only log keeps one record (C25, a hypothesis); collapse fits it only as bookkeeping (C60). |
| Q7 | Energy comes in quanta set by Planck's constant, and bound systems have discrete levels. | borrowed | Energy is read as a turning rate (C14, a position), so E = ħω is built in, not derived. No discrete levels yet. |
| Q8 | The electron's magnetic moment is g/2 = 1.00115965218059(13). | not yet | Nothing yet. |
| Q9 | Position and momentum can't both be sharp: the product of their spreads is at least ħ/2. | not yet | Nothing yet. |

### Time, heat and information

| Id | What reality shows | Root Composition | Where it stands |
|---|---|---|---|
| T1 | Time has a direction: we remember the past, not the future. | not yet | The operation gives no arrow of time (proved; C27, C35). An arrow comes only from the log being append-only (C25), a hypothesis. Lean: `GrownHelix.undo_comp`, `TwoWayDial.time_symmetric`. |
| T2 | The entropy of a closed system never falls (the second law). | not yet | Carnot's step is a step of the operation (C18), but the second law isn't derived. |
| T3 | Erasing a bit of information costs at least kT ln 2 of heat. | not yet | Nothing yet. |
| T4 | Closed quantum systems lose no information: their evolution can be undone. | partly shown | Every write of the log reads back exactly (proved; C29). That the universe is such a log is a hypothesis (C25). Lean: `WrittenEdge.write_reads_back`. |

### What is conserved

| Id | What reality shows | Root Composition | Where it stands |
|---|---|---|---|
| C1 | Energy is conserved. | partly shown | A lossless net keeps its starting cost (C91). No energy tied to time yet. |
| C2 | Momentum is conserved. | not yet | Nothing yet. |
| C3 | Angular momentum is conserved. | not yet | Nothing yet. |
| C4 | Electric charge is conserved. | partly shown | Kept-turn counts add up across any split (proved), so the total is kept. That kept turns are electric charge isn't shown. Lean: `KeptTurns.total_append`. |

### The universe as a whole

| Id | What reality shows | Root Composition | Where it stands |
|---|---|---|---|
| K1 | The universe expands: farther galaxies recede faster. | not yet | Nothing yet. |
| K2 | The expansion is speeding up. | not yet | Nothing yet. |
| K3 | Space is filled with light from a hot, even early universe, the same in every direction to 1 part in 10⁵. | not yet | Nothing yet. |
| K4 | The light elements formed in the first minutes: about a quarter of ordinary matter is helium. | not yet | Nothing yet. |
| K5 | Galaxies and clusters grew from small early ripples. | not yet | Nothing yet. |
| K6 | Space is close to flat on the largest scales. | not yet | Nothing yet. |

### The numbers nature picked

| Id | What reality shows | Root Composition | Where it stands |
|---|---|---|---|
| N1 | Electromagnetism's strength, the fine-structure constant α. | not yet | Nothing yet. |
| N2 | The proton is 1836.15267343 times as heavy as the electron. | not yet | Nothing yet. |
| N3 | The muon is 206.7682830 times as heavy as the electron. | not yet | The only knob-free try, squared turn counts, misses the muon's and tau's ratios by about 5% (C89). |
| N4 | Gravity is extremely weak: between two protons it is about 10³⁶ times weaker than their electric push. | not yet | The cell fixes only cell/tick = c; its size needs ħ and G (C53). |
| N5 | The vacuum's energy (the cosmological constant) is tiny, about 10⁻¹²² in Planck units. | not yet | Nothing yet. |

## The five quick wins, honestly (Dec 2, 2026)

Brennan asked to start on the targets that were already checked by script and only needed Lean ("Quick wins first"). There were five: light bending (G3), Mercury (G4), clocks slowing lower down (G5), complex amplitudes (Q4) and Bell's limit beaten up to 2√2 (Q5). Reading each one back to what it rests on, none could be made to count by a Lean proof alone, and that is the result of the round:

- **G3 and G4, light bending and Mercury: borrowed.** Both numbers come out with nothing tuned (C69), but they rest on one working assumption, that syncing frames charges nothing for relabelling points, and kept fair at every order that assumption gives Einstein's equation (C80), so at this order the theory agrees because it is general relativity. And the measured values are themselves fitted: light bending is reported as the PPN parameter γ and Mercury's 43″ is a residual from ephemerides fitted in the PPN framework. By the testing rule (CONTRIBUTING.md) the comparison is borrowed, so proving the number in Lean would not make it count.
- **G5, clocks slow lower down: borrowed.** The price of energy at a place is its clock rate, proved in Lean (C70). But that every mass slows clocks the same way is put in by hand, the borrowed piece in docs/AXIOMS.md section 4, and that is the slowing itself.
- **Q4, complex amplitudes: forced fit.** Axioms 1 to 3 with flagged axioms 6 and 7 pick complex values (C82). But axioms 6 and 7 are the two readings that were found to make complex values fall out, so getting complex values from them is a fit to this very target.
- **Q5, Bell's limit beaten up to 2√2: partly, and the Lean part is new.** This round proved in Lean that the half-turn reading rule caps the CHSH sum at 2√2 (8 − S² is a sum of squares, Tsirelson's bound), reaches it exactly at the usual settings, and sends no signal (`Entanglement.half_turn_never_more`, `half_turn_reaches`, `half_turn_no_signal`, beside the old `chshFixed_pm` for Bell's 2). What stands between Q5 and met is upstream: the half-turn rule comes from flagged axioms 6 and 7 (C98) and the append-only log (C25, a hypothesis). If both were derived, or if flagged axioms were taken as the theory's own starting points and C25 were proved, Q5 would count.

So the score stays at zero, and the shortest road off it is Q5's two upstream pieces, not more Lean on the numbers.

## Assumptions

- An answer is labelled by the claims it cites in docs/claims.csv; where a claim rests on flagged axioms or a working assumption, the note says so.
- Proved means a named Lean theorem exists in the library. The run checks the names, not that each theorem means what the note says; that is for a reader to judge.
- The target list is not finished. Ids are permanent in the Reality Check repo.

## Known vs new

The targets are known physics, with sources in the Reality Check repo. Most proved answers here are reframings of known mathematics (velocity addition, the Thomas twist, quaternion turns). Checking a theory against a public, machine-run list of observations is a known idea in spirit; this list and its Lean form are new.
