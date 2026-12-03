# Reality Check: where Root Composition stands

[![Reality Check](https://img.shields.io/endpoint?url=https%3A%2F%2Fraw.githubusercontent.com%2FBrennanRPope%2Froot-composition%2Freality-check-results%2Fbadge.json)](https://github.com/BrennanRPope/root-composition/blob/reality-check-results/REALITY-CHECK.md)

Reality Check is a public, theory-neutral list of things we know about reality, from particles to the whole universe, kept in its own repo so any theory of everything can be run against it: [github.com/BrennanRPope/reality-check](https://github.com/BrennanRPope/reality-check) (Brennan, Dec 2, 2026: "anything we know about reality that we're trying to match to this theory of everything"). A target counts as met only when it is proved in Lean from the theory's own starting points.

**The live score** is on the [score page](https://github.com/BrennanRPope/root-composition/blob/reality-check-results/REALITY-CHECK.md): every target with Root Composition's answer, a tally and this picture. On Dec 2, 2026 it was 0 of 60 met (5 checked but not in Lean, 17 partly shown, 7 borrowed, 3 forced fits, 28 not started).

![Root Composition against Reality Check: one square per target, coloured by how far the theory gets](https://raw.githubusercontent.com/BrennanRPope/root-composition/reality-check-results/reality-check.svg)

## How it runs

- **The answers** are in [`lean-library/RootCompositionRealityCheck.lean`](../lean-library/RootCompositionRealityCheck.lean), one per target, with the evidence and the Lean theorems behind it. Theorem names are written so the file stops compiling if one is renamed. Labels follow [docs/claims.csv](claims.csv), and the claim ids are in the notes.
- **The run** is [`.github/workflows/reality-check.yml`](../.github/workflows/reality-check.yml), which hands the answers to Reality Check's reusable workflow. It runs on every push to main, once a day (skipped when neither this repo nor the target list has changed) and by hand from the Actions tab. It builds the library, compiles the latest targets next to it, runs the answer sheet and publishes the score page, picture and badge to the `reality-check-results` branch.
- **It reports without blocking.** The job passes while targets are open; it fails only if the answer sheet stops building. Normal CI doesn't run it.
- **Generic pieces live in Reality Check** (Brennan, Dec 2, 2026: "if we find something that might be generic, let's push that to the reality check repo"). The workflow, the score-page writer and the badge are there for any theory; only the answer sheet is Root Composition's.

## The best next target

**M1, something that lasts and moves.** Masses (M3), identical particles (M7), exclusion (M6), spin on a particle (M5), antiparticles' masses (M8), decay rates (M2) and sizes (M11) all need a lasting object first. Today kept turns last on a cold net but never move, and move on a warm net but never last (C75, C99, C100).

## Rounds so far, honestly

- **The five quick wins (Dec 2, 2026).** Brennan: "Quick wins first". Five targets were checked by script and seemed to need only Lean. None could be made to count: light bending (G3) and Mercury (G4) rest on the relabelling-fair frame, which at this order is general relativity, and their measured values are fitted through PPN, so both are borrowed; clocks slowing lower down (G5) rests on the hand-added "every mass slows its clock the same way", borrowed; complex amplitudes (Q4) come from axioms 6 and 7, which were found to make complex values fall out, a forced fit; Bell's limit beaten up to 2√2 (Q5) is now proved in Lean (cap, reached, no signal) but rests on flagged axioms 6 and 7, so partly.
- **The append-only log (Dec 3, 2026).** Brennan: "Append-only log", the gap behind "causes before effects" (L4) and "information is preserved" (T4). With flagged axiom 5 the last two entries fix the whole past, so nothing is erased off the wall, and reading back costs ln(1/μ) per clock per step when the memory dial μ < 1 (proved; C102, [4.4.30](../topics/4__gravity/4_4__time-study/4_4_30__append-only-from-axioms/README.md)). But reading back is the same write with dial 1/μ, so which way is the future stays one bit outside the axioms. Both targets stay partly: the proofs rest on flagged axiom 5, and the arrow isn't derived.

After both rounds the score is still 0 of 60 (18 partly shown, 10 borrowed, 4 forced fits, 28 not started).

## Assumptions

- An answer is labelled by the claims it cites in docs/claims.csv; where a claim rests on flagged axioms or a working assumption, the note says so.
- Proved means a named Lean theorem exists in the library. The run checks the names, not that each theorem means what the note says; that is for a reader to judge.
- The target list is not finished and lives in the Reality Check repo, where ids are permanent. The score page always uses its latest version.

## Known vs new

The targets are known physics, with sources in the Reality Check repo. Most proved answers here are reframings of known mathematics (velocity addition, the Thomas twist, quaternion turns). Checking a theory against a public, machine-run list of observations is a known idea in spirit; this list and its Lean form are new.
