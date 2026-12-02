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

## Light bending and Mercury, honestly

Both numbers come out with nothing tuned (C69), but three things keep them from counting as met. They are checked by script, not proved in Lean. They rest on one working assumption, that syncing frames charges nothing for relabelling points, and kept fair at every order that assumption gives Einstein's equation (C80), so at this order the theory agrees because it is general relativity. And the measured values are themselves fitted: light bending is reported as the PPN parameter γ and Mercury's 43″ is a residual from ephemerides fitted in the PPN framework, so by the testing rule (CONTRIBUTING.md) the comparison is marked borrowed.

## Assumptions

- An answer is labelled by the claims it cites in docs/claims.csv; where a claim rests on flagged axioms or a working assumption, the note says so.
- Proved means a named Lean theorem exists in the library. The run checks the names, not that each theorem means what the note says; that is for a reader to judge.
- The target list is not finished and lives in the Reality Check repo, where ids are permanent. The score page always uses its latest version.

## Known vs new

The targets are known physics, with sources in the Reality Check repo. Most proved answers here are reframings of known mathematics (velocity addition, the Thomas twist, quaternion turns). Checking a theory against a public, machine-run list of observations is a known idea in spirit; this list and its Lean form are new.
