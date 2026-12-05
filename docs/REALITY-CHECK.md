# Reality Check: where Root Composition stands

[![Reality Check](https://img.shields.io/endpoint?url=https%3A%2F%2Fraw.githubusercontent.com%2FBrennanRPope%2Froot-composition%2Freality-check-results%2Fbadge.json)](https://github.com/BrennanRPope/root-composition/blob/reality-check-results/REALITY-CHECK.md)

Reality Check is a public, theory-neutral list of things we know about reality, from particles to the whole universe, kept in its own repo so any theory of everything can be run against it: [github.com/BrennanRPope/reality-check](https://github.com/BrennanRPope/reality-check) (Brennan, Dec 2, 2026: "anything we know about reality that we're trying to match to this theory of everything"). A target counts as met only when it is proved in Lean from the theory's own starting points.

**The live score** is on the [score page](https://github.com/BrennanRPope/root-composition/blob/reality-check-results/REALITY-CHECK.md): every target with Root Composition's answer and its coloured label, a progress bar split by label, and this picture. On Dec 4, 2026 it is 2 of 60 derived (light's speed limit L1 and moving clocks L5): 16 partly derived, 5 adapted, 9 unproven, 28 not yet. On Dec 3 it was 0 of 60.

## The labels

Brennan, Dec 3, 2026: "I'm wanting to be able to see at a glance ... where we're at on a particular journey", "how much a theory or ... the whole theory fits with reality", with "labels that help us picture those things, and then maybe different colors". Each target's answer carries one label; the score counts only Derived, and the progress bar beside it shows the rest (no weighted score). Brennan renamed "borrowed" to "unproven" the same day ("Unproven's good"), and the repo's own pages follow ("I want those to follow, those labels to follow"). The labels and colours belong to Reality Check, so any theory gets them; the colours stay distinct with colour blindness.

| Label | Colour | What it means here | Repo words it matches |
|---|---|---|---|
| **Derived** | blue | proved in Lean from the axioms, with a typed proof of the target's goal; the only one that counts | a theorem row in [claims.csv](claims.csv) whose chain uses no flagged axiom or unproven piece |
| **Partly derived** | sky blue | some steps are proved in Lean or checked by script; the rest is open, or rests on a flagged axiom | proven or checked claims that don't reach the target, or rest on a flagged axiom ([AXIOMS.md](AXIOMS.md)) |
| **Adapted** | yellow | made to fit: an outside idea reworked into the theory's terms, or a piece chosen to match | FORCED FIT (the `forced-fit` column), and readings like C14 that rework a known rule |
| **Unproven** | orange | leaned on without proof here: another theory's result, data already processed through another theory (LIGO's GR-template fits, say), or our own unproved guess | unproven, formerly "borrowed" (docs/AXIOMS.md section 4, the testing rule's unproven comparisons) |
| **Not yet** | grey | nothing yet | open |

"Already known" and "new here" are a different question (is the mathematics in print?) and stay as they are: a derived answer can be a reframing of known mathematics. Brennan, Dec 3: an idea that came from another theory, once "incorporated into our theory ... we've proved it all in lean as one set of things", counts as Derived and keeps a credit note, like a citation; in the answer sheet that is `origin`, shown as "Originally from …". It stays Unproven while it is added by hand or rests on outside results.

![Root Composition against Reality Check: one square per target, coloured by how far the theory gets](https://raw.githubusercontent.com/BrennanRPope/root-composition/reality-check-results/reality-check.svg)

## How it runs

- **The answers** are in [`lean-library/RootCompositionRealityCheck.lean`](../lean-library/RootCompositionRealityCheck.lean), one per target, with the evidence, the Lean theorems behind it and, where an idea came from elsewhere, its origin. Theorem names are written so the file stops compiling if one is renamed. Labels follow [docs/claims.csv](claims.csv), and the claim ids are in the notes.
- **The run** is [`.github/workflows/reality-check.yml`](../.github/workflows/reality-check.yml), which hands the answers to Reality Check's reusable workflow. It runs on every push to main, once a day (skipped when neither this repo nor the target list has changed) and by hand from the Actions tab. It builds the library, compiles the latest targets next to it, runs the answer sheet and publishes the score page, picture and badge to the `reality-check-results` branch.
- **It reports without blocking.** The job passes while targets are open; it fails only if the answer sheet stops building. Normal CI doesn't run it.
- **Generic pieces live in Reality Check** (Brennan, Dec 2, 2026: "if we find something that might be generic, let's push that to the reality check repo"). The workflow, the score-page writer and the badge are there for any theory; only the answer sheet is Root Composition's.

## The best next target

**M1, something that lasts and moves**, now half done. Masses (M3), identical particles (M7), exclusion (M6), spin on a particle (M5), antiparticles' masses (M8), decay rates (M2) and sizes (M11) all need a lasting object first. Kept turns last on a cold net but never move, and move on a warm net but never last (C75, C99, C100). Since Dec 5 the light-speed writer with a turn weight both lasts (its total is kept) and moves below light speed, in one dimension, but it rests on axiom 6's tick and axiom 7's complex values, both still flagged, and nothing yet bars it from decaying, so M1 stays partly derived. Axiom 6's turns already follow from axiom 2's own zero (C119); the lever now is deriving the tick and axiom 7, the pure-math work, after which M1's writer and M5's four-part form can be looked at again for derived.

## Rounds so far, honestly

- **The five quick wins (Dec 2, 2026).** Brennan: "Quick wins first". Five targets were checked by script and seemed to need only Lean. None could be made to count: light bending (G3) and Mercury (G4) rest on the relabelling-fair frame, which at this order is general relativity, and their measured values are fitted through PPN, so both are unproven; clocks slowing lower down (G5) rests on the hand-added "every mass slows its clock the same way", unproven; complex amplitudes (Q4) come from axioms 6 and 7, which were found to make complex values fall out, a forced fit; Bell's limit beaten up to 2√2 (Q5) is now proved in Lean (cap, reached, no signal) but rests on flagged axioms 6 and 7, so partly.
- **The append-only log (Dec 3, 2026).** Brennan: "Append-only log", the gap behind "causes before effects" (L4) and "information is preserved" (T4). With flagged axiom 5 the last two entries fix the whole past, so nothing is erased off the wall, and reading back costs ln(1/μ) per clock per step when the memory dial μ < 1 (proved; C102, [4.4.30](../topics/4__gravity/4_4__time-study/4_4_30__append-only-from-axioms/README.md)). But reading back is the same write with dial 1/μ, so which way is the future stays one bit outside the axioms. Both targets stay partly: the proofs rest on flagged axiom 5, and the arrow isn't derived. (Axiom 5 was folded into axiom 6's tick on Dec 4, C113; see [AXIOMS.md](AXIOMS.md).)
- **The labels (Dec 3, 2026).** Every answer got a coloured label and, where the idea came from elsewhere, a credit note. Energy as a turning rate (Q7) moved from unproven to adapted: E = ħω is Planck's and Einstein's rule reworked into the operation's quantum dial (C14, a reading we hold), not taken over as it stands. The four forced fits (M4, M10, F3, Q4) show as adapted. Nothing else moved.

- **The first two met (Dec 4, 2026).** Brennan: "I feel like there's still a lot we could do to write lean proofs". The sheet had no model, so no goal could be proved for it. It now hands over two pieces: units (c = 1; c's value is units, C114) and a velocity kit, a velocity named by its Doppler factor D ≥ 0 with lift D², composed by multiplying, which is the operation (`LeaningHelix.Doppler.compose_is_operation`). With the wall = light speed core result (C114), light's speed limit (L1) and moving clocks (L5) are proved for that model in Lean, the goal's own statement checked by Lean, so both count as derived, credited to Einstein (1905) and Bondi's k-calculus. C114 rests on no flagged axiom. Displacements, influences and histories are not handed over yet, so L2, L3, L4 and L6 stay open: a velocity on one line can't show Thomas's twist (L6), and which way causes run is still one bit outside the axioms (L4, C102). Spin as the Dirac four-part form on the light-speed writer (findings 14 to 17) adds to M5's note but needs a lasting particle (M1), so it stays partly.

- **Something that lasts and moves (Dec 5, 2026).** Brennan, 8:17 PM CT Dec 4: "please do your best to advance all projects". The light-speed writer of findings 11 to 17, given a turn weight, is the Feynman checkerboard (a one-dimensional quantum walk). Lean now proves it lasts, one tick keeps its total weight on a ring (`LeaningHelix.Walker.step_keeps`), and moves below light, every plane wave obeys cos ω = c·cos k and its group speed stays at or below c < 1 (`tick_square`, `speed_below`). That is the first object on the sheet that does both, but its shape spreads like a free electron's (a kept total, not a held bump), it rests on axiom 6's tick and axiom 7 (both flagged), it is one dimension only, and the decay bar M1 asks for is not touched. M1 stays partly derived; the score doesn't move.

After these rounds the score is 2 of 60 derived (16 partly derived, 5 adapted, 9 unproven, 28 not yet).

## Assumptions

- An answer is labelled by the claims it cites in docs/claims.csv; where a claim rests on flagged axioms or a working assumption, the note says so. Anything resting on a flagged axiom is at most partly derived, since flagged axioms are unproven until derived.
- Credit notes (`origin`) name where an idea first appeared, from general knowledge of the history; they are citations for readers, not evidence.
- A met target (L1, L5) carries a Lean proof of Reality Check's own goal for the model the sheet hands over, so Lean checks what is proved. For the other answers the run checks only that the named theorems exist, not that each means what the note says; that is for a reader to judge.
- The model's velocity kit reads the lift as the Doppler factor squared (C114). That reading is a choice of ruler; a reader who rejects it rejects L1 and L5 with it.
- The target list is not finished and lives in the Reality Check repo, where ids are permanent. The score page always uses its latest version.

## Known vs new

The targets are known physics, with sources in the Reality Check repo. Most proved answers here are reframings of known mathematics (velocity addition, the Thomas twist, quaternion turns). Checking a theory against a public, machine-run list of observations is a known idea in spirit; this list and its Lean form are new.
