# Changelog

Each `## vX.Y.Z` section below becomes the notes of that GitHub release (and its Zenodo version).

## Version history

A version changes only when VERSION is bumped, not with each commit. Every new DOI Zenodo mints gets a row here. The all-versions DOI [10.5281/zenodo.24539304](https://doi.org/10.5281/zenodo.24539304) always points to the newest release.

| Version | Released | DOI | What changed |
|---|---|---|---|
| [v0.4.0](#v040) | Nov 29, 2026 | [10.5281/zenodo.24660408](https://doi.org/10.5281/zenodo.24660408) | Headline: the law reaches every useful shape (DRAFT): one system of knobs, the law's own equations for Q⁵ and K3, and the law forcing all four knobs. Also one equation for the time helix, the naming pass (NAMES.md), Navier–Stokes rounds 6 to 10 ending at Miller's proved blow-up, spinning-river rounds 35 to 40, the strong-coupling hunt behind gravity's weakness, a Mathlib map of 17 modules, the DRAFT label limited to open work, and a narrower per-push CI. Lean library 3,960 theorems in 183 modules. |
| [v0.3.0](#v030) | Nov 28, 2026 | [10.5281/zenodo.24622769](https://doi.org/10.5281/zenodo.24622769) | Headline: what time could be (time study, DRAFT). Also the quantum–gravity bridges study, unimodular gravity, the Navier–Stokes blow-up hunt and the known-vs-yours tally. Lean library 3,957 theorems in 183 modules; CI split into three quick jobs. |
| [v0.2.0](#v020) | Nov 27, 2026 | [10.5281/zenodo.24589932](https://doi.org/10.5281/zenodo.24589932) | Headline: shared-centre fractals (new ties, DRAFT). The two-layer names (Fused Hyperoperation Algebra and Affine Composition Theory), 89 new topic folders, a Mathlib version of the library. Lean library 3,875 theorems in 181 modules. |
| [v0.1.0](#v010) | Nov 25, 2026 | [10.5281/zenodo.24539305](https://doi.org/10.5281/zenodo.24539305) | First public release: the a + b + k·ab framework, a Lean library of 3,003 theorems in 119 modules, lens results for gravity and electromagnetism, and the licenses. |

## v0.4.0

Fourth release, one day after v0.3.0 (Nov 28 to Nov 29, 2026). Checked by its own scripts, not reviewed by anyone outside the project, and not claimed as a discovery unless proved. From this release on, **DRAFT** marks a page that is still being worked on or holds an open lead; pages whose result is settled, closed leads included, are published without it and listed under "Finished explorations" in [INDEX.md](INDEX.md).

### Headline: the law reaches every useful shape (DRAFT)

- One system of knobs (topics/shapes/shape-knobs/): five topological knobs (rungs, holes, twists, gluing twist, cell attaching), combined by a + b + k·ab, plus the geometry dials, reach the useful shapes; Q⁵, K3 and exotic spheres were left outside.
- The law reaches the ones the knobs missed (topics/shapes/law-reaches-shapes/): with k read as the degree of the equation that cuts a shape out, −1 composed n + 2 times at k = d gives its Euler number (all 64 shapes with n, d up to 8), and dimension and degree fix Q⁵'s twist list and K3's −E8 ⊕ −E8 ⊕ 3H grid.
- The law forces all four knobs (topics/shapes/law-forces-knobs/): several equations are divided differences of the same law power (330 shapes; K3 = 24 three ways), cone pinches fill the holes knob between whole counts, Hirzebruch's χ_y gives K3's signature with the plane law, and commuting Adams steps limit the number systems to four. Every useful shape on the list is reached.
- Along the way: a dial from the sphere to the doughnut (topics/shapes/sphere-to-torus-dial/), where the Euler number moves smoothly from 2 to 0 and composes by the law, and the 120-cell as the unwrapped form of Poincaré's dodecahedral space (topics/shapes/shape-dials/ section 8), now compiled in the Mathlib map.

### Also new since v0.3.0 (all DRAFT unless settled)

- One equation for the time helix (topics/physics/time-study/one-equation/), with six follow-up rounds and a summary, and a corrected Born page: any step that mixes the readings forces the square.
- Where gravity's weakness could come from (topics/physics/time-study/g-weakness/): the forces meet, what could fix the strong coupling at the Planck scale, whether spacetime's dimension near Planck could (it pins hypercharge, never the strong force; d = 4.021 would work, with no known mechanism), and the last door. No derivation of G yet.
- Navier–Stokes as crossing flat flows, rounds 6 to 10 (topics/big-problems/ns-two-planes/), ending with Miller's proved blow-up as the far end of a map (section 18).
- The spinning river, rounds 35 to 40 (topics/physics/gravity-from-theory/spinning-river/), ending with horizons that move.
- Naming pass: [NAMES.md](docs/NAMES.md), a credit glossary built around the affine dial names (homothety k, curvature dial d, ℓp exponent p, cubic form C); a +⁽ˢ⁾ b replaces B_s; figures relabeled.
- Known vs new: the running tally [KNOWN-VS-YOURS.md](docs/KNOWN-VS-YOURS.md) now has 149 items (79 known, 33 yours, 37 unsure), with the time study's rows and its Nov 28 lit check, and row Y7, the q → 1 slope of Bradley's q-MZVs, proved. It now counts toward the 1.0 known-vs-new rule.
- The bridge paper's Part 1.1, the rotation test, and twelve more time-study folders (probability to edge-pieces). The unimodular fit is not in this release; its pages point to the supernova data it used, on the data teams' own GitHub releases.
- Also: the q-deformation dial on words that start with 2, 1; new-force sections 16 and 17; spin-i-tie rounds 18 to 21 and a summary of rounds 13 to 17; three-body section 9, where an orbit's word does not fix its mean index; the Riemann chain operator; and the Nov 29 dial audit and dial map.

### The library and the build

- The shared Lean 4 library grew from 3,957 theorems to 3,960 in 183 modules. Still core Lean only, no `sorry`, only Lean's three standard axioms.
- The Mathlib map grew to 17 modules and 77 theorems with Cell120.lean.
- The repo is reorganized: the topics are now grouped into six folders (framework, shapes, physics, big problems, branches, reviews), and the extra top-level pages moved to docs/. Old folder addresses changed, and the 26 relative links that were broken now work.
- Ready for open-source contributors: the repo stands on its own (links to private pages now open copies inside the repo), the README opens by presenting the project as a standard toolkit for tricks people already use, leads are listed only when they clear five boxes (the full list is in [docs/LEADS.md](docs/LEADS.md)), a lens section collects nine settled results with their originators credited, an honest credits section names every originator and tool, and setup and contributor files are added (docs/SETUP.md, CONTRIBUTING.md, CODE_OF_CONDUCT.md, docs/GOVERNANCE.md, issue templates). A newcomer test on a fresh clone then found three Riemann checks still requiring the old DRAFT label, a research data file SETUP didn't say how to build, and a pass-count guard that missed some summary lines; all are fixed, with a few stale or contradictory docs.
- Per-push CI now runs only the Lean builds and the 18 framework checks; the research checks and slow runs are started by hand.

## v0.3.0

Third release, one day after v0.2.0 (Nov 27 to Nov 28, 2026). As before, almost everything new is marked **DRAFT**: checked by its own scripts and by CI, not reviewed by anyone outside the project, and not claimed as a discovery unless proved.

### Headline: what time could be (topics/physics/time-study/, DRAFT)

- One shared time axis survives a passing gravitational wave, provided each place's winding rate may change in time: a four-leaf pattern of faster and slower winding then carries the wave's whole tidal pull, and a rate fixed in time fails.
- Read as a composition chain (each point a function that passes its output to the next), the law gives the time axis's tilt, the arrow of time and the speed limit (tilt/). From the rate pattern, the wave's direction and c alone, the twist comes out as exactly i × the rate pattern, with no field equations (twist/). The four-leaf shape follows with one input added, "balanced for every observer", which is what Einstein's vacuum equation says for a wave (shape/).
- Everything here matches general relativity; there is no new prediction yet, and the parts marked ours have not yet been checked against the published literature. 35 checks across the four folders, all run in CI.

### Also new since v0.2.0 (all DRAFT)

- Unimodular gravity as the one place in gravity where the why-i derivation of i goes through unchanged (topics/physics/why-i/unimodular/; the physics is known, the reading is ours), and the why-i paper widened to a small bridge toward gravity (topics/physics/why-i/bridge-paper/).
- The quantum–gravity bridges as one study (topics/physics/bridges-study/), with its three candidate bridges run and four follow-ups, ending with the clock slowdown and the helix as the real and imaginary parts of one composition.
- The spinning river, rounds 23 to 34 (topics/physics/gravity-from-theory/spinning-river/), now 152 checks; the spin-i-tie study and its sub-studies (topics/physics/spin-i-tie/); Navier–Stokes as crossing flat flows, rounds 1 to 5, ending in a blow-up hunt that finds no blow-up in real flow (topics/big-problems/ns-two-planes/); every force as curvature (topics/physics/forces-as-curvature/); Riemann studies on the cusp tail, the cusp size and the k dial (topics/big-problems/riemann/); new-ties rounds 14 to 22; torsion as the law's order gap (topics/framework/torsion-dial/); and the physics bridges survey (topics/physics/physics-bridges/).
- A naming review (topics/reviews/naming-review/) and a running known-vs-yours tally, [KNOWN-VS-YOURS.md](docs/KNOWN-VS-YOURS.md): 65 known, 31 yours, 31 unsure.
- The Klein-bottle blow-up check is closed and kept as a one-time record, out of the automatic checks.

### The library and the build

- The shared Lean 4 library grew from 3,875 theorems in 181 modules to 3,957 in 183. Still core Lean only, no `sorry`, only Lean's three standard axioms.
- Per-push CI now runs the Lean builds and the quick, unit-test-style checks in three parallel jobs; the slow numeric runs moved to a separate workflow started by hand.

## v0.2.0

Second release, two days after v0.1.0 (Nov 25 to Nov 27, 2026). Most of what is new here is marked **DRAFT**: a first write-up, checked by its own scripts and by CI, but not reviewed by anyone outside the project. Nothing in this release is claimed as a discovery unless it is proved, and even the proved results below are unreviewed.

### Headline: shared-centre fractals (topics/framework/new-ties/, DRAFT)

- When several maps share a centre, the size (dimension) of the fractal they build solves one closed equation. On the line, Bárány and Verma (arXiv:2507.05835, 2025) already proved this formula for almost every choice of parameters; that part is theirs. The plane version, and exact sizes for whole families of specific examples on the line and in the plane, are ours.
- Proved here: the size is exactly min(d, D*) for an explicit dense family with any pattern of class sizes; any accidental collision drops the size below D*, with a concrete break; and on the collision surface, under three stated conditions, the size of a break is exactly min(1, s_F) (resting on Hochman 2014).
- Rounds 10 to 13 attack the original break: no second collision for whole ranges of bad pairs covering 72.7% of the windows (computer-assisted, exact), and for every bad pair with a ≤ 10⁶. The original break's exact size is still open; the write-up explains why this route cannot finish it.
- 58 Lean theorems in the library (Topics.NewTies, Topics.NewTies11) and 178 numeric checks, all run in CI.

### The library and the build

- The shared Lean 4 library grew from 3,003 theorems in 119 modules to 3,875 theorems in 181 modules. It is still core Lean only, with no `sorry` and only Lean's three standard axioms.
- A Mathlib version of the library, built in CI, plus a Mathlib map (sixteen modules, 71 theorems) linking our results to Mathlib's.
- CI now also compiles every topic's own Lean file and runs every topic's numeric checks (every `checks*.py` plus 80 other scripts) against their saved output.

### Names

- The project now has two layers: Fused Hyperoperation Algebra (the algebra: a ∘ₖ b = a + b + k·ab, the plane law, the hyperoperation rungs) and Affine Composition Theory (the theory built on it). Mult-add is now called the circle operation, its name in ring theory. The repository and citation keep the algebra's name until the 1.0 name question is settled.

### New write-ups (89 new topic folders, almost all DRAFT)

- Mathematics: the union-find and order dials, decrement paths, the q-deformation dial, the Riemann studies, Lee–Yang on the ℓp ball (partly proved), the Tate curve drafted for Mathlib, hypersphere and division algebras, hat primes, and dial surveys across shapes, ratios and odds.
- Physics bridges, all DRAFT and none claimed as new physics: the spinning river (rebuilding general relativity's slow-orbit field from three rules plus the field's own energy; it matches the known 2PN results, and no prior-art check has been done), the new-force study, the Conley and Conley–Zehnder indices on a three-body return map, Newton's G, three-body orders, the Klein-bottle flow, quantum-to-classical, and others.
- [INDEX.md](INDEX.md) lists every page with its status; [IN-PROGRESS.md](docs/IN-PROGRESS.md) logs what changed and when.

## v0.1.0

First public release of Fused Hyperoperation Algebra.

- The mult-add framework (a + b + k·ab) and the one-picture idea behind it.
- A shared Lean 4 library of 3,003 theorems in 119 modules, core Lean only, no `sorry`, standard axioms only.
- Lens results for general relativity and electromagnetism: where mult-add sits in gravity, and how light sets the dial q = −1/c². No new predictions are claimed.
- Licenses: Apache 2.0 for code (LICENSE), CC BY 4.0 for write-ups, figures and generated data (LICENSE-docs).
