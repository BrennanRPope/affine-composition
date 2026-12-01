# Naming collisions

Some names and symbols in Fused Hyperoperation Algebra mean something else in standard mathematics, in physics, in
computing, or in Lean's mathlib library. This page lists every one we know of, so that a reader who meets one of ours
(or one of theirs) can tell which meaning is in play.

Version 0.1.0 used the old names below; the renames decided for 1.0 were applied in v0.2.0, and the table under
"What changed for 1.0" maps old to new. The rows after it describe the v0.1.0 names, so readers of either version can
follow. Every topic write-up that uses one of these names links here near its title (added Nov 28, 2026).

Last checked: 2026-11-25, against the repo at commit efa8013 and a fresh copy of mathlib4.

## What changed for 1.0 (decided Nov 25, 2026)

Brennan chose to follow the literature. Pages and the Lean library now use the names on the right. Version 0.1.0 and
its release notes keep the old names, so both columns stay here.

| Old (v0.1.0) | 1.0 | Why |
|---|---|---|
| mult-add, written ⊞, ✳ or ⊕ | the circle operation, ∘₁ on the page, ◯ in Lean (`circ`) | ring theory's name for a + b + ab (Perlis 1942, Jacobson 1945; mathlib `PreQuasiregular`) |
| weighted mult-add a ⊞ₖ b | the circle operation with dial k, ∘ₖ on the page, ◯[k] in Lean (`circK`) | k = 1 and k = −1 are the two ring-theory sign conventions; k = 0 is addition |
| ⊞ for the shifted add a + b + 1 | `sadd`, by name | one glyph, one meaning |
| ⊛ for rung 3 | `fexp`, by name | one glyph, one meaning |
| ⊛ for the operator circle operation | ◯ₒ in Lean (`opCirc`) | one glyph, one meaning |
| ⊕ for the two-dial law | ∘ₖ,d on the landscape pages; ⊕ kept only for relativistic velocity addition, which is physics' own symbol | ⊕ is a direct sum in mathematics and `Sum` in Lean |
| q, the plane's second dial | d | Coleman and McGuinness 1991 |
| B_s, the height-s operation | a +⁽ˢ⁾ b (picked Nov 25, applied Nov 29) | B_s reads as a Bernoulli number (B₂ = 1/6); Lean names such as `B_one` are unchanged |
| q = k + 1 | retired; Tsallis's index is written q_T = 1 − k | it clashed with the other q and with Tsallis |
| d in the zoom dial | s for the exponent (Σ rᵢ^s = 1), D for the dimension | Falconer and Hutchinson; Lapidus and van Frankenhuijsen; frees d for the plane |
| Lean `multAdd`, `wAdd`, `multAddInv`, `foldMA`, namespace `MultAdd`, module `MultAddRing` | `circ`, `circK`, `circInv`, `foldCirc`, namespace `CircleOp`, module `CircleRing` | the old names still work for one minor release as deprecated aliases (`Deprecated.lean`) |

The rows below describe the v0.1.0 names.

## Symbols

| Symbol | What it means here | What it means elsewhere | Where it appears here | Since |
|---|---|---|---|---|
| ⊞ | Mult-add, a ⊞ b = a + b + ab. It is the scoped Lean notation in `Base.lean` and appears about 1,630 times in the repo. **It has two other meanings inside this project too:** the rung-1 shifted add a + b + 1 in one `Rungs.lean` comment, and the product `MARing.madd` in `MultAddRing.lean`. | Mathlib: the biproduct X ⊞ Y of two objects in a category. Mathlib chose ⊞ because ⊕ was already taken. | `Base.lean`, most write-ups, `Rungs.lean`, `MultAddRing.lean` | v0.1.0 |
| ⊕ | Mult-add, in the README header and in `Rungs.lean`. Also the whole two-dial law (a + b + k·ab)/(1 − q·ab) on the landscape pages. | Lean core: the sum of two types, α ⊕ β. In mathematics generally: direct sum. In computing: exclusive or. | README, `Rungs.lean`, landscape and proof-engine pages | v0.1.0 |
| ⊛ | Two meanings here: the rung-3 operation in `Rungs.lean` comments, and mult-add itself (`opMA`) in `FunctionalAnalysis.lean`. | Mathlib: Day convolution of functors, and applying a stream of functions. In analysis and signal processing: convolution. | `Rungs.lean`, `FunctionalAnalysis.lean`, about 300 uses | v0.1.0 |
| ✳ | Mult-add. It is declared locally in about 80 Lean files and used in most write-ups (about 1,970 uses). | No use found in mathlib, but mathlib's character linter does not allow it, and Lean's editor has no shortcut for it. | Most of the repo | v0.1.0 |

## Letters

| Letter | What it means here | What it means elsewhere | Where it appears here | Since |
|---|---|---|---|---|
| m, the slope | The slope of an element's line y = m·x + b: for the element a on dial k, m = 1 + k·a (the lift). See [0.7](../topics/0__trunk/0_7__slope-intercept/README.md). | School algebra's slope, which is the meaning we borrow. **Inside the project m is also a mass** (physics pages) and a running index (Σ k^(m−1) e_m on the ladder and symmetric-function pages). Pages that need both write "slope m" or m_a. The word "slope" also names v = V/U, the direction of a two-number lift U + V·ε (0.4.4 round 3, 0.7 step 6), which keeps the letter v. | 0.7 page, README opening, docs/NAMES.md | v0.6.0 |
| b, the intercept | The intercept of an element's line y = m·x + b: for the element a, b = a ("an element is its own intercept"). | School algebra's intercept. **Inside the project b is also the law's second element** in a ∘ₖ b. Where both are on one line the 0.7 page writes the second element's slope and intercept as m_b and b_b, or renames the elements a₁, a₂. | 0.7 page, README opening, docs/NAMES.md | v0.6.0 |
| q, as q = k + 1 | A second name for the dial k, shifted by 1. | Tsallis statistics uses q for the same family with **q_Tsallis = 1 − k**, so our q is 2 − q_Tsallis. Our q = 2 is their q = 0, for example. Also, q in q-analogs (q-binomials, quantum groups) is a base, an unrelated quantity. | Dial survey, information theory pages | v0.1.0 |
| q, the plane's second dial | The d-like dial in the law (a + b + k·ab)/(1 − q·ab). In relativity q = −1/c², as the v0.1.0 notes say. | Coleman and McGuinness (1991) call this dial d, with the same sign. **Inside the project it clashes with the other q** (the line above). | Landscape, relativity and electromagnetism pages, v0.1.0 release notes | v0.1.0 |
| k | The dial in a + b + k·ab, defined on whatever quantity is being composed. Pages that compose **weights** have k = +1 for "at most once". Pages that compose **probabilities** (or use the factor (1 − kz)^(−1/k)) have k = −1 for "at most once". Both are correct, because weights composing by k means probabilities compose by −k (proved in `Conventions.lean`). | Shirai and Takahashi's α for determinantal processes matches our probability side (α = −1 is determinantal, which is fermions). Tsallis's q matches 1 − k. In physics k often means Boltzmann's constant, and in algebra it often means a field. Ours means neither. | Every page with a dial | v0.1.0 |
| d (proposed for 1.0, not adopted) | The proposed new name for the plane's second dial, matching Coleman and McGuinness. | **It would clash with d for dimension in the zoom dial** (Moran's equation x(d) = 1). The zoom dial was added after v0.1.0. This has to be settled before d is adopted. | Proposed only; zoom dial uses d for dimension | not released |
| d in `topics/1__dials/1_8_2__entropy-topology/` (two meanings on one page) | The curvature dial d in (x + a + kax)/(1 − dax). | The **Jensen degree** d in Griffin–Ono–Rolen–Zagier's J^{d,n} (kept for the literature). That page writes "Jensen degree d" or J^{d,n} whenever the second meaning is meant. | `topics/1__dials/1_8_2__entropy-topology/` §8, `jensen.py` | Nov 27, 2026 |
| s (four meanings) | **Height s** of a rung law (the dial s in the dial audit and fractional rungs). **Trial exponent s** in Σ rᵢˢ = 1 (the zoom dial, D at the root). **Riemann's s** in ζ(s) in the number-theory pages. **The unit's square s** in ε² = s, the 1 → 2 step of the law at more levels (s < 0 complex, 0 dual, > 0 split-complex; s = 1/c² there). | Moran and Falconer use s for the trial exponent; Riemann uses s. The derived-dial catalogue writes the prime-dial exponent as σ (t_p = p^−σ) to keep it apart from height s. | `topics/1__dials/1_1_3__dial-audit/`, `topics/1__dials/1_5_1__ratio-dial-survey/`, Riemann rounds, `topics/0__trunk/0_4_4__law-at-levels/` | Nov 26, 2026; fourth Nov 30 |
| q, the Tate parameter | In `lean-library-mathlib/MathlibCandidates/TateCurve.lean`: the variable of the power series ring `R⟦q⟧` (written `X` in Lean, as Mathlib does), the nome q = e^(2πiτ) of modular forms. | Standard in number theory (Tate, Silverman). **Inside the project it clashes with both q's above**, and with q in q-analogs. | `MathlibCandidates/` | Nov 27, 2026 |
| E₄, E₆ | `TateCurve.E₄ R`, `TateCurve.E₆ R`: the Eisenstein series 1 + 240s₃ and 1 − 504s₅ as formal power series. | Mathlib: `ModularForm.E₄`, `ModularForm.E₆` are the same series as modular forms (functions on the upper half plane; `TateCurve.qExpansion_E₄` links them), and `E₆` is also a Coxeter–Dynkin type (`CoxeterMatrix.E₆`). The `TateCurve` namespace keeps the Lean names apart. | `MathlibCandidates/` | Nov 27, 2026 |
| α(n), α_k | The inverse Ackermann function and its hierarchy (each α_k undoes one rung of the ladder), on the union-find page. | Shirai and Takahashi's α for α-determinantal processes (see the k row); Lean's type variable α; fine-structure constant in physics. | `topics/1__dials/1_6_5__union-find/` | Nov 27, 2026 |
| a, as a = k^(−1/2) | The Lee–Yang edge coupling, on the union-find page. | Elsewhere in this repo a is the first argument of the fused operation fused_n(a, b) (the same page uses both: Ackermann is fused_n at a = 1). In Lee–Yang papers the coupling is usually written t or e^(−2βJ). | `topics/1__dials/1_6_5__union-find/` | Nov 27, 2026 |
| Δ, the mean index | The mean Conley–Zehnder index of a periodic orbit, the index gained per lap on average, on `topics/6__big-problems/6_4_4__three-body-conley/` (section 9), following Salamon and Zehnder. | **Inside the project Δ is the dial discriminant** k² − 4d (curvature κ = −Δ/4) on the dial and conic pages. Elsewhere Δ is the Laplacian, a finite difference or a discriminant. The three-body page always says "mean index Δ". | `topics/6__big-problems/6_4_4__three-body-conley/` | Nov 29, 2026 |

## Words

| Word | What it means here | What it means elsewhere | Since |
|---|---|---|---|
| mult-add | a + b + ab. The standard algebra names are the circle operation or quasi-regular product (Perlis 1942, Jacobson 1945). Mathlib has it as `PreQuasiregular`, written y + x + xy. | In computing, "multiply-add" and "multiply-accumulate" mean a·b + c, a different operation. | v0.1.0 |
| Fused (in the project name and in "fused exponent", "fused tetration") | An ordinary operation conjugated by x ↦ 1 + x. For example, fused exponent = (a + 1)^(b + 1) − 1. | In computing, "fused multiply-add" (FMA) is the rounding-once a·b + c instruction. In physics, "fusion" means fusion rules and fusion categories. | v0.1.0 |
| wall | The point a = −1/k where 1 + k·a = 0, so there is no way back (inverse). | "Walls" and "wall-crossing" in geometry and string theory (stability conditions) are unrelated. | v0.1.0 |
| affine Lie algebra (avoid) | Not used. The law's y = mx + b with slope from a Lie group is the inhomogeneous group G ⋉ V ([0.4.5](../topics/0__trunk/0_4_5__law-across-lie-families/README.md)). | Affine Kac–Moody algebras (Kac, *Infinite-dimensional Lie algebras*). | v0.6.0 |
| Cayley (three meanings) | On 0.4.5, the Cayley transform (I + kA)(I − kA)⁻¹, the slope of A ∘ₖ (undo of −A). | A Cayley group (Lemire–Popov–Reichstein 2006) has an equivariant birational map to its Lie algebra; Cayley–Dickson is the number-system ladder; Cayley–Klein names the signature-dial geometries. | v0.6.0 |
| Jacobi group | On 0.4.5.2, Sp(2n) ⋉ H(n), the symplectic group acting on the Heisenberg group (Eichler–Zagier). | The Jacobi identity of a Lie bracket; Jacobi's elliptic functions; the Jacobian matrix (the pendulum check uses one). | v0.6.0 |
| frame, U_x, conformal (0.4.7) | On [0.4.7](../topics/0__trunk/0_4_7__law-on-exceptionals/README.md): a Jordan frame (diagonal idempotents); U_x is Jordan's quadratic map (P(a) on 0.4.4); conformal = the Kantor–Koecher–Tits algebra of a Jordan algebra. | Frame: a reference frame in physics. U: a unitary. Conformal: angle-preserving maps in geometry (agrees for 2 × 2 Hermitian values). |
| rung (three meanings inside the project) | **Whole rung n**: Goodstein's hyperoperation H_n read through x ↦ 1 + x (rung 1 = a + b + 1, rung 2 = a + b + ab, rung 3 = fused exponent). **"Fractional rung" / "rung height" s** in `topics/0__trunk/0_2_2__fractional-rungs/` and its subpages: the commutative operation B_s = E^s(E^−s a + E^−s b), E = eˣ − 1, where height 0 is + and height 1 is a + b + ab. The two ladders share only a + b + ab (whole rung 2 = height 1); height 2 is not rung 3 and height 0 is not rung 1 (`topics/0__trunk/0_2_1__hyperoperation-ladder/`). Use **rung** for whole rungs and **height** for B_s. Found Nov 26, 2026. **"Derivative rung" n** on `topics/4__gravity/4_1_4__derivative-rungs/`: the n-th time derivative of position (rung 1 velocity, rung 2 acceleration, rung 3 jerk), which that page compares against the ladder's whole rungs; it always says "derivative rung" or names the derivative. Added Dec 1, 2026. | Goodstein (1947) numbers the hyperoperation sequence with addition at 1, multiplication at 2, so our whole rung n matches his index. Bennett (1915) and later "commutative hyperoperations" index a commutative ladder like our heights. | not released |
| D, B and w on the derivative-rungs page | **D = e^θ** is a body's Doppler factor and **B = e^φ** a boost's; **w = dt/dt′** is the lab clock's stretch under the boost (`topics/4__gravity/4_1_4__derivative-rungs/`, Lean `DerivativeRungs`). D elsewhere is a dimension (zoom dial), B_s the old name of the height-s operation, b an intercept. | Doppler factor is standard physics; physics often writes D for it. | `topics/4__gravity/4_1_4__derivative-rungs/` | Dec 1, 2026 |
| twist | Weight is twist: a ✳ₖ b rescales to mult-add (`wAdd_scale`). Twisted boosts: twist = q × area. | Drinfeld twists, twisted group algebras and cocycle twists in algebra. The twisted-boosts use may be close to a cocycle twist; this is not checked. | v0.1.0 |
| degree (three meanings in `topics/1__dials/1_8_2__entropy-topology/`) | **Circle degree**: how many times a self-map of RP¹ wraps round (Brouwer degree; can be negative). **Algebraic degree**: the degree of a polynomial or rational map. **Jensen degree** d (see Letters). | Standard; the page always says which. Graph degree and field-extension degree elsewhere are unrelated. | Nov 27, 2026 |
| trace (trace monoid) | In `topics/1__dials/1_6_4__chaos-composition/`: a word of branch maps up to swapping letters that commute (maps that share a centre); the Cartier–Foata trace monoid. | Linear algebra: the trace of a matrix (sum of the diagonal), which the repo also uses (e.g. tr² − 4det). Computer science: Mazurkiewicz traces, the same as ours. | Nov 27, 2026 |
| lift ℓₖ | The affine chart x ↦ 1 + kx that turns ∘ₖ into multiplication. | In topology and category theory, lifting a map through a cover or a functor. | v0.1.0 |
| flip φₖ | The map x ↦ x/(1 + kx) carrying ∘ₖ to ∘₋ₖ (odds ↔ probability). | In algebraic geometry, a flip is a kind of birational surgery (minimal model program). | v0.1.0 |
| bend | Our word for the logarithm Lₖ of the law (whether to switch to Lₖ is still open). | In general relativity, light bending. | v0.1.0 |
| fluid lens | The tool in `topics/5__fields/5_3_2__fluid-lens/`: map a setting into the fluid picture, run ordinary math, map back. | In optics, a fluid (liquid) lens is a variable-focus lens made of liquid. In topology, a lens space L(p, q) is a quotient of the 3-sphere. Neither is meant. | after v0.4.0 |
| Popa group, ρ (literature names for ∘ₖ and k) | In functional equations, x ∘ρ y = x + y + ρxy is a Popa group (Popa 1965; Ostaszewski 2014), so ρ there is our k. Used on `topics/0__trunk/0_6__law-history/`. | ρ is also density, a correlation and a radius in physics and statistics; the repo's pages keep k. | after v0.4.0 |
| tree, trunk, branch, branch line, leaf (for the repo's pages) | How the repo files its pages ([TREE.md](TREE.md)): the law is the trunk (code 0), main branches 1 to 9, branch lines like 3.3, pages as leaves. Only about the repo's layout. | In graph theory a tree is a connected graph with no cycles, with leaves as its degree-1 vertices; in computing, a branch is a git branch and a tree is a git tree object. Branch lines here are neither. | v0.5.0 |
| W, O, S, X after a tree code (`3.3.1-O`) | A page's state: working, open, solid, dead end kept. | X and S are common variable names, and S is used for entropy and spin on physics pages; the marks only appear after a code and a hyphen. | v0.5.0 |
| pin | On `topics/6__big-problems/6_2_7__vortex-pins/`: the centre a turn y = m·x + b is about, its fixed point, which is its wall −1/k (k = −1/c for a pin at c). Also used on the Nov 30 call ("give each map its own pin"). | In superconductors and superfluids, vortex pinning means vortices held in place by defects, which is unrelated: a pin here moves with its vortex. | v0.6.0 |
| centre, axis (of a perspective map) | On `topics/0__trunk/0_4_8__perspective-maps/`: a perspective map I + a·v·wᵀ pushes along its centre v and fixes its axis w point by point; for the law's own element the centre is infinity and the axis is the wall −1/k. | Elsewhere in the repo "centre" is the fixed point of y = mx + b (README), which is the wall, so it is the *axis* in this page's sense; 6.2.7's pin is the same point. Projective geometry uses centre and axis as here (Coxeter). | Nov 30, 2026 |
| axis (of the sky) | On `topics/4__gravity/4_5_5__spin-networks/4_5_5_1__one-dial/`: one direction and its opposite, the two sky points 0 and ∞; the motions that keep an axis are a boost along it and the turns about it. | Not 0.4.8's axis of a perspective map (the line it fixes point by point). Physics calls the group of an axis a little group or Cartan subgroup. | Dec 1, 2026 |
| φ, ψ (Koenigs, Böttcher) | On `topics/0__trunk/0_4_9__conjugacy/`: φ is the view that turns a map into the law's scaling or squaring near a fixed point, ψ its inverse. | φ is also the golden ratio and Euler's totient elsewhere in the repo, and ψ a wavefunction on the quantum pages. | Nov 30, 2026 |
| log, snapshot, index (append-only log) | On `topics/4__gravity/4_4__time-study/4_4_19__append-only-log/`: a log is a record that only grows (computing's append-only log, as in event sourcing), a snapshot is the log folded into one law element, and an index is what lets a reader undo part of it. | log is the logarithm everywhere else in the repo (that page still writes log\|M\| for one); index is also the Conley–Zehnder mean index, Tsallis's index and a running index; a snapshot is unrelated to version-control snapshots. | Nov 30, 2026 |
| turn, climb (grown helix) | On `topics/4__gravity/4_4__time-study/4_4_20__grown-helix/`: the turn of a law step is arg m and its climb is ln\|m\|, the two parts of the step in the polar view about the wall (around and along a cylinder). | "Turn" elsewhere in the repo is a rotation in general (a quarter turn, a half turn) and in 4.4.18 the twist about a horizon line; "climb" has no other use in the repo. In screw theory the climb is the pitch times the angle. | Nov 30, 2026 |
| written edge, memory (write rule) | On `topics/4__gravity/4_4__time-study/4_4_21__written-edge/`: the written edge is the newest entry of a log still being written; a write rule's memory is which earlier entries it composes (even, like Fibonacci's t and t−1, or uneven, like t and t−2). | "Memory" elsewhere means computer memory or the project's notes; "edge" in graph theory and causal sets is a link between two elements. | Nov 30, 2026 |
| written dial | On `topics/4__gravity/4_4__time-study/4_4_22__written-dial/`: a dial k that the log itself sets, read off each written map as k = (m − 1)/b. | Elsewhere a dial is a fixed setting chosen before composing; the "running dial" of 4.4.21 follows its own rule, not the log. | Dec 1, 2026 |
| E (e-folding time), turning dial | On `topics/1__dials/1_2_6__real-growth-curves/`: E = 1/(d ln N/dt), the time to grow by a factor e, whose slope dE/dt is the dial k; the turning dial is the growth dial with k moving linearly in time. | E is also energy throughout physics, the Eisenstein series E₄, E₆ and the Lie type E₈ elsewhere in the repo. The turning dial is unrelated to the turn of a law step on 4.4.20 or the written dial on 4.4.22, where k is set by the log. | Dec 1, 2026 |
| jet (with step k), lift | On `topics/7__pure-math/7_2_9__jet-solver/`: a jet of order n with step k is n + 1 samples k apart in Newton's form; at k = 0 it is the usual Taylor jet. The lift of a rate r is the step's slope m = 1 + k·r. | Jets in differential geometry (jet bundles) are the k = 0 case only; "lift" also names unrelated things (lifting maps, Lie-algebra lifts). Said each time on the page. | Dec 1, 2026 |
| two-way dial, carry | On `topics/4__gravity/4_4__time-study/4_4_23__two-way-dial/`: a two-way dial is written by the content and also steers it; a carry takes a value from one dial to another, a → a·(k_from/k_to)^p. | "Carry" is also the carry digit of addition and, in topology, a carry-over map; the page's carry plays the role of a connection (parallel transport) in differential geometry, which it names. "Two-way" is unrelated to two-way ANOVA or two-way tables. | Dec 1, 2026 |
| writer, signature, birth order | On `topics/4__gravity/4_4__time-study/4_4_26__writer-signatures/`: the writer is whatever writes the append-only log's next entries (a role, not an agent); a signature or trace is something it would leave in the record; birth order is causal-set theory's order of adding events (Rideout and Sorkin 1999). | Elsewhere a signature is a metric's sign pattern (+, −, −, −) or a cryptographic signature, and a writer is a program that writes a file. | Dec 1, 2026 |
| chart (per-vortex chart) | On `topics/6__big-problems/6_2_8__viscous-pins/`: a vortex's own polar coordinates (log r, θ) about its pin; a chart is counted as a persistent peak of the spin field, and charts are born, die, merge and split. | In differential geometry a chart is a coordinate map on an open set of a manifold, part of an atlas; ours is that idea for one vortex, but the set of charts changes with time, which an atlas does not. | v0.6.0 |
| birth, death (of a chart) | On 6.2.8: a peak of the spin field appearing or cancelling, always with a saddle. | In persistent homology, birth and death are the filtration values where a feature appears and disappears, a related but different parameter (here it is time). In quantum field theory, creation and annihilation. | v0.6.0 |
| n, the conjugate slope | On 6.2.8 round 2: the second slope of an affine map of the plane written y = m·x + n·x̄ + b in complex numbers; n stretches a circle into an ellipse, and the law's elements are the slice n = 0. | Quasiconformal maps write the same split as ∂f and ∂̄f, with Beltrami coefficient μ = n/m̄. Inside the project n is usually a count (the n-cube, grid size N, ring n); the page writes "conjugate slope n" where it could be misread. | v0.6.0 |
| deformation ladder, step | On 6.2.8 round 2: per-vortex charts of growing shape detail (round, one oval, an oval per ring, then angular modes m = 1, 3, 4, up to 8); its levels are called steps. | Not the hyperoperation ladder and not its rungs (see the rung row). The angular mode m is not the slope m; the page says "mode m" for it. | v0.6.0 |
| `Lean_` at the start of a file or module name (`Lean_3_1__WhyI`) | The page's tree code, written so Lean accepts it (a module name must start with a letter). | `Lean` is also the root namespace of Lean's own compiler modules (`Lean.Elab`, `Lean.Meta`); `Lean_3_1__WhyI` is a different name and imports nothing from them. | v0.5.0 |
| growth dial, growth curve | On `topics/1__dials/1_2_5__growth-dial/`: the dial k read through Z_k(t) = (1 + k·t)^(1/k), size against time (line at k = 1, e^t at k = 0, blow-up for k < 0). | The same curve is Tsallis's q-exponential with q = 1 − k and the Box–Cox inverse; "growth curve" in biology often means the logistic or Gompertz curve, which this is not. | Dec 1, 2026 |
| zero-one-infinity map | On 1.2.5: the picture in the (k, t) plane of where the size is one (t = 0) and where the wall −1/k puts zero (k > 0) or infinity (k < 0). Suggested on Dec 1 for Brennan's old high-school idea, in place of its old name. | "Zero-one-infinity rule" in software design (allow none, one or any number of an item) is unrelated. | Dec 1, 2026 |
| Root (in the project name, Root Composition) | What things grow from; the law's half-step c ∘ₖ c = a is a functional (iterative) root of the move for a. Not a new technical term: no theorem or symbol here is called a root because of the name. | A root of a polynomial or equation (where it is 0); a square or nth root; root systems in Lie theory (the E8, F4 pages use those); a root of unity; the root of a tree (docs/TREE.md's trunk). Read the word by context: inside a formula it keeps its standard meaning. | Dec 1, 2026 |
| unit (of a spin network) | On `topics/4__gravity/4_5_5__spin-networks/`: Penrose's word for one spin-½ strand, the thing moved from one spin to another in his experiment. | In ring theory a unit is an invertible element, which the law also uses (an element with a way back is a unit of the lift). The page always says "spin-½ unit" for Penrose's sense. | Dec 1, 2026 |
| length j + ½ | On 4.5.5: the length given to spin j, half its number of states 2j + 1 (the lift at k = 2); Ponzano and Regge's edge length. | Not a length in metres: it is in units of one spin step, and turning it into a distance needs an outside constant (ħ and G). | Dec 1, 2026 |
| grain (granularity dial) | On `topics/6__big-problems/6_2_9__granularity-dial/`: the cell size h of the grid a solver works on; turning the dial coarser turns the grain up. | In materials science a grain is a crystallite; in image processing, film grain is noise. Neither is meant. | Dec 1, 2026 |
| cell (of the log) | On `topics/4__gravity/4_4__time-study/4_4_25__cell-unit/`: one site of the self-writing log at one tick; seen in spacetime, the small diamond between the events just before and just after it (a unit of spacetime area). | In biology a cell is a living unit; in numerics a grid cell is a spatial box only; in cellular automata a cell is a site, close to this meaning. | Dec 1, 2026 |
| coherent, incoherent (part of a flow) | On 6.2.9, as in Farge and Schneider: the wavelet coefficients above the self-set threshold (the coherent vortices) and the rest. | In optics and quantum mechanics, coherence is a fixed phase relation; here it only means "kept by the threshold". | Dec 1, 2026 |
| lens dial k* | On 6.2.9 and 5.3.2: the dial k* = −1/(2ν) at which the Cole–Hopf lens makes Burgers' equation linear; its wall is 2ν, and the grain moves it. | Not a renormalization fixed point, though RG papers also write k* or g*. | Dec 1, 2026 |
| k99, smallest swirl | On 6.2.9.2: the wavenumber below which 99% of a flow's enstrophy sits, used as the size of its smallest swirls. | Turbulence usually measures the smallest scale by the Kolmogorov (3D) or Kraichnan (2D) dissipation length; k99 is a plain stand-in, not either. | Dec 1, 2026 |
| stretch (of an error) | On 6.2.9.1 and 6.2.9.1.1: how much the exact flow grows a small error over a given time. | Not vortex stretching (the growth of vorticity along stretched vortex lines), though in 3D that is one cause of it; in dynamical systems the same thing is error growth or a finite-time Lyapunov factor. | Dec 1, 2026 |
| spread, drift (of a loss) | On 6.2.9.1: a loss whose size grows like the square root of the interval (variance in proportion to time) is a spread; one that grows in proportion to the interval is a drift. | In stochastic calculus, drift and diffusion are the two coefficients of an SDE; the meaning here is close but only a measured scaling. | Dec 1, 2026 |

## Not collisions, but private names for known things

Words such as rung (hyperoperation level), dial (parameter) and way back (inverse) name standard ideas in our own
words. They are mapped to the standard names and first sources in the credit glossary, [NAMES.md](NAMES.md), not here.

## How to use this page

- A write-up that uses one of the names above should link here the first time it uses it.
- If 1.0 adopts a rename, this page keeps both rows, marked with the version each one applies to, so 0.1.0 readers can
  still follow.
- Add a row whenever a new collision is found. Note the date and where it was found.

## Proposed framework name: "path theory" (checked 2026-11-25, not adopted)

Brennan asked whether "path theory" could name the whole framework, since its big idea is that a chain of compositions
keeps its whole landscape, not just each step's result. He said the name is fine if the existing "path" fields turn out
to be special cases of ours, and that this needs checking. Path integrals are being checked separately. The other three
are below.

**Verdict: none of them is a special case of ours. Two of them contain ours as a special case, and the third is
unrelated.** Our idea is a case of theirs, not the other way round.

![Figure 5](../topics/9__reviews/9_4_1__names-review/fig5-path-names.png)

| Field | What "path" means there | How it relates to ours |
|---|---|---|
| Path algebras and free categories (quiver representation theory; Gabriel 1972; Mac Lane's free category on a graph) | Formal sums of paths in a directed graph, multiplied by joining them end to end. Every path is kept as its own basis element, so nothing is lost. | **Ours is inside theirs.** Over a non-commutative ring, the circle composite of a chain is (1 + a)(1 + b)(1 + c)(1 + d) − 1, which equals the sum of every ordered sub-chain, each once (`chain4_landscape`, Lean). That is one particular element of the path algebra of a one-vertex quiver (the free algebra on the steps). The path algebra holds every path; ours picks out one combination. |
| Path signatures and rough paths (Chen 1957; Lyons 1998; Hambly and Lyons 2010) | The signature of a path is the sequence of all its iterated integrals, and Chen's identity says that joining paths multiplies signatures. A path is determined by its signature up to "tree-like" detours (Hambly–Lyons). | **Ours is a case of theirs.** In the tensor algebra, the circle composite of a chain is the strict iterated sums of the steps, the discrete form of the signature (the iterated-sums signature of Diehl, Ebrahimi-Fard and Tapia, on words of single letters). As the steps shrink along a smooth path, these sums tend to Chen's iterated integrals. Our dial k weights a sub-chain of length m by k^(m−1) (`chain3_dial`, Lean), which is the graded dilation that rough-path theory already uses, divided by k. |
| Homotopy paths and the path groupoid (topology) | Paths in a space, joined end to end and counted only up to continuous deformation. | **Unrelated.** Homotopy deliberately forgets almost everything about a path except its class, which is the opposite of keeping the whole landscape. Our circle-operation group has a path groupoid like any space does, but nothing in the framework adds to or comes from it. |

**One honest caution about "nothing lost".** The landscape is kept only when the circle operation is computed in a
non-commutative setting, such as the free algebra, matrices or operators. Over ordinary numbers the composite is a single
number, and different chains give the same answer: 1 ∘₁ 2 = 2 ∘₁ 1 = 5 (`scalar_shadow`, Lean). Swapping two steps
changes the composite by exactly k times their commutator (`circ_swap`, Lean), so order survives only where steps
don't commute. The lossless version of the idea is the free one, which is exactly where path algebras and signatures
already live.

**Collision cost of the name, whatever the verdict.** "Rough path theory" is already the name of a field, so
"path theory" reads as that field or its parent. "Path" also already names path algebras, path categories, path
groupoids and path spaces, path integrals, and GLMY path homology of directed graphs (Grigor'yan, Lin, Muranov and Yau).
Searches for the name would mostly find those. Taking it would also suggest that those fields sit under this one, and
the check above shows they don't.

**Alternatives that follow the literature:**
1. **Keep naming the framework by its operation:** "the weighted circle operation" (ring theory; Coleman and
   McGuinness for the two-dial family). This is accurate, and it matches the 1.0 rename plan.
2. **For the whole-chain idea, use the signature's language:** describe it as "the signature of a chain under the
   circle operation", citing Chen, Lyons and Diehl–Ebrahimi-Fard–Tapia. This places the idea where the literature
   already has the tools: uniqueness, the shuffle algebra, and machine-learning uses.
3. **For "nothing lost" as a principle, the standard mathematical word is "free":** free monoid, free category, free
   algebra. In database theory, the same idea of keeping a record of how a result was composed is "provenance"
   (Green, Karvounarakis and Tannen, "Provenance semirings", PODS 2007).

Lean for this section: `lean/PathNames.lean` (core Lean 4.37, no `sorry`, standard axioms): `circ_one_assoc`,
`chain4_landscape`, `chain3_dial`, `circ_swap`, `scalar_shadow`.
