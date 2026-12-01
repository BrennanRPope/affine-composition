# Index

Every page in the repo, as a tree. The law is the trunk (0) and there are nine main branches (1 to 9). A page's code says where it hangs: `3.3.1` is main branch 3 (quantum), branch line 3.3 (the Born rule), page 1. More parts mean further down that way: rounds and follow-ups hang under their page. The number never changes; the letter after it is the page's state and moves as the work does:

- **W** working: someone is on it now
- **O** open: saved with a named gap; anyone may pick it up
- **S** solid: settled, proved in Lean or checked by a framework check
- **X** dead end, kept: the road stops here, and the page stays because it marks a bound of the law

These letters replace the old DRAFT label. How the scheme works, and how to add a page, is in [docs/TREE.md](docs/TREE.md); every code is in the registry [docs/TREE.tsv](docs/TREE.tsv). Folders carry the code too, with underscores (`topics/3__quantum/3_3_1__born-from-law/`), and each page's README opens with its code. Glossaries, ledgers and plans are in [docs/](docs/).


## 0 Trunk: the law

Folder: [topics/0__trunk/](topics/0__trunk/).

### 0.1 Statement and axioms

| Code | Page | Links |
|---|---|---|
| **0.1.1-S** | Axioms | [folder](topics/0__trunk/0_1_1__axioms/) · [write-up](topics/0__trunk/0_1_1__axioms/README.md) |
| **0.1.2-S** | The theory's shape: the Boolean lattice (n-cube); a chain of circle operations sums over its corners | [folder](topics/0__trunk/0_1_2__boolean-lattice/) |
| **0.1.3-S** | Operations catalog: names for the moves we keep using; five shorthands picked for the 1.0 rename, not applied yet | [folder](topics/0__trunk/0_1_3__operations-catalog/) |
| **0.1.4-S** | The four dials named from affine geometry, with lineage (homothety k, curvature dial d, ℓp exponent p, cubic form C) | [folder](topics/0__trunk/0_1_4__affine-names/) |
| **0.1.5-S** | What the k^(m − 1) cube weighting is already called. It has a name in at least six fields (Sugeno's λ-measures, the multiplicative formal group law, the single-box Grothendieck polynomial, the weight-λ quasi-shuffle among them), so it is not ours. The useful find is a bridge: the flat coordinate log(1 + kx)/k is Hoffman's log map, so the time-ordered ∘ₖ is the weight-k quasi-shuffle algebra and the dial k is Yamamoto's t (multiple zeta values at k = 0, zeta-star values at k = 1). 17 checks. | [folder](topics/0__trunk/0_1_5__cube-weighting-names/) |
| **0.1.6-S** | Osgood inverse | [folder](topics/0__trunk/0_1_6__osgood-inverse/) · [page](topics/0__trunk/0_1_6__osgood-inverse/page/index.html) |
| **0.1.7-S** | Fields of jets | [folder](topics/0__trunk/0_1_7__jet-fields/) · [page](topics/0__trunk/0_1_7__jet-fields/page/index.html) |

### 0.2 The rungs (hyperoperation ladder)

| Code | Page | Links |
|---|---|---|
| **0.2.1-S** | The hyperoperation ladder, made complete: rung n is Goodstein's H_n read through x ↦ 1 + x; every law at every rung proved in Lean (80 theorems, giant rungs by remainders mod 7); fractional heights are a different, commutative ladder meeting it only at a + b + ab. | [folder](topics/0__trunk/0_2_1__hyperoperation-ladder/) |
| **0.2.2-S** | Fractional and negative rungs | [folder](topics/0__trunk/0_2_2__fractional-rungs/) |
| ↳ **0.2.2.1-S** | E and the supernatural logarithm at every rung height: e_s = 1 + E^s(1) | [folder](topics/0__trunk/0_2_2__fractional-rungs/0_2_2_1__e-every-height/) |
| **0.2.3-S** | The smooth shape through the rungs (rung sheet) | [folder](topics/0__trunk/0_2_3__rung-shape/) · [page](topics/0__trunk/0_2_3__rung-shape/page/index.html) |
| **0.2.4-S** | Fractional steps of the height flow: only whole steps stay real chances. | [folder](topics/0__trunk/0_2_4__fractional-steps/) |
| **0.2.5-S** | Parabolic fingerprints: where the rung step's exact fingerprint shows up. | [folder](topics/0__trunk/0_2_5__parabolic-fingerprints/) |
| **0.2.6-O** | Decrement paths (lead R6): a timing assumption is a path through the cube; uniform timing is the equal corner split (Shapley) for any number of causes, and for dependent causes the Shapley reading breaks by a computed gap. The Lean file is written for Mathlib and builds clean (CI run 45955736148). | [folder](topics/0__trunk/0_2_6__decrement-paths/) |

### 0.3 Constants out of the law

| Code | Page | Links |
|---|---|---|
| **0.3.1-S** | E from the circle operation | [folder](topics/0__trunk/0_3_1__e/) · [page](topics/0__trunk/0_3_1__e/index.html) |
| **0.3.2-S** | Pi and other transcendentals | [folder](topics/0__trunk/0_3_2__pi/) · [page](topics/0__trunk/0_3_2__pi/page/index.html) |
| **0.3.3-S** | Natural constants, fused | [folder](topics/0__trunk/0_3_3__fused-constants/) · [page](topics/0__trunk/0_3_3__fused-constants/index.html) |
| **0.3.4-S** | Euler's identity | [folder](topics/0__trunk/0_3_4__euler-identity/) · [write-up](topics/0__trunk/0_3_4__euler-identity/README.md) |
| **0.3.5-O** | Named functions: the hypernatural logarithm on every shape, the hypernatural exponential, and the existing names to adopt. | [folder](topics/0__trunk/0_3_5__named-functions/) |
| **0.3.6-S** | Infinities | [folder](topics/0__trunk/0_3_6__infinities/) · [page](topics/0__trunk/0_3_6__infinities/index.html) |

### 0.4 The landscape of fused laws

| Code | Page | Links |
|---|---|---|
| **0.4.1-S** | Landscape map of fused laws | [folder](topics/0__trunk/0_4_1__landscape/) · [page](topics/0__trunk/0_4_1__landscape/index.html) |
| **0.4.2-S** | The landscape from the simplest laws up | [folder](topics/0__trunk/0_4_2__simple-laws/) · [page](topics/0__trunk/0_4_2__simple-laws/index.html) |
| **0.4.3-O** | Semiring audit. ∘ₖ with a + b + 1/k is a known generated semiring in Pap's pseudo-analysis (cite and reuse); renames proposed only. | [folder](topics/0__trunk/0_4_3__semiring-audit/) |
| **0.4.4-O** | The law at more levels: matrices, number systems up to sedenions, tensors, and the 1 → 2 step. The law groups on matrices (wall det(I + kA) = 0), on R, C, H, only alternatively on O, not on sedenions; 2×2 or quaternion values give the half turn; tensors join by the law but never entangle. A symmetric matrix dial is a signature, with the Lorentz group as its symmetries and the light cone as the wall; ε² = s is a second dial with s = 1/c². The law alone picks no signature; real readouts with convex mixing pick one time direction, and local tomography picks three space directions (both known). 37 checks, 7 figures | [folder](topics/0__trunk/0_4_4__law-at-levels/) |
| **0.4.5-O** | The law across the Lie families (A–D and G2–E8): a literature check. Slope from a group plus a vector is G ⋉ V; 1 + k·a done properly is the Cayley transform, which is the slope of A ∘ₖ (undo of −A). Cayley works for SO, U, Sp, breaks for SU(n ≥ 3) and every exceptional group (Lemire–Popov–Reichstein 2006; Lu–Ye 2024); the G2 miss starts at k³. Open: one dial across all families. 20 checks | [folder](topics/0__trunk/0_4_5__law-across-lie-families/) |
| **0.4.5.1-O** | The law on SU(3): the Cayley lift lands in U(3), one phase off, and the phase is exactly −2·atan(k³ det H / (1 + k² tr H²/2)), set by the cubic Casimir (the d-symbol, which SU(2) lacks); the lift stays in SU(3) only on det H = 0. Wall triangle with corners on the hypercharge axes; the s dial reaches all three real forms of A2 (su(2,1), sl(3,R)) through u(2) ⋉ C² and the nuclear rotor algebra so(3) ⋉ R⁵; SU(3) ⋉ C³ as the s = 0 point of su(4) → su(3,1). Open: is Lemire–Popov–Reichstein's SL₃ Cayley map the law plus a cubic correction? 23 checks | [folder](topics/0__trunk/0_4_5__law-across-lie-families/0_4_5_1__su3/) |
| **0.4.5.2-O** | The law on the symplectic family Sp(2n) (type C): reached, all known. The bare slope I + kA is explicit Euler (energy leaks by the area miss k²·det A), the law's undo is implicit Euler, and Cayley, the law's composite, is the implicit midpoint rule (exact energy); the wall is the midpoint step breaking at h = 2/λ; the law's and Cayley's walls coincide on sp(2n). On Heisenberg matrices the law's k is the size of ħ; the s dial takes sp(2) to Heisenberg with two stops, not three. Cayley run to rank 8 (split and compact). 36 checks, 4 figures | [folder](topics/0__trunk/0_4_5__law-across-lie-families/0_4_5_2__symplectic/) |
| **0.4.5.3-O** | The law on SU(5) and up: on every SU(n) the law's Cayley lift lands in U(n), off SU(n) by one phase 2·atan2(−k³e₃ + k⁵e₅ − …, 1 − k²e₂ + k⁴e₄ − …), a function of the odd Casimirs (each weight turns by the law's line turn 2·atan(k·hⱼ); the turns don't cancel). It lands in SU(n) for every k exactly on ± spectra, the so(n) directions up to a change of basis. Miss starts like k³, or k⁵ (SU(5), cubic 0), or k⁷ (SU(7), cubic and quintic 0). Elementary, probably known. 11 checks, 2 figures | [folder](topics/0__trunk/0_4_5__law-across-lie-families/0_4_5_3__su-n/) |
| **0.4.6-O** | The Lie map: every Lie algebra coloured by how far the law has reached it (63 rows, each with the line that earns it). Rotation families B and D and the kinematical groups (de Sitter to Galilei) are in; SU(3) and G2 are measured failures (SU(5) to SU(9) too, 0.4.5.3); F4, E6, E7, conformal so(2,4), sl(n, R) and larger su(p,q) are untouched (su(2,1), su(3,1), sl(3, R) reached by 0.4.5.1); E8 and so(1,9) only brushed. First tests listed for each gap. 6 checks | [folder](topics/0__trunk/0_4_6__lie-map/) |
| **0.4.7-O** | The law on the exceptionals through the Albert algebra (3 × 3 Hermitian octonion matrices). The law stops grouping there for every number system, and its miss is k² × an F4 turn (on O; k² × the associator one rung down, G2). Its wall N(1 + k·a) = 0 is three sheets; the wall keepers are sl3(R), sl3(C), su*(6), E6(−26), the ones fixing the identity so(3), su(3), sp(3), F4; the law's shift, multiply and undo generate sp6(R), su(3,3), so*(12), E7, and on 2 × 2 values the conformal so(4,2) of 4-dim spacetime. Round 2: stacking the law twice (E7 on the wall's 56 cubic polynomials, plus the law on a line, joined by Jacobi) closes at 248, E8(−24), and gives G2, F4, E6, E7 down the column; binary quintics fail as a control. All known math (Freudenthal, Tits, Koecher, Freudenthal triple systems); the route through the law's own pieces is ours. 29 + 8 checks, 6 figures | [folder](topics/0__trunk/0_4_7__law-on-exceptionals/) |
| **0.4.8-O** | Perspective maps and the law. A perspective map with one centre and one axis is I + a·v·wᵀ, and such maps compose by the law with k = w·v; the law's own maps have the centre at infinity, the wall is a central projection (a perspective drawing), the lift is the cross-ratio. The plane law's dial d is a change of view: (a + b + kab)/(1 − dab) is the law at k′ = √(k² − 4d) through the chart u = a/(1 + qa). Lie's ladder: on the line only translations, the law and perspective close up finitely; in the plane perspective (8) is the top. Placed: vortex ovals inside (real affine, 6; oval dials compose by the plane law), squaring off the ladder (2-to-1 across the wall; u² + c never closes), shapes past one oval off it (area-keeping perspective maps are affine). Also a camera walking at a wall, the sky (the law's maps are the Lorentz transformations keeping one light ray; perspective gives all of Lorentz) and perspective-correct texturing. All known math; the readings and the proposed line are ours. 23 checks, 5 figures | [folder](topics/0__trunk/0_4_8__perspective-maps/) |
| **0.4.9-O** | Conjugacy: a map seen through the right view is the law. Near a fixed point the kind of slope picks the law's part: a flow straightens to plain addition (for the law's flow the view is the law's log), slope m to the law's scaling (Koenigs; its view reaches exactly to the critical point, 0.09046 = 0.09046), slope 1 to addition (Fatou), slope 0 to the law's squaring (Böttcher; Douady–Hubbard's view of the Mandelbrot set's outside). Bounds kept: views stop at the wall, the critical point, the Julia set; resonance blocks a smooth view; a vortex's ring-by-ring ovals have a one-to-one straightening view (Ahlfors–Bers) but it is curved. Graphics-engine reading, and one bound: linear blend skinning is not a turn. All known math (Koenigs, Böttcher, Fatou, Siegel, Sternberg, Ahlfors–Bers); the table against the law is ours. 15 checks, 5 figures | [folder](topics/0__trunk/0_4_9__conjugacy/) |
| **0.4.9.1-O** | The conjugacy survey, round 2 of 0.4.9: every kind of conjugacy as a view change, strict to loose (inner, affine, perspective, similarity, slope/log, analytic, smooth, topological, quasiconformal, time change, semiconjugacy, statistical), what each keeps, whether the view is a law element, and its graphics-engine view change. The law can't change its own view (abelian); affine views move the wall and rescale k. The dials have a space: a 2×2 dial is set by (k, d) = (trace, det) of its generator, the law is the line d = 0, and the parabola k² = 4d splits law / addition / turning (Poincaré's trace–determinant diagram; the same plane sorts perspective maps). Dimension runs a third way and adds no new kind: 1, 3, 4, 9, 12, 23 kinds in dimensions 1 to 6. Known math throughout; the survey against the law is ours. 19 checks, 4 figures | [folder](topics/0__trunk/0_4_9__conjugacy/0_4_9_1__survey/) |

### 0.5 Known math through the law (gallery, E2E tests)

| Code | Page | Links |
|---|---|---|
| **0.5-S** | Known math in the law: a gallery of fits (Doppler and redshift stacking, compound growth, at least one of two chances, Tsallis entropy) and misses with their repairs (velocity addition, three lenses, 3D turns, averaging), and temperature scales as y = mx + b (a fit and a miss); every entry is an end-to-end test (41 checks, run in parallel in CI, 1 s per entry, 10 s per suite). All known; settled. | [folder](topics/0__trunk/0_5__known-math-gallery/) · [coverage map](docs/COVERAGE.md) |

### 0.6 Where the law appeared before (history)

| Code | Page | Links |
|---|---|---|
| **0.6-O** | A history of the law a + b + k·ab before this repo (Nov 30): Pascal and Fermat (1654) to κ-Poincaré (1991–94), with each field's name, year and k; the "paper from 2000" (likely Nesterov–Sabinin); one lead, Popa groups and the Gołąb–Schinzel equation. | [folder](topics/0__trunk/0_6__law-history/) |

### 0.7 The law as y = mx + b (notation)

| Code | Page | Links |
|---|---|---|
| **0.7-S** | The law in the letters of y = mx + b (Nov 30): element a is the line with slope m = 1 + k·a and intercept b = a; one dial is the line m = k·b + 1 in the (b, m) plane, the wall its b-intercept; order matters exactly when dials differ (gap b₁b₂(k₁ − k₂)); the polar view (radii multiply, angles add, the wall is the origin) and three kinds of angle from ε² = s; where the letters fit and strain. All known; 36 checks, 25 Lean theorems. | [folder](topics/0__trunk/0_7__slope-intercept/) · `Lean_0_7__SlopeIntercept` |

## 1 Dials

Folder: [topics/1__dials/](topics/1__dials/).

### 1.1 Dial map, catalog, audit

| Code | Page | Links |
|---|---|---|
| **1.1.1-S** | The dial map. Where the theory sits in the order of maths (sets, objects, arrows, universal properties, families), the seven dials and the 36 headline results each drives, sorted by how much of ∘ₖ each uses (21 use it itself, 6 the plane law or wider, 9 only the dial picture; height s now linked to seven of them), the benefits each backed by a proved or checked result, and how Rulecraft became a lead. The map now shows the seven primaries as hubs and the derived dials lighter, each joined to its primaries | [folder](topics/1__dials/1_1_1__dial-map/) · [write-up](topics/1__dials/1_1_1__dial-map/README.md) |
| **1.1.2-S** | Dial catalog. The 65 law groups every dial survey sorts, and the shared page builder | [folder](topics/1__dials/1_1_2__dial-catalog/) |
| **1.1.3-S** | Dial audit. Which of the seven dials are fundamental: k, d, s, p, t are; r is odds plus one zoom; q is d × area or k = q − 1 unless put in by hand. Derived dials catalogued as a mixing table (DERIVED-DIALS.md, 21 derived dials by Nov 29, every dial labelled fundamental or derived). 37 checks; DialAudit.lean (9 theorems) | [folder](topics/1__dials/1_1_3__dial-audit/) · [write-up](topics/1__dials/1_1_3__dial-audit/README.md) |
| **1.1.4-S** | Dial survey: the five dials, and k acting on per-element dials and on the primes | [folder](topics/1__dials/1_1_4__dial-survey/) · [page](topics/1__dials/1_1_4__dial-survey/index.html) |
| ↳ **1.1.4.1-S** | The wall at Re s = 0, and the Lee–Yang comparison (Nov 25, 2026) | [folder](topics/1__dials/1_1_4__dial-survey/1_1_4_1__wall/) |
| **1.1.5-O** | New ties: the union fractal (union maps in different boxes; the shared-centre entropy rule gives its dimension exactly, Moran's equation is wrong whenever two slabs share a box) and discriminant 4 = Carnot speed (every heat-type engine closes on its limit at Carnot's rate). A modest lead, worth one more step; sits inside Hochman's exact-overlap theory. Round 2: the dimension is a theorem on the line (free sub-fractal plus Hochman 2014), the plane version, and a learning-rule scenario. Round 3: plane laws sharing a wall lie on a tangent line of d = k²/4; on a common tangent the formula is exact, off it a proved upper bound. Round 4: off the tangent line the true dimension is min(1, δ) (free first-return pieces plus Solomyak–Takahashi 2021), with proved brackets for δ within 0.002, strictly below the formula. Rounds 5 to 9: certified brackets by ball arithmetic and no-collision proofs by p-adic ping-pong (the original examples at walls ±2 and ±12); the Boolean family (AND, OR, XOR are union fractals with centres 0, 1, ½); the plane size proved exactly for a modified example (1.12928) and pinned for the original; an explicit dense family for every pattern of class sizes, line and plane, with dim = min(d, D*); and exactly which cases break the formula (any collision drops the size below D*, with a concrete break); the exact size of a break without counting (on the collision surface, under three stated conditions, dim = min(1, s_F) via Hochman 2014; a 3-adic break exact at 0.4232693); the original break closed run by run up to 10,000 copies but not exactly (within 1.8e-4811 of s_F); round 12 proves no second collision for whole ranges of bad pairs covering 72.7% of the windows, for any run length, and shows range searches can only stall on a closed, measure-zero line-up set; round 13 shows every bad pair with a ≤ 10⁶ stays a positive distance from that set (so no second collision there; the original break within 6.0e-480966 of s_F), but the distances shrink like random numbers' do, so this route can't finish the proof. Round 14 turns a second collision into an equation in powers of 2, 5 and 19 (Conjecture 14.4 stays open; every bad pair with a + b ≤ 2,000 settled exactly). Round 15 finds a fingerprint for trips off the line: if equal fingerprints arise only through the canonical form (Conjecture 15.3, no clash among 29.2 million words), the original break is exactly s_F; the first case is proved by hand. Round 16 proves 15.3 by computer for every pair of words with at most two N/K letters, and shows no three-letter word has a fingerprint made only of 2, 5 and 19 (Baker-type bounds, LLL, exact checks). Round 17 extends 15.3 to every pair where one word has at most two N/K letters and the other at most three (except words starting N N), and corrects round 16's use of Matveev's bound with its results unchanged. Round 18 proves three against three (computer-assisted, with a new by-hand bound on the factors 19), so 15.3 holds for every pair of words with at most three N/K letters each, and an independent recheck confirms rounds 16 and 17. Round 19 proves four letters against one, two, three and four (computer-assisted, with a by-hand bound on the factors 19), so 15.3 holds for every pair of words with at most four N/K letters each; at five letters the factor-19 bound fails for one family, so the next length needs a 19-adic step; five letters and longer rest on the searches. Round 20: an independent session redid rounds 18 and 19 from the statements alone and confirms them, and at five letters every unbounded factor-19 case has one two-logarithm 19-adic form, which a published bound and an exact digit argument handle, so five letters looks like a bigger run of the same method (judgement, not run). Round 21: the levels 1, 2, 4, 8 Brennan pointed to are the four letters' powers of 2, set by the example's chosen numbers, so they cannot cap the lengths; and if 1 + 19 = 20 is the only balance of 2-5-19 numbers with word-shaped sides (Conjecture 21.2, searched, open), the conjecture holds at every length (proved by hand). Round 22: an independent session confirms that reduction, and of Conjecture 21.2, two numbers against one is proved by hand (only 19 + 1 = 20), two against two is Theorem 16.2 extended to a cone of ratios and holds to 300 digits; the general case is open. A lead toward a theorem, not a proof. 24 + 22 + 18 + 13 + 14 + 13 + 14 + 13 + 12 + 12 + 8 + 9 + 6 checks (all run in CI, which installs python-flint); 53 Lean theorems in the library as Topics.Lean_1_1_5__NewTies and 5 more as Topics.Lean_1_1_5__NewTies11. | [folder](topics/1__dials/1_1_5__new-ties/) |

### 1.2 Homothety dial k

| Code | Page | Links |
|---|---|---|
| **1.2.1-O** | Homothety-dial (k) survey. Three stops on the bare line; whole-number stops once the scale is pinned; one-mode counts are the Katz–Panjer (a, b, 0) class | [folder](topics/1__dials/1_2_1__homothety-dial-survey/) |
| **1.2.2-O** | Where k moves (lead R4): a forgotten hidden state with one "on" level keeps the one-dial law; a geometric ladder or linear interference bends it onto the plane dial (Ali–Mikhail–Haq, Kosambi–Felsenstein); Haldane crowding is not a frozen hidden state. | [folder](topics/1__dials/1_2_2__where-k-moves/) |
| **1.2.3-S** | The repetition dial: copies per element fall out of k (1/k cells); crowding between elements stays outside | [folder](topics/1__dials/1_2_3__repetition-dial/) |
| **1.2.4-S** | Size weighting as a dial, and what the circle operation leaves over (the 54.5%) | [folder](topics/1__dials/1_2_4__size-dial-residual/) · [page](topics/1__dials/1_2_4__size-dial-residual/index.html) |
| **1.2.5-S** | The growth dial: the law's weight (1 + k·t)^(1/k) as size in time, a line at k = 1, e^t at k = 0, blow-up for k < 0; zero, one, infinity and time on one dial; geometric and dynamic views meeting at the wall; compounding toward e (issue #20) | [folder](topics/1__dials/1_2_5__growth-dial/) |
| **1.2.6-S** | Real growth curves on the dial: k is the slope of the e-folding time; world population sat at k ≈ −1 for two centuries and turned through 0 near 1967; a k turning in time beats a fixed k but only ties Kapitza 1996, which is itself a turning dial (k = 1 − 2x·arccot x); transistors per chip still at k = 0 through 2021, clock speed stopped in 2003; a ceiling needs k without bound | [folder](topics/1__dials/1_2_6__real-growth-curves/) |

### 1.3 Curvature dial d (plane law)

| Code | Page | Links |
|---|---|---|
| **1.3.1-O** | Curvature-dial (d) survey. Three stops at k = 0 and nothing in between; corner weights are Lucas numbers; finite clocks on the turning side | [folder](topics/1__dials/1_3_1__curvature-dial-survey/) |
| **1.3.2-O** | The elliptic modulus on the curvature dial: κ = 1 − 2m joins tan to tanh; fingerprint R = 6/5 − (9/10)ε/κ², so any odd contact-3 map with R ≠ 6/5 is formally elliptic. Pendulum round (Nov 27): κ = 1 − 2E/E_top, reading 1 halfway to the turn, a cap past the separatrix. Lee–Yang round (Nov 27): a ring's Lee–Yang zeros are a pendulum's swing (edge = turning point, m = 1 − 1/k), and the 2D dial gas transition k = 3 + 2√2 is the separatrix of Onsager's modulus; mostly known, newly read; 11 checks. | [folder](topics/1__dials/1_3_2__elliptic-modulus/) · `Topics/Lean_1_3_2__EllipticModulus`, `Topics/Lean_1_3_2__EllipticPendulum`, `Topics/Lean_1_3_2__PendulumLeeYang` |
| **1.3.3-O** | Is the plane dial's d Hoffman–Ihara's q-deformation? No: their q is the line dial's k (q = 1 + k), so number-valued letters can't produce d. The plane dial's d switches on a second base, and the plane law is the addition law of (p,q)-numbers (Chakrabarti and Jagannathan 1991), with d = 0 exactly when one base is 1. Follow-ups: letting q be a jet 1 + N gives a two-base letter product (commutative, associative, d appears when three letters meet), but it is two of Bradley's q-MZVs side by side, so no new identity; at the dial's origin the jet gives the first-order q → 1 correction of Bradley's q-MZVs, and the slope rule ζ_q(s) = ζ(s) + (q − 1)·D(s) + o(1 − q) is proved for every word not starting with 2, 1, the missing 1/2 at ζ_q(2) being an area. Section 8 (Nov 29): words that start with 2, 1 too, moved onto section 7's words by Bradley's q-duality and generalized q-duality, so the slope is proved for every word at every depth. 9 + 13 + 9 + 9 + 11 checks; QDeformationDial.lean (13 theorems) and TwoBaseLetters.lean (9) written for Mathlib; both build clean (CI run 45955736148); SlopeTwoOne.lean (11, the word patterns) in the report-only Mathlib step. | [folder](topics/1__dials/1_3_3__q-deformation-dial/) |
| **1.3.4-O** | Lucas corner weights U_m(k, d) for the two-dial plane law. Early verdict: the weights are known Lucas sequences and the corner formula is probably folklore. Merged into the corner-weights stream. | [folder](topics/1__dials/1_3_4__lucas-weights/) |
| **1.3.5-O** | The Lucas weights' silent layers are the Temperley–Lieb (Beraha) points. | [folder](topics/1__dials/1_3_5__lucas-temperley-lieb/) |

### 1.4 Odds t and corner weights

| Code | Page | Links |
|---|---|---|
| **1.4.1-O** | Odds-dial (t) survey. t = 1 is the one self-dual stop where five laws meet; holographic three-party sharing starts at √2 − 1 | [folder](topics/1__dials/1_4_1__odds-dial-survey/) |
| **1.4.2-O** | Negative odds and the wall at −1. The wall is the third corner with never and certain (one six-map symmetry); −1 < t < 0 is backward clock time, while the thermodynamic arrow is the complement 1/t; token mechanic for games | [folder](topics/1__dials/1_4_2__negative-odds/) |
| **1.4.3-O** | Corner weights: every corner is a principal minor of one matrix; Cauchy matrices give soliton pair weights (lead; frame ours; parts DRAFT) | [folder](topics/1__dials/1_4_3__corner-weights/) |
| **1.4.4-O** | Which parts of the cube can carry a weight? Square faces as a reordering cost give soliton pair weights (known vertex-operator picture; cube framing ours) | [folder](topics/1__dials/1_4_4__cube-weights/) |
| **1.4.5-S** | Fractional power sets and choice grades | [folder](topics/1__dials/1_4_5__fractional-powerset/) · [page](topics/1__dials/1_4_5__fractional-powerset/index.html) |
| **1.4.6-S** | Power set dials: one dial per element (merging, complement, primes, other sets) | [folder](topics/1__dials/1_4_6__fractional-powerset-dials/) · [page](topics/1__dials/1_4_6__fractional-powerset-dials/index.html) |

### 1.5 Size r, zoom and fractal dials

| Code | Page | Links |
|---|---|---|
| **1.5.1-O** | Similarity-ratio (r) survey. Kraft into Moran; rᴰ acts as k only at a fixed exponent; the 7/8 ratio ladder | [folder](topics/1__dials/1_5_1__ratio-dial-survey/) |
| **1.5.2-S** | The zoom dial: size as one new input; dimension comes out at the wall (Moran's equation) | [folder](topics/1__dials/1_5_2__zoom-dial/) |
| **1.5.3-S** | Fractal boxes: does a box of fractional dimension give a fractional power set? | [folder](topics/1__dials/1_5_3__fractal-boxes/) · [page](topics/1__dials/1_5_3__fractal-boxes/index.html) |
| **1.5.4-S** | Hidden dials of a half box: the circle operation has dimension and weights, lacks only a zoom dial | [folder](topics/1__dials/1_5_4__fractal-dials/) |
| **1.5.5-O** | Fractals through the law. One k makes no fractal: every law map fixes the wall, so the attractor is that one point (real, complex and matrix values alike). One wall per map (its own k) gives the whole zoo: two walls the Cantor set, three complex walls Sierpinski, matrix slopes the fern; the walls of all words are the fractal's addresses. Bridges, all to known math: chaos (dimension = entropy ÷ Lyapunov, Lyapunov = mean log lift), Mandelbrot (self-composition started at the wall, the critical point), turbulence cascades (multipliers are lifts, the p-model fits ζ_q within 0.02, a dead eddy is the wall), and iteration as an exact Gibbs temperature in the chaos game (not the Onsager dial). Sharpening proposed: a field of walls. 33 checks. | [folder](topics/1__dials/1_5_5__fractals-through-the-law/) |
| **1.5.5.1-O** | The Mandelbrot set through the law, round 2 of 1.5.5. Self-compose at dial k, then shift at a second dial k′: in the chart u = (1 + k′s)(1 + kx) the step is exactly u ↦ u² + c with c = (k − k′)s(1 + k′s), so the fractal comes from the dial difference and one dial gives c = 0 (no set). Read through the law: the wall is the critical point, a bulb's centre is a shift where the wall returns to the wall (1, 1, 3, 6, 15, 27 for p = 1 to 6), a bulb is where the composed slope (a product of 2·lift) is under 1, escape is reaching the k = 0 wall at infinity. The boundary (dimension 2, MLC open) stays outside. All facts about the set known (Douady–Hubbard); the two-dial step and readings are ours. 12 checks. | [folder](topics/1__dials/1_5_5__fractals-through-the-law/1_5_5_1__mandelbrot/) |

### 1.6 Order dial q and composition order

| Code | Page | Links |
|---|---|---|
| **1.6.1-S** | Composition, order and the collection laws: the circle operation as stretches about one centre, order cost as a wedge, the route to quantum, no functor half power set | [folder](topics/1__dials/1_6_1__order-dial/) |
| **1.6.2-S** | Order-dial (q) survey. Binomial to q-binomial; face weights q^area; no special point beyond the roots of unity | [folder](topics/1__dials/1_6_2__order-dial-survey/) |
| **1.6.3-X** | Torsion. Derived, not a new dial; it's the law's order gap at second order. Scalar and two-dial laws have none; chains are the flat f=0 member (torsion k·[A,B]); the 3-sphere sum is exactly x^½ y x^½ (f=1, none), forced by −(a⊕b)=(−a)⊕(−b); in-between f = the order-dial λ breaks the law's rules. No lead; 8 checks. | [folder](topics/1__dials/1_6_3__torsion-dial/) |
| **1.6.4-S** | Chaos as repeated self-composition: dynamical systems as functors, order invisible to iteration but needed for entropy, centre patterns and trace monoids, the order dial q as a switch for entropy, streams and Pollard rho. 52 checks. | [folder](topics/1__dials/1_6_4__chaos-composition/) · `Topics/Lean_1_6_4__ChaosComposition` |
| **1.6.5-S** | Union-find, the inverse Ackermann function and the Lee–Yang circle: Ackermann as the fused ladder at a = 1, union-find cost as the ladder run backwards, Asano's proof read as union steps, the dial k = 1 as the switch, which moves keep the circle and what that says about the Riemann route. 22 checks. | [folder](topics/1__dials/1_6_5__union-find/) |

### 1.7 Height flow

| Code | Page | Links |
|---|---|---|
| **1.7.1-O** | Height flow: entropy family, running coupling and invariants. Invariants part DRAFT: the two-loop number of the height-s map is exactly 1/(3s), and the two half-height maps differ by the horn coefficient times \|sin πs\|. Entropy family is a modest catalogue entry (inside Tempesta's group-entropy framework); running coupling has no physics test; telling maps apart by the horn map is the known Écalle–Voronin theorem. | [folder](topics/1__dials/1_7_1__height-flow/) |
| **1.7.2-O** | The height flow read as a running coupling. Early verdict: behaves exactly like a marginal coupling, but so does any map with a double fixed point; no physics test found. Merged into the height-flow stream (`topics/1__dials/1_7_1__height-flow/`). | [folder](topics/1__dials/1_7_2__height-running-coupling/) |

### 1.8 Entropy as a dial

| Code | Page | Links |
|---|---|---|
| **1.8.1-S** | Entropy and knot theory for finding zeros and stable orbits: entropy is the nearest zero of a determinant built from the orbit's knot type (known, Milnor–Thurston); on a line it pins the window's entropy level exactly, but knot type cannot tell stable from unstable (saddle-node twins share it), and in the plane braids force at most the line's entropy; the chaos page's in-between entropies are hard-core gas zeros, sitting at the Jones index walls 4cos²(π/n) for the path pattern (known pieces joined). Not a lead. 25 checks. | [folder](topics/1__dials/1_8_1__entropy-knots/) · `Topics/Lean_1_8_1__EntropyKnots` |
| **1.8.2-O** | Entropy plus topology (Conley index, Lefschetz and Nielsen counts, Shub's floor) for finding zeros and stable orbits: the index tells stable from unstable twins where knot type can't, and gives Greene's residue class without derivatives; the dial square is Newton's method (König for m-fold), Δ is an entropy switch, real Newton has circle degree 2 − r, and Pólya's Jensen criterion for RH becomes a degree count (restatement). 30 checks. Also at 6.4. | [folder](topics/1__dials/1_8_2__entropy-topology/) |

### 1.9 Random-to-order dial (temperature)

| Code | Page | Links |
|---|---|---|
| **1.9-O** | Vortex temperature: the law mapped onto a vortex crowd, with Bell at the heart. A vortex core is the law's wall (cores composed by the law move right in Gross–Pitaevskii); one k runs from −1 (random) to −2 (clumped, the wall) along Onsager's temperature; deterministic motion matches sampling; a shared phase composed at dial i gives Bell's −cos and 2√2 (half turn and Born square as inputs). Open: derive the Born square. 14 checks Also at 5.3, 3.3 (Bell). | [folder](topics/1__dials/1_9__vortex-temperature/) · [write-up](topics/1__dials/1_9__vortex-temperature/README.md) |

## 2 Shapes

Folder: [topics/2__shapes/](topics/2__shapes/).

### 2.1 The cube and other solids

| Code | Page | Links |
|---|---|---|
| **2.1.1-S** | Tesseract coordinates | [folder](topics/2__shapes/2_1_1__tesseract/) · [page](topics/2__shapes/2_1_1__tesseract/page.html) |
| **2.1.2-O** | The simplex as its own shape; the shape dial and temperature (section 7). | [folder](topics/2__shapes/2_1_2__simplex/) |
| **2.1.3-O** | Laws from the hypersphere (i, π, e; orbits and hydrogen on one 3-sphere; gravity's 6 split, including the double copy). Follow-up `division-algebras/`: why only 1, 2, 4, 8 is one fact with the superstring's 3, 4, 6, 10 (the size-keeping product, Hurwitz; known, Baez–Huerta), and gravity is not more complete in any other ℓp shape (only p = 2 keeps rotations and angular momentum). Orbits across string theory's magic square (`division-algebras/magic/`): the turn per lap counts the bodies' charges, not the algebras (n − 1 for BPS bodies, 2(n − 1) for neutral ones; GR's 6 is the n = 4 case); a modest lead. With charges pointing different ways, the turn comes only from pairs of the black hole's charges: one charge alone never turns an orbit, and n − 1 is n(n − 1)/2 pairs added up (checks_misalign.py 6/6, figure D4). For two comparable black holes the pair rule survives at first order, each body's pairs weighted by its share of the mass (checks_twobody.py 6/6, figure D5). At the next order the pair rule becomes a ladder: pairs first, triples at second order, all four charges at third (checks_order2.py 7/7, figure D6). For two comparable black holes at second order, Gupta's published 2PN Lagrangian (transcribed in `sources/`) turned out to have one wrong static term; corrected, one-charge pairs do turn at comparable masses (T₂ = 9ν/2), retracting the earlier "still close" (checks_twobody2.py 6/6, checks_static.py 9/9, checks_kinetic.py 3/3, checks_bps.py 6/6, figure D7 corrected). Section 13: with charges pointing different ways the mass-share rule survives at second order except for one constant per pair (checks_mixed2.py 5/5, figure D8). | [folder](topics/2__shapes/2_1_3__hypersphere/) · `Topics/Lean_2_1_3__Hypersphere` |
| ↳ **2.1.3.1-O** | Newton's orbits and hydrogen's levels on one 3-sphere: does the swap rule give Mercury and fine struct | [folder](topics/2__shapes/2_1_3__hypersphere/2_1_3_1__orbits/) |
| **2.1.4-S** | One affine sphere for both plane dials: x² + kxy + dy² + w² = y is an affine sphere for every (k, d), H = 2^(3/2)(d − k²/4). | [folder](topics/2__shapes/2_1_4__affine-sphere/) · [page](topics/2__shapes/2_1_4__affine-sphere/index.html) |
| **2.1.5-O** | Shapes beyond the hypercube (associahedron, elliptope, pentagon, double copy). | [folder](topics/2__shapes/2_1_5__beyond-the-cube/) |
| **2.1.6-O** | The missing shapes: the 24-cell, the 600-cell and E8. | [folder](topics/2__shapes/2_1_6__exceptional-shapes/) |

### 2.2 Shape knobs and shape dials

| Code | Page | Links |
|---|---|---|
| **2.2.1-O** | One system of knobs for the useful shapes. Five topological knobs (rungs, holes, twists, gluing twist, cell attaching) combined by a + b + k·ab, plus the geometry dials, reach the useful shapes; Q⁵, K3 and exotic spheres are left outside. 9 checks | [folder](topics/2__shapes/2_2_1__shape-knobs/) |
| **2.2.2-O** | The law forces all four knobs. Several equations are divided differences of the same law power (330 shapes; K3 = 24 three ways), cone pinches fill the holes knob between whole counts, Hirzebruch's χ_y gives K3's signature with the plane law on k = y − 1, d = −y, and commuting Adams steps limit the number systems to four. Every useful shape on the list is reached. 4 checks | [folder](topics/2__shapes/2_2_2__law-forces-knobs/) |
| **2.2.3-O** | The law reaches the shapes the knobs missed. Reading k as the degree of the equation that cuts a shape out, −1 composed n + 2 times at k = d gives its Euler number (all 64 shapes with n, d up to 8), and dimension and degree fix Q⁵'s twist list and K3's −E8 ⊕ −E8 ⊕ 3H grid. 10 checks | [folder](topics/2__shapes/2_2_3__law-reaches-shapes/) |
| **2.2.4-S** | Shape dials: every angular shape (regular polytopes in 2D–6D, permutohedra, associahedra, hypersimplices, Birkhoff, cyclic polytopes, zonotopes, the elliptope) is the roundness dial p aimed at its faces, a ball at p = 2 and the exact shape at p = ∞; Wythoff's truncation depth is derived, not a new dial (a Minkowski sum of the corner shapes weighted by odds). Section 7 adds the topological shapes: holes and twists are whole-number picks, not dial settings, and Gauss–Bonnet makes the curvature take χ's sign. Section 8: the 120-cell is the unwrapped form of Poincaré's dodecahedral space; section 7's rule (the gluing forces the curvature) holds one dimension up and its cell is the m = 3 stop on a ladder of dodecahedron sizes, all known, so not a lead. 29 + 20 + 9 + 9 checks; FaceDial.lean (4 theorems), DepthDerived.lean (5) and TopologyShapes.lean (7) and Cell120.lean (6) compiled in the Mathlib map. | [folder](topics/2__shapes/2_2_4__shape-dials/) |
| **2.2.5-O** | Shape-dial survey: which proved laws slide into one another. | [folder](topics/2__shapes/2_2_5__shape-dial-survey/) |
| **2.2.6-O** | A dial from the sphere to the doughnut. The fractional rung alone can't do it (it only moves dimension); spinning a circle round an axis and sliding it outward does, and along it the curvature Euler number moves smoothly from 2 to 0 (2√(1 − t²)), composing by the law, with the doughnut as the law's cell count a + b + ab. 17 checks | [folder](topics/2__shapes/2_2_6__sphere-to-torus-dial/) |
| **2.2.7-S** | Shape directions map | [folder](topics/2__shapes/2_2_7__shape-directions/) · [page](topics/2__shapes/2_2_7__shape-directions/page/index.html) |
| **2.2.8-S** | Do shapes depend on shapes? Proof bodies order yes, whole laws no | [folder](topics/2__shapes/2_2_8__shape-dependencies/) · not yet published |
| **2.2.9-S** | Set operations on shapes as a core technique. The fused law is a union of independent slabs at k = −1/M; correlated shapes carry a pair dial; OR, XOR, AND and XNOR are the only commutative associative Boolean operations and sit at k, 2k and their complement mirrors; the e result is cube ∩ corner shape, moved by the ℓp exponent (Mittag-Leffler value) and by k (E(k) = (1 + k)^(1/k) + k/(1 + k), not found in print). | [folder](topics/2__shapes/2_2_9__shape-set-operations/) |
| **2.2.10-O** | Cube, simplex and sphere on one dial: what each step gives up. Yes, the roundness dial p already slides cube → sphere → cross-polytope; new, the law's own k slides the cube (k = −1, independent axes) to the simplex (k = 0), and the square root bends the simplex into the sphere. Bound: no k gives the sphere (1.7% off in 2D, worse with dimension), since the sphere's dimension step is not affine. | [folder](topics/2__shapes/2_2_10__cube-simplex-sphere/) |
| **2.2.11-O** | The shape space: dimension n, the law's k and roundness p act at once on one formula, |x₁|ᵖ ∘ₖ … ∘ₖ |xₙ|ᵖ ≤ 1. Sphere, cross-polytope (corner simplex) and cube are lines and faces along n. The law composes along the dimension axis (each axis is one y = mx + b step); p composes by powers; k only by endpoints. Sphere fit off p = 2 worsens with n. | [folder](topics/2__shapes/2_2_11__shape-space/) |

### 2.3 Coordinates

| Code | Page | Links |
|---|---|---|
| **2.3.1-O** | Polar coordinates for many dimensions: switching shapes by sliding numbers. | [folder](topics/2__shapes/2_3_1__polar-coordinates/) |
| **2.3.2-O** | Everything proved, recast in the polar coordinates; 5-region holographic sign check. | [folder](topics/2__shapes/2_3_2__polar-recast/) |

### 2.4 Conics and walls

| Code | Page | Links |
|---|---|---|
| **2.4.1-O** | Every conic section in our framework: the conics are the plane dial. | [folder](topics/2__shapes/2_4_1__conics/) |
| **2.4.2-O** | The shapes of the walls. 25 walls side by side in four shapes. Phase budget: under the law, positivity that survives the turn by i survives only two compositions (depth theorem, sector law), which is why every rescue so far is a two-part rescue; Ruelle 2010 explains the Knauf-chain wall. An organizing idea, not a breakthrough. 13 checks. | [folder](topics/2__shapes/2_4_2__wall-shapes/) |

### 2.5 Number-theory geometries

| Code | Page | Links |
|---|---|---|
| **2.5-O** | Number-theory geometries as ways to bend the hypercube: tropical (corners), permutohedron (paths), cluster algebras (cube into associahedra). | [folder](topics/2__shapes/2_5__number-theory-geometries/) |

## 3 Quantum

Folder: [topics/3__quantum/](topics/3__quantum/).

### 3.1 Why quantum needs i

| Code | Page | Links |
|---|---|---|
| **3.1-S** | Why quantum needs i: the twist fixes i's sign; path integrals as the weighted circle chain at an imaginary dial | [folder](topics/3__quantum/3_1__why-i/) |
| **3.1.1-S** | K as the Cayley–Klein curvature dial (κ = −k²/4) | [folder](topics/3__quantum/3_1__why-i/3_1_1__cayley-klein/) |
| **3.1.2-S** | Feynman's checkerboard and Kac's telegraph as one weighted circle chain (k = −i and k = −1) | [folder](topics/3__quantum/3_1__why-i/3_1_2__checkerboard/) |
| **3.1.3-S** | Adding a potential to the checkerboard and telegraph chain | [folder](topics/3__quantum/3_1__why-i/3_1_3__checkerboard-potential/) |
| **3.1.4-S** | The dial map: the framework does not make gravity a forced step | [folder](topics/3__quantum/3_1__why-i/3_1_4__dial-map/) |
| **3.1.5-S** | E, i and π from one dial, and where i lives in physics | [folder](topics/3__quantum/3_1__why-i/3_1_5__e-i-pi/) |
| ↳ **3.1.5.1-S** | Units at different levels: asymptotic safety, dimension flow and G (the RG flow of G as a circle-operation chain) | [folder](topics/3__quantum/3_1__why-i/3_1_5__e-i-pi/3_1_5_1__asymptotic-safety/) |
| ↳ ↳ **3.1.5.1.1-S** | Beyond one loop: G's running matches the circle operation only at one loop or large N (limiting result) | [folder](topics/3__quantum/3_1__why-i/3_1_5__e-i-pi/3_1_5_1__asymptotic-safety/3_1_5_1_1__beyond-one-loop/) |
| ↳ ↳ ↳ **3.1.5.1.1.1-S** | Height dial: e at rung height 1.10 fits 23/11 but misses every other published number (negative result) | [folder](topics/3__quantum/3_1__why-i/3_1_5__e-i-pi/3_1_5_1__asymptotic-safety/3_1_5_1_1__beyond-one-loop/3_1_5_1_1_1__height-dial/) |
| ↳ **3.1.5.2-S** | Does resolving the chain force the turn? Only reversibility and the classical path at every length force k = −i | [folder](topics/3__quantum/3_1__why-i/3_1_5__e-i-pi/3_1_5_2__chain-resolves/) |
| ↳ **3.1.5.3-S** | Dials for G: three published dials with stable ends, and G as the square of the stability-forced length | [folder](topics/3__quantum/3_1__why-i/3_1_5__e-i-pi/3_1_5_3__g-dials/) |
| **3.1.6-S** | The circle operation as κ-Poincaré momentum addition Also at 4.1. | [folder](topics/3__quantum/3_1__why-i/3_1_6__kappa-poincare/) |
| **3.1.7-S** | Path integrals in a stronger sense: the three published pieces that make the chain a real path integral | [folder](topics/3__quantum/3_1__why-i/3_1_7__path-integral-strong/) |
| **3.1.8-S** | Rotations force one shared i, the quantum paper for arXiv (not submitted). "Only energy differences matter" plus energy = ħ × turning rate forces one quarter turn J shared by every Hamiltonian and subsystem; energy conservation (A2) is derived, the shift rule (A4) follows from composites, and antisymmetry (A1) comes from stability; Planck–Einstein follows from "the rate depends only on the energy", composites rule out a gap and force one ħ, and A0 can be replaced by the energy-zero principle for measurements; A5 renamed "No superselection". A clean proof, not new physics; expert check pending. 32 checks; 69 Lean theorems in the library as Topics.Lean_3_1_8__EnergyShift, Booking, Stability, PlanckEinstein, NoGap, Unseen, Averages and AveragesPE; main.tex, figures and ancillary checks in arxiv/ | [folder](topics/3__quantum/3_1__why-i/3_1_8__rotations-force-i/) |
| **3.1.9-S** | Reflection positivity on the dial: holds on the real axis (positive energy, k·E ≤ 0, for rewind slices), fails off it, and the Wick turn gives one i for every Hamiltonian, the paper's (A4). 15 checks; 23 Lean theorems in the library as Topics.Lean_3_1_9__ReflectionPositivity | [folder](topics/3__quantum/3_1__why-i/3_1_9__reflection-positivity/) |
| **3.1.10-O** | Why quantum needs i, widened to a small bridge toward gravity: a constant energy shift is invisible only when it commutes with everything, which is why quantum mechanics needs i and where gravity differs (gravity weighs a constant energy); runs through the derivation of i, the charged spinning bubble and the cosmological constant. A reading, not a unification; the short paper is unchanged. Nov 29: Part 5 records the unimodular lead tested against supernovae, DESI and the CMB (no tested quantum source of a changing constant survives; the fit page itself is not in this version), and Part 1.1 asks whether quantum needs rotation rather than i (same thing: one quarter turn shared by every system is i; a turn per system is real quantum mechanics, which the 2022 network experiments rule out). 19 checks (U2 skips here, where the fit page is not included), 9 figures; Lean only for Part 1 (the short paper's theorem) | [folder](topics/3__quantum/3_1__why-i/3_1_10__bridge-paper/) |
| **3.1.11-O** | Unimodular gravity and why quantum needs i (Nov 28). In unimodular gravity a constant vacuum energy is exactly a shared phase in its time, so why-i's key assumption holds and one shared i is forced; the same fact is why vacuum energy doesn't gravitate there. The physics is known (Unruh 1989; Henneaux and Teitelboim 1989); reading it as why-i's assumption A4 is ours. A real lead with limits: it doesn't explain the cosmological constant's size, and four known objections stand. 8 checks. | [folder](topics/3__quantum/3_1__why-i/3_1_11__unimodular/) |
| **3.1.12-O** | Does quantum need rotation, or i? (Nov 29). Quantum mechanics can be written with turns and no number i (Madelung; Stueckelberg), but the turn must be shared: in Renou et al.'s network game one quarter turn shared by every system scores 6√2, the complex value, while a turn per system is a case of real quantum mechanics with independent sources, capped near 7.66 (our models reach 6.83); Chen et al. measured 8.09. Same thing as i; not a new physics lead. 12 checks, 3 figures | [folder](topics/3__quantum/3_1__why-i/3_1_12__rotation-test/) |

### 3.2 Spin and i

| Code | Page | Links |
|---|---|---|
| **3.2-O** | Is there a tie between "can the twist bubble spin?" and "why does quantum mechanics need i?" (Nov 27, 2 | [folder](topics/3__quantum/3_2__spin-i-tie/) |
| **3.2.1-O** | Does the law force Shannon's chain rule? | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_1__chain-rule/) |
| **3.2.2-O** | One clock for everything: does the i survive, can the clock make the odds, and what does twisted time | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_2__clock-test/) |
| **3.2.3-O** | Does the law's union rule plus "information adds" force the 2√2 circle? | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_3__forces-circle/) |
| **3.2.4-O** | Why the quantum ceiling is 2√2: information causality, read through the law | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_4__info-causality/) |
| **3.2.5-O** | Spin–i round 20, what the Born square needs. Not i or two ordered axes: one turn that mixes the readings is enough, and the law's single complex XOR step already forces q = 2. 5 checks Also at 3.3. | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_5__born-needs/) |
| **3.2.6-O** | Spin–i round 21, the law's step picks the odds power. A real (coin) step keeps plain odds, q = 1; a complex step keeps the square, q = 2, only at k = −2; a step bent between them keeps no total. 5 checks | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_6__step-power/) |
| **3.2.7-O** | Can the law give Shannon's chain rule instead of assuming it? | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_7__crack-chain/) |
| **3.2.8-S** | Does information causality follow from the coin rule plus no-signalling? | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_8__ic-from-coin/) |
| **3.2.9-O** | Is the interference rule the law in disguise, and what does averaging do? | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_9__interference-law/) |
| **3.2.10-S** | Round 15: the coin-rule chain as a Lean file | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_10__lean-proof/) |
| **3.2.11-O** | Does linear mixing pin the information dial to k = 0? | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_11__linear-mixing/) |
| **3.2.12-O** | Round 13: the law against Masanes and Müller's five rules | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_12__mm-map/) |
| **3.2.13-S** | Does "one entropy for mixing and measuring" round a polygon into a disk? | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_13__polygon-entropy/) |
| **3.2.14-S** | Has anyone proved information causality with a Rényi or Tsallis entropy? | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_14__renyi-bound/) |
| **3.2.15-O** | Round 14: can the law's flip be built from smooth turns? | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_15__smooth-turns/) |
| **3.2.16-O** | Round 16: do two of the law's flips glue into full 3D spin? | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_16__spin-3d/) |
| **3.2.17-S** | A three-slit cap on the law's k | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_17__three-slit-cap/) |
| **3.2.18-S** | Round 17: does the uncertainty rule for 50/50 readings bring out the flips' sign? | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_18__uncertainty-sign/) |
| **3.2.19-O** | Spin–i round 19, the time-helix chain on two axes becomes Rodrigues' rule for composing 3D rotations, g₁ ∘ g₂ = (g₁ + g₂ + g₁×g₂)/(1 − g₁·g₂); its twist is the cross product, which comes from the spin product, not the helix. 6 checks | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_19__helix-two-axes/) |
| **3.2.20-O** | Spin–i round 18, the law with spin-matrix values. It doesn't force the anticommuting sign, but A ∘ B − B ∘ A = k·(AB − BA), and the flips anticommute exactly where order matters most and where averaging both orders leaves the k = 0 law. 6 checks | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_20__matrix-law/) |
| **3.2.21-O** | Spin–i rounds 13 to 17 in one summary: spin and i meet where two of the law's flips anticommute and each leaves the other at 50/50; smooth complex turns of those flips give 3D spin, and the third axis needs i. The law supplies each flip and each turn but not the gluing sign | [folder](topics/3__quantum/3_2__spin-i-tie/3_2_21__summary-13-17/) |

### 3.3 Born rule and probability

| Code | Page | Links |
|---|---|---|
| **3.3.1-O** | Does the whole Born rule fall out of the law? (Nov 30, 2026) | [folder](topics/3__quantum/3_3_1__born-from-law/) |
| **3.3.2-O** | Is probability entanglement? Time, small loops, the helix and the union rule. Mostly known results; one lead: the AdS₃ cross-ratio read as a clock's tick probability, which explains why ∘₋₁ appears there. A hidden loop or helix still hits Bell's wall. Section 9 (second pass): gluing by ∘₋₁ holds in heated, excited, squeezed and spinning states; the dial moves only when a bath is forgotten. | [folder](topics/3__quantum/3_3_2__probability-entanglement/) |

### 3.4 Path sums and the classical limit

| Code | Page | Links |
|---|---|---|
| **3.4.1-O** | How quantum paths add up to everyday laws, and path sums as database aggregates. The circle operation does the bookkeeping along a path, but the canceling that gives Newton's laws is ordinary addition, so no new physics. Two tidy pieces: one dial map of path aggregates (counting, least action, quantum, statistical), and the height flow as a critical family tree. | [folder](topics/3__quantum/3_4_1__quantum-to-classical/) |
| **3.4.2-O** | Quantum action: action is area; the q dial in 3D quantum gravity. | [folder](topics/3__quantum/3_4_2__quantum-action/) · `Topics/Lean_3_4_2__QuantumAction` |
| ↳ **3.4.2.1-O** | Cut-independence from the swap rule's q weights: Turaev–Viro cut-independence at a root of unity (known; closes the question, no new direction). | [folder](topics/3__quantum/3_4_2__quantum-action/3_4_2_1__cut-independence/) · [page](topics/3__quantum/3_4_2__quantum-action/3_4_2_1__cut-independence/index.html) |

### 3.5 Noise and tunnelling

| Code | Page | Links |
|---|---|---|
| **3.5.1-S** | Quantum noise | [folder](topics/3__quantum/3_5_1__quantum-noise/) · [page](topics/3__quantum/3_5_1__quantum-noise/index.html) |
| **3.5.2-S** | Entropy and quantum noise | [folder](topics/3__quantum/3_5_2__entropy-noise/) · [page](topics/3__quantum/3_5_2__entropy-noise/index.html) |
| **3.5.3-O** | Tunnelling as a dial boost: a barrier is the boost at q = −1, a lossless mixer at q = +1; phase-averaged half-chords compose by ∘ with k = −2K. Rewind: a barrier keeps the whole spread on a ladder of fused laws ∘ₖ, k = n(n + 1), none with a wall; a 50/50 mixer erases the odd rungs. | [folder](topics/3__quantum/3_5_3__tunnelling/) · `Topics/Lean_3_5_3__Tunnelling` |

## 4 Gravity, spacetime, time

Folder: [topics/4__gravity/](topics/4__gravity/).

### 4.1 Relativity and boosts

| Code | Page | Links |
|---|---|---|
| **4.1.1-S** | Relativity | [folder](topics/4__gravity/4_1_1__relativity/) · [page](topics/4__gravity/4_1_1__relativity/index.html) |
| **4.1.2-S** | Twisted boosts and Gravity Probe B | [folder](topics/4__gravity/4_1_2__twisted-boosts/) |
| **4.1.3-S** | Precession. Thomas, Foucault and Berry precession from one swap rule of the circle operation (known physics, cube reading ours); open lead: frame dragging from the swap rule. 23 Lean theorems. Also at 3.2. | [folder](topics/4__gravity/4_1_3__precession/) |
| **4.1.4-S** | Derivative rungs under a boost (Brennan's hunch: add at velocity, multiply at acceleration, power at jerk, ...). Half right: velocity adds and lab acceleration multiplies (by w³, w = dt/dt′), but jerk and every higher rung only multiply-and-shift (y = mx + b, slope w^(n+1)); in proper time every rung above velocity is unchanged. Proved bound: boosts form a group and the ladder is associative only at add and multiply, so no derivative rung can combine by power or higher. 4 Lean theorems, 15 checks. Also at 0.2. | [folder](topics/4__gravity/4_1_4__derivative-rungs/) |

### 4.2 Curved space and general relativity

| Code | Page | Links |
|---|---|---|
| **4.2.1-S** | General relativity through the circle operation | [folder](topics/4__gravity/4_2_1__general-relativity/) · [page](topics/4__gravity/4_2_1__general-relativity/index.html) |
| **4.2.2-S** | Curved space from the circle operation, and four bridges to Einstein's equations (Jacobson, teleparallel, Lovelock, Deser) | [folder](topics/4__gravity/4_2_2__gr-bridges/) · [page](topics/4__gravity/4_2_2__gr-bridges/index.html) |
| **4.2.3-O** | Curved space from counting (1 + 1 dimensions) and the river; radial-plane follow-up. | [folder](topics/4__gravity/4_2_3__curved-space/) |
| ↳ **4.2.3.1-S** | Counting in a black hole's radial plane | [folder](topics/4__gravity/4_2_3__curved-space/4_2_3_1__radial-plane/) |
| **4.2.4-O** | Gravity from the theory. Frame dragging from boosting Newton's field with the plane dial (matches Gravity Probe B, LAGEOS, the double pulsar); the inverse-square law is restated, not derived. Follow-ups: a velocity-line rule gives 1/r² and n = 3, and the river rebuilt on it is exactly Schwarzschild; the dimension dial gives 1/r^(D−1) from flux, and the pictures meet only at D = 3. Jet river: for the river, every field equation is the second layer Q of the cell's one-step cube, so the velocity rule for every cell gives exact Schwarzschild; spin works to first order, full Kerr needs cells that also rotate. Spinning river: Kerr from a flat lattice, each cell a velocity and a turn, shown as Kerr's clock effect (a 2πa clock gap per lap). Kerr and Kerr–Newman from one move: the source's height turned by i (Newman–Janis read as the dial's rotation number) gives the lattice, cell speed, cell turn and, with charge, the field. One shear per cell can't hold two bodies; at rest clock rates add by velocity addition and the strut's push is Newton's force. Round 12: two spinning bodies in orbit, the orbit's decay, the spins and the wave (clock rates multiply; GW150914's run-up and ring-down to leading order). Round 13: tested at the next level (2PN) with a clock riding on one body; the rules are exact through 1PN and for a test mass but miss at 2PN by ν(15/2 + 9Δ/2 − 23ν/3), most likely gravity's own field energy between the bodies. Round 14: that field energy as a fourth rule closes 92% of the 2PN miss at every mass ratio, and what is left is exactly one point-like term at each body. Round 15 derives it (a speeding-up body's own field squared): the 2PN miss is 0 at all six mass ratios, the orbit's size matches the known 2PN law, and the field checks against Blanchet, Faye and Ponsot (1998) term by term. Round 16 splits Kerr's orbit factor: the spin's 8 is energy times the rays' twist (electromagnetism's 4 doubled), the −3 is Newton's pull of the shifted source. Round 17: around the shifted source Newton's orbit obeys Kepler's law exactly in the shift's radius, with orbit factor exactly 1 − 3a²/r², so the whole tower of shapes leaves one −3. Rounds 18 to 22: tilted orbits feel the whole tower again; over the poles Kerr's extra terms are the river's push meeting the mass, which in the equator the twist cancels exactly; the jet rule adds one push-meets-twist piece; and both wobbles of a circular equatorial orbit obey one law, D − 3(v − q)² and D + 3(v − q)², so the shape term stays Newton's −3 at every strength. Round 23: in Mino time Kerr's orbit equations are exactly Newton's for the shifted source (Euler's two-centre problem at ±i·a) plus one mass term in each, which carries all of round 19's polar a²M/r³ terms. Round 24, a literature check: the radial and polar equations as Newton's ring are already in print (Eleni and Apostolatos 2019), the stiffness law in another form (Teo 2021); the clock and turning terms and the exact polar coefficients were not found. Round 25 splits the one term into the river's pieces: the time part is Newton's ring with mass M E², so per unit energy it is Newton, and over the poles the push alone makes every relativistic change to the orbit's shape. Round 26 does the same at the equator: push (L²), twist (−2aL) and Newton's ring (a²) together close the square (L − a)² behind round 22's law. Round 27 adds charge (Kerr–Newman): it sits in mass's slot in every piece, as the mass less the field's energy outside r, and the twist's 8qv becomes 8qV. Round 28 splits the shadow: the time part alone bends light by Newton's half and traps none, the push makes the photon sphere and the shadow's size (√27 M, matching the Event Horizon Telescope's Sgr A*), and the twist shifts it and gives Kerr's D shape. Round 29 splits the Sun's radar echo delay, with the prediction committed before the comparison (3028033): the time part gives half, the push the other half, so γ = 1, as Cassini measured (Kerr predicts the same, so it confirms the push at full strength). Round 30 takes two bodies to the third level: the rules' numbers are rational and relativity's has −(205π²/96)ν x⁴, so the rules stop matching at every mass ratio but a test body; the size floor, predicted and committed (82b48d2) before any bound was looked up, is 0.65 of φ₆ at equal masses, 2.3 to 11 times what GWTC-4.0's 66 events allow. Round 31 asks where a π² can come from: of every overlap of two bodies' fields only body 1's field squared over body 2's field squared gives π²/4, so it first appears when field energy acts on field energy; at rest it gives none, moving it does, and once the term respects boosts it lands only where relativity has it; on circles the fifth rule's job is one number, K = 41/16 (the target; the river's own value is not yet derived). Round 32 gives field energy the light-speed lag: the lag cancels the time part's π² exactly, leaving a total time derivative, so field energy within one part of the field makes no π² and the 41/16 has to come from the time part, push and twist meeting each other (lead, narrower). Round 33 pins relativity's π² with two orbit numbers coordinates can't change (circle energy, periastron advance) to one term, the two bodies' squared-field overlap felt through their acceleration, weight 41/16; round 31's v₁₂² form gets circles but not the periastron, and the time part meeting the push at rest makes none, so it must come from moving meetings with the push or twist. Round 34: the river's own rules give 0 and boosts and the jet rule leave the strength free (the term is boost-invariant alone); a consistency rule, field energy pulling, pushing and dragging like mass, fixes it, and that rule is known to give Einstein's equations and so 41/16 (lead, as a question about foundations). Round 35: if everything rides the river the same way, its own energy included, field energy must pull at the first level with exactly the strength rounds 13–15 put in by hand (Nordtvedt's η = 4β − γ − 3 = 0 with the push's γ = 1), which the Moon's orbit measures to about 10⁻⁴; at every level the time study's Jacobson route gives the same rule and so 41/16, assuming the same entropy per area on every patch. Round 36 tests that assumption on the time study's chain: entropy per area is the same at every place (only mass × step enters), but the same in every direction only without a grid; a square grid's diagonal patches keep about 9% more when refined, randomly scattered points hold the same in every direction (1.017 ± 0.013). Rounds 37–40 add speed: points scattered at random through spacetime have no frame of their own (a moving patch changes by exactly 0 with the region moving along, in 1+1 and 2+1), while a grid picks out a rest frame and, in 2+1, a direction; none of seven cutoffs gives a clean area law at this size. 168 checks. Also maps every idea of a frame along the dial (turn = d × area), adding Larmor's theorem and spinning fluids. | [folder](topics/4__gravity/4_2_4__gravity-from-theory/) |
| ↳ **4.2.4.1-O** | How the dimension dial sets the power of gravity (Nov 26, 2026) | [folder](topics/4__gravity/4_2_4__gravity-from-theory/4_2_4_1__dimension-dial/) |
| ↳ **4.2.4.2-O** | The river as a jet field (Nov 26, 2026) | [folder](topics/4__gravity/4_2_4__gravity-from-theory/4_2_4_2__jet-river/) |
| ↳ **4.2.4.3-O** | The river model of gravity, rebuilt on the velocity-line rule (Nov 26, 2026) | [folder](topics/4__gravity/4_2_4__gravity-from-theory/4_2_4_3__river-rebuild/) |
| ↳ **4.2.4.4-O** | The spinning river, and every idea of a frame (Nov 26, 2026) | [folder](topics/4__gravity/4_2_4__gravity-from-theory/4_2_4_4__spinning-river/) |
| ↳ **4.2.4.5-O** | Why do orbits' velocities run straight in the dial geometry? (Nov 26, 2026) | [folder](topics/4__gravity/4_2_4__gravity-from-theory/4_2_4_5__velocity-lines/) |
| **4.2.5-O** | Every force as curvature (and twist), spacetime included. Our law on square matrices, a + b + k·ab, chained round a small loop gives each force's field: electromagnetism, weak, strong and gravity's full curvature (Weyl, Yang–Mills, Wilson: known; the loop identity and reading are ours). The k·ab cross term is what separates light from the other forces: it is the gluon and W self-interaction, and the weak force's field is the curvature of a hidden 3-sphere; C_A = 3 matches LEP; Gravity Probe B from one 4D chain (+0.1σ). Witten 1981 limit noted: fitting all three forces this way needs 11 dimensions and gives no left-handed matter. Round 5 (`round5/`): the strong force from a hidden SU(3) space; the commutator field is its twist and C_A = 3 is its curvature (QCD's number as geometry, not a new prediction). Round 6 (`round6/`): the same loops as the action give the Yang–Mills equation and both Friedmann equations (symmetry-reduced; the full set is Regge 1961). Round 7 (`round7/`): twisting the hidden space makes massless matter only in left–right pairs; flux through a hidden 2-sphere gives one hand (known, 1983), so left-handed matter would need something that acts like flux. Round 8 (`round8/`): varying the loop action gives all ten of Einstein's equations for a generic metric and Maxwell's equations from the 5D chain (textbook; smooth metric, not Regge). Round 9 (`round9/`): at the rotation end of the dial the law's own twist is 2 whole turns of flux on the closed velocity sphere, and matter charged under it comes out one-handed; at relativity's end the space is open and the flux unbounded; the hidden 2-sphere and the charge are assumed, not derived. Round 10 (`round10/`): dividing by the law's complex corner, as ⊕ does, leaves a charge ½ under the twist on top of spin, so flux 1 and one massless left-handed mode; a choice the law suggests, not one it forces (ordinary spinor bookkeeping gives charge 0). Round 11 (`round11/`): Regge's way, space glued from flat pieces; a loop's turn is the corner's deficit, the law's twist matches the deficits on average (not corner by corner, a known feature), and Regge's action tends to Einstein's (Euclidean 2D and 3D only). Round 12 (`round12/`): the law sizes the pieces itself (its own distances on 3D velocities, Ungar's Möbius addition at q = −1); the glued 3-sphere tends to Einstein's action and the deficit read back is q times a fixed constant at both ends of the dial (the starting corners are still given). Round 13 (`round13/`): the law grows the 600-cell's 120 corners from rest with 72° icosahedral kicks (only 72°/144° close); Regge read-back 0.04% off 6π², Λρ² → 1. Round 14 (`round14/`): real 4D spacetime from flat Minkowski slabs: Schläfli with boosts at spacelike hinges, Einstein's action at second order, de Sitter grown slab by slab (time put in by hand). Round 15 (`round15/`): boost loops on the slabs compose by the law at q = −1 (Thomas–Wigner, known, Ungar); time read as the fused shift: growth, bounce, de Sitter length 1/k, horizon; Λ = 3k², signature = k real. Round 16 (`round16/`): does q set k? At a moment of rest q fixes k = √q, so Λ = 3q (Regge Λ/q → 3; grown universe k/√q = 1.0012). The time step, the sign of time and Λ relative to the piece count stay inputs. Round 17 (`round17/`): electromagnetism as loops on the law-grown 3-sphere. Light's levels approach 4, 9, 16 with two equal hands; the law's q = +1 twist is the Hopf fibre, so round 10's charge ½ is the Hopf phase, and on the law's pieces that field is a lowest photon of one hand (overlap 1.0000; hand corrected in round 18). The match of space and boost group is by convention. Round 18 (`round18/`): the law's two 3-spheres are one. At q = +1 the law is the unit quaternions' symmetric product √x·y·√x; the 2D boosts are points of the grown space; round 13's 120 corners close into the binary icosahedral group; the law has no hand of its own. Corrects round 17's hand (the law's field is curl +2). Round 19 (`round19/`): at q = −1 the law is the Lorentz boosts' symmetric product: relativistic velocity addition, twist = Thomas–Wigner rotation; the dial's sign picks Spin(4) or Spin(1,3); flat spacetime is the Milne cone over the law's q = −1 space. Textbook once recognised; closes the gap. Round 20 (`round20/`): de Sitter from the law. The same law with a Lorentzian dot product is a de Sitter symmetry; its twist is a Lorentz transformation; space runs at +q, time at −q, light untouched; the law's metric solves Einstein with Λ = 3q (symbolic), matching round 16. Still put in: the Lorentzian dot. Round 21 (`round21/`): why Lorentzian? The law sees a direction as turning (space), boosting (time) or plain (light); one boosting direction plus three turning ones is the only choice with closed space, ordered time, dial-free light and no time loops; round 15's fused-shift time works only along a boosting direction. The needs are inputs. Round 22 (`round22/`): light and matter in the law's de Sitter. Maxwell reads back unchanged in the law's chart; photon energy falls as 1/a with the count kept; the law's light ray reaches the horizon a quarter of the way round; the law's mesh carries the same redshift; the law's tilted time lines are free particles. Textbook; no new lead. Round 23 (`round23/`): matter curves the law. A point mass gives Schwarzschild–de Sitter with the law's Λ = 3q (Kottler, textbook); with no mass it is exactly the law's spacetime; the dial sets the largest black hole (27qM² < 1); a ball of dust keeps the law's slices inside at a larger dial, q_in = q + 8πρ/3 (Oppenheimer–Snyder with Λ); the mass's tidal (Weyl) curvature is the one part the law's geometry doesn't have. Round 24 (`round24/`): charge on the law. Charges on the law's mesh make light exactly as Maxwell says: a + and − pair gives Coulomb on the 3-sphere (cot χ/4π), Gauss's law holds exactly, and a moving charge radiates more the quicker it moves (Larmor); on the law's closed space total charge must be zero; round 10's charge ½ is a coupling on the sphere of directions, not a source in space. Textbook; no new lead. Round 25 (`round25/`): twist, dial and tide. The law's twist is the weak force's meron (f = 1, the hilltop between its vacua f = 0 and f = 2, Chern–Simons number ½); an even twist only raises the dial (q_in = q + 8πGρ/3, no tide); a q that varies from place to place makes the tide, exactly 3/2(q̄ − q_loc) (Schur's lemma); so the chain runs twist → q → tide. Textbook; no new lead. Round 26 (`round26/`): moving tide and waves. The magnetic half of the tide comes only from motion (B = 3ḣ/a on squashing slices); a slow spin in the law's de Sitter gives frame dragging 2J/r³ with q dropping out; the law's lowest gravitational wave (n = 3) is frozen, swings once through the waist and refreezes; a ripple in the weak-force twist makes gravitational waves only on the law's f = 1 field (couplings 3 and −6, zero at the vacua). Textbook; no new lead. Confirms round 25's two citations. Round 27 (`round27/`): the gravity prediction hunt, run with the prior-art audit. Read literally, the law sets today's curvature to Ω_k = −Ω_Λ, which data rules out by hundreds of sigma. Its tie to Einstein holds only at a moment of rest, and our past had none. The one open, testable item is closed slices of any size, which is chosen, not forced; DESI DR2+CMB leans open at 2.1σ, against it, and Planck+BAO is neutral. What the law does fix (the f = 1 field, the n = 3 wave) is out of reach. No new lead. Round 28 (`round28/`): the law doesn't force closed space. One de Sitter spacetime carries closed, flat and open slicings with the same Λ, and the law's q = k/a² equals Λ/3 only at a moment of rest. Its twist is curvature, not torsion (torsion 2(f − 1) = 0 at f = 1), so it fixes no spin–twist coupling against Einstein–Cartan. No lead. Round 29 (`round29/`): the law doesn't fix the dial's dark-energy slope; every slope it forces fails (√(10/3) at negative energy, √2 worse than Λ by Δχ² = 22); the fitted 0.82 is chosen, not predicted. Settles audit C6, no lead. Round 30 (`round30/`): a lump's own tidal pull at rest from the law's local rule plus the Bianchi identity (matches Einstein's m(r) to 4e-12); 2 functions per point stay free (gravitational waves); closes round 23's gap for matter at rest; no new prediction. Round 31 (`round31/`): the hidden 2-sphere with one unit of flux that rounds 9-10 assumed comes from the law's hidden 3-sphere (Hopf fibration, textbook); flux 2 gives a one-handed doublet with SU(2)×U(1) left, but both signs of weight appear equally so handed zero modes cancel (Witten 1981); keeping one sign still isn't derived. No lead. Round 32 (`round32/`): no reason inside the law to keep one hand. The law's sum is its own mirror; its Dirac spectrum on the hidden 3-sphere is exactly symmetric; other twist members slide it (η(0) = 3(f−1)(3f²−6f+2)/4, a parity-odd number); 4+3 dimensions allow no one-hand rule. Assumption (b) stays. No lead. Round 33 (`round33/`): with round 31's 2-sphere taken as a premise, the weak force's shape follows (one-handed doublets at weight 1, singlets at weight ½, SU(2)×U(1)) but the measured charges don't: the premise ties hypercharge to multiplet size, which can't give Q's 1/6 and L's −½; anomalies can't cancel with one 6D hand; the round 3-sphere gives sin²θ_W = ½, reached only above the Planck energy. No lead. Round 34 (`round34/`): gravitational waves on spacetime glued from flat pieces. The law's loop twist gives Einstein's linearized action at long wavelengths (Roček–Williams 1981), and at real frequency exactly 2 polarizations (+, ×) at light speed. The cone matches the plain lattice wave equation at every wavelength; GW170817 needs pieces under ~9 cm. It fixes how round 30's free data move, not the data. An extra flex mode and the exact cone match are not yet searched in the literature. No new physics. Round 35 (`round35/`): wave energy: gravitational-wave energy on flat pieces; Isaacson; quadrupole formula; Hulse–Taylor 0.9983 ± 0.0016 of prediction; no new physics. Round 36 (`round36/`): the law is the sphere's turn; on a 10-sphere its symmetry is SO(10), one generation of 16 with measured charges, anomalies cancel; sin²θ_W 3/8, needs a middle stage (textbook SO(10): Georgi 1974; Fritzsch–Minkowski 1975). Prior-art audit (`prior-art-audit/`): what in the theory is actually new. The one-law physics core is in print (Nesterov and Sabinin 2000–2004; the 3D law is κ-addition, Bachmann et al. 2020; Ungar for q < 0); round 25's tide is Sussman 2013 and round 26's wave is Abbassi et al. 2013; a short list of prediction candidates in PREDICTION-CANDIDATES.md; 6 checks. 61 + 10 + 10 + 6 + 5 + 7 + 7 + 9 + 9 + 6 + 9 + 7 + 7 + 6 + 6 + 6 + 6 + 5 + 5 + 5 + 5 + 5 + 4 + 6 + 4 + 5 + 4 + 4 + 4 + 4 + 4 + 4 + 4 + 6 checks; not in Lean. | [folder](topics/4__gravity/4_2_5__forces-as-curvature/) |
| ↳ **4.2.5.1-O** | Round 5: the strong force's group built into spacetime from a hidden SU(3) space | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_1__round5/) |
| ↳ **4.2.5.2-S** | Round 6: the field equations from loops | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_2__round6/) |
| ↳ **4.2.5.3-O** | Round 7: can twisting the hidden space make left-handed matter? | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_3__round7/) |
| ↳ **4.2.5.4-S** | Round 8: all of Einstein's equations, and Maxwell's, from varying the loop action | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_4__round8/) |
| ↳ **4.2.5.5-S** | Round 9: the law's own twist acts as flux through a hidden sphere | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_5__round9/) |
| ↳ **4.2.5.6-O** | Round 10: the law's own bookkeeping gives matter charge ½ under the twist | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_6__round10/) |
| ↳ **4.2.5.7-S** | Round 11: spacetime glued from flat pieces (Regge's method) | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_7__round11/) |
| ↳ **4.2.5.8-S** | Round 12: pieces sized by the law, curvature read back by Regge | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_8__round12/) |
| ↳ **4.2.5.9-S** | Round 13: the law grows the corners too | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_9__round13/) |
| ↳ **4.2.5.10-O** | Round 14: real 4D spacetime, with time inside the glued pieces | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_10__round14/) |
| ↳ **4.2.5.11-O** | Round 15: boost loops on the glued slabs, and time as the fused shift | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_11__round15/) |
| ↳ **4.2.5.12-O** | Round 16: does the law's dial q set the fused shift's k? | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_12__round16/) |
| ↳ **4.2.5.13-O** | Round 17: electromagnetism as loops on the law's own 3-sphere | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_13__round17/) |
| ↳ **4.2.5.14-O** | Round 18: are the law's two 3-spheres one? | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_14__round18/) |
| ↳ **4.2.5.15-O** | Round 19: is the law at q = −1 the boosts of special relativity? | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_15__round19/) |
| ↳ **4.2.5.16-O** | Round 20: de Sitter spacetime from the law, with space and time in one law | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_16__round20/) |
| ↳ **4.2.5.17-O** | Round 21: why Lorentzian? | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_17__round21/) |
| ↳ **4.2.5.18-O** | Round 22: light, then matter, in the law's de Sitter spacetime | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_18__round22/) |
| ↳ **4.2.5.19-O** | Round 23: a lump of matter in the law's de Sitter spacetime | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_19__round23/) |
| ↳ **4.2.5.20-O** | Round 24: charge as a source of light on the law's mesh | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_20__round24/) |
| ↳ **4.2.5.21-O** | Round 25: the weak force's twist and gravity's tidal pull, together | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_21__round25/) |
| ↳ **4.2.5.22-O** | Round 26: the moving half of the tide, and gravitational waves on the law's 3-sphere | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_22__round26/) |
| ↳ **4.2.5.23-O** | Round 27: hunting for a gravity prediction from the law | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_23__round27/) |
| ↳ **4.2.5.24-O** | Round 28: does the law force space to be closed, or fix a spin–twist coupling? | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_24__round28/) |
| ↳ **4.2.5.25-O** | Round 29: does the law fix the slope of the dial as rolling dark energy? | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_25__round29/) |
| ↳ **4.2.5.26-O** | Round 30: a lump's own tidal pull, built from the law | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_26__round30/) |
| ↳ **4.2.5.27-O** | Round 31: does the hidden 2-sphere, and its flux, come out of the law's hidden 3-sphere? | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_27__round31/) |
| ↳ **4.2.5.28-O** | Round 32: is there a reason inside the law to keep one hand of matter? | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_28__round32/) |
| ↳ **4.2.5.29-O** | Round 33: taking the hidden 2-sphere as a premise, does the weak force's left-handed pattern follow? | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_29__round33/) |
| ↳ **4.2.5.30-O** | Round 34: gravitational waves on spacetime glued from flat pieces | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_30__round34/) |
| ↳ **4.2.5.31-O** | Round 35: the energy gravitational waves carry, and how it bends spacetime | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_31__round35/) |
| ↳ **4.2.5.32-O** | Round 36: where hypercharge and colour could come from | [folder](topics/4__gravity/4_2_5__forces-as-curvature/4_2_5_32__round36/) |

### 4.3 Newton's G

| Code | Page | Links |
|---|---|---|
| **4.3-O** | Newton's G lead reopened: Sakharov's induced gravity; second-loop ρ doesn't match; second pass (Nov 26) closes it again and fixes two slips. | [folder](topics/4__gravity/4_3__newton-g/) |

### 4.4 The time study

| Code | Page | Links |
|---|---|---|
| **4.4-O** | What time could be, the helix as a direction (Nov 28). One shared time axis survives a passing gravitational wave if each place's winding rate may change in time: a four-leaf pattern of faster and slower winding carries the wave's whole tidal pull, and a rate fixed in time fails. tilt/: the law as one number per place can't tilt the time axis, but as a composition chain of point functions that carry a direction it leaves a turn that is the tilt's twist, and it gives the arrow and the speed limit. twist/: from the rate pattern, the wave's direction and c alone, the twist comes out as exactly i × the rate pattern, with no field equations. shape/: the chain gets the four-leaf shape with one input added, "balanced for every observer" (nothing rides along with the wave), which is what Einstein's vacuum equation says for a wave. Everything so far matches relativity, with no new prediction yet, and the parts marked ours have not been checked against the literature. The quantum follow-up is still running and not in the repo. 8 + 13 + 7 + 7 checks. | [folder](topics/4__gravity/4_4__time-study/) |
| **4.4.1-O** | Where gravity's weakness could come from (Nov 28). G's value in metres and kilograms is a unit choice and can't be derived; what can is how weak gravity is next to matter, α_G = G m_p²/(ħc) = 5.9 × 10⁻³⁹. Two routes reach it and fit together: the strong coupling run down from the Planck mass is a chain of law steps that falls to −1/k at 142 MeV (why α_G is so tiny, known dimensional transmutation), and the helix reading (α_G as the proton helix's turn per Planck tick, squared; G as horizon area per quantum step). Still from outside: the strong coupling at one scale, quark masses, m_p/Λ. 10 checks. | [folder](topics/4__gravity/4_4__time-study/4_4_1__g-weakness/) |
| ↳ **4.4.1.1-O** | Can anything fix the strong coupling at the Planck scale? Asymptotically safe gravity fixes hypercharge but leaves the strong coupling free, because of a sign; gravity turns every coupling's lift into the one-equation exponential. The lead closes in its known form. 6 checks | [folder](topics/4__gravity/4_4__time-study/4_4_1__g-weakness/4_4_1_1__fix-coupling/) |
| ↳ **4.4.1.2-O** | The last door, if the forces meet. With supersymmetric partners the forces meet and a chain runs from gravity's fixed point to gravity's weakness, but every amount of extra matter works with its own gravity strength, so the 0.019 is traded, not predicted. 6 checks | [folder](topics/4__gravity/4_4__time-study/4_4_1__g-weakness/4_4_1_2__forces-meet/) |
| ↳ **4.4.1.3-O** | Can spacetime's dimension near Planck fix the strong coupling? A dimension other than 4 adds a gravity-like term to every force's running; the falling dimension quantum gravity finds has gravity's sign (pins hypercharge, never the strong force), and extra dimensions overshoot by about 47 times; d = 4.021 would work, with no known mechanism. 6 checks | [folder](topics/4__gravity/4_4__time-study/4_4_1__g-weakness/4_4_1_3__dimension/) |
| **4.4.2-O** | One equation for the four jobs of the −1/k point (Nov 28, 2026) | [folder](topics/4__gravity/4_4__time-study/4_4_2__one-equation/) |
| ↳ **4.4.2.1-O** | Does the law force amplitudes to add? (Nov 28, 2026) | [folder](topics/4__gravity/4_4__time-study/4_4_2__one-equation/4_4_2_1__adding/) |
| ↳ **4.4.2.2-S** | Does the law force the Born square, odds = |amplitude|²? (Nov 28, 2026) | [folder](topics/4__gravity/4_4__time-study/4_4_2__one-equation/4_4_2_2__born/) |
| ↳ **4.4.2.3-O** | When do histories stop adding? (Nov 28, 2026) | [folder](topics/4__gravity/4_4__time-study/4_4_2__one-equation/4_4_2_3__decohere/) |
| ↳ **4.4.2.4-O** | Which plug-in values could be derived? (Nov 28, 2026) | [folder](topics/4__gravity/4_4__time-study/4_4_2__one-equation/4_4_2_4__plug-ins/) |
| ↳ **4.4.2.5-O** | More quantum in the one equation: levels, interference, and Hawking heat as entanglement (Nov 28, 2026 | [folder](topics/4__gravity/4_4__time-study/4_4_2__one-equation/4_4_2_5__quantum/) |
| ↳ **4.4.2.6-S** | Can records only form in the arrow's direction? (Nov 28, 2026) | [folder](topics/4__gravity/4_4__time-study/4_4_2__one-equation/4_4_2_6__record-arrow/) |
| ↳ **4.4.2.7-O** | Sharpening the black-hole line test (Nov 28, 2026) | [folder](topics/4__gravity/4_4__time-study/4_4_2__one-equation/4_4_2_7__sharpen/) |
| ↳ **4.4.2.8-S** | Are the sign of k and the sign of E the same fact? (Nov 28, 2026) | [folder](topics/4__gravity/4_4__time-study/4_4_2__one-equation/4_4_2_8__sign/) |
| ↳ **4.4.2.9-O** | The one equation, all seven rounds on one page (Nov 28, 2026) | [folder](topics/4__gravity/4_4__time-study/4_4_2__one-equation/4_4_2_9__summary/) |
| ↳ **4.4.2.10-S** | The CMB test of the law-based dark-energy rolls | [folder](topics/4__gravity/4_4__time-study/4_4_2__one-equation/4_4_2_10__cmb-test/) |
| ↳ **4.4.2.11-O** | Letting the dial roll, from the law itself | [folder](topics/4__gravity/4_4__time-study/4_4_2__one-equation/4_4_2_11__rolling-dial/) |
| ↳ **4.4.2.12-O** | Could clumping matter drive the rolling dial? | [folder](topics/4__gravity/4_4__time-study/4_4_2__one-equation/4_4_2_12__clumpiness/) |
| ↳ **4.4.2.13-S** | A dial that trades energy with dark matter | [folder](topics/4__gravity/4_4__time-study/4_4_2__one-equation/4_4_2_13__coupled-dial/) |
| ↳ **4.4.2.14-O** | Does entropy on the time helix set the dial's slope? | [folder](topics/4__gravity/4_4__time-study/4_4_2__one-equation/4_4_2_14__helix-entropy/) |
| ↳ **4.4.2.15-O** | Chasing the curvature miss | [folder](topics/4__gravity/4_4__time-study/4_4_2__one-equation/4_4_2_15__curvature-miss/) |
| ↳ **4.4.2.16-O** | Curvature, round 2. Which start does the law pick? | [folder](topics/4__gravity/4_4__time-study/4_4_2__one-equation/4_4_2_16__curvature-start/) |
| ↳ **4.4.2.17-S** | Is the law's dial k a curvature? | [folder](topics/4__gravity/4_4__time-study/4_4_2__one-equation/4_4_2_17__k-curvature/) |
| **4.4.3-O** | Can the chain give the four-leaf shape? (Nov 28, 2026) | [folder](topics/4__gravity/4_4__time-study/4_4_3__shape/) |
| **4.4.4-O** | Can the law tilt the time axis? Time as a composition chain, and where its arrow comes from (Nov 28, 2 | [folder](topics/4__gravity/4_4__time-study/4_4_4__tilt/) |
| **4.4.5-O** | Does the chain make the wave's tilt by itself? (Nov 28, 2026) | [folder](topics/4__gravity/4_4__time-study/4_4_5__twist/) |
| **4.4.6-O** | Lit check of the time study (Nov 28): each claim's verdict, its top source and what stays Brennan's; a short check, not a full survey. Verdicts are in [the running tally](docs/KNOWN-VS-NEW.md). | [folder](topics/4__gravity/4_4__time-study/4_4_6__lit-check/) |
| **4.4.7-S** | Time study: does the chain's entropy supply Jacobson's inputs to Einstein's equation? Partly: temperature, the heat law and entropy that adds patch by patch (each known physics read through the chain), but not the constant that sets G. 8 checks | [folder](topics/4__gravity/4_4__time-study/4_4_7__einstein/) |
| **4.4.8-X** | Time study: does anything in the theory force the number of states per step? No: three structures allow any count, one allows none, and the two that give a number disagree (i gives 4, the d-flip gives 2). 6 checks | [folder](topics/4__gravity/4_4__time-study/4_4_8__fix-count/) |
| **4.4.9-X** | Time study: can the law's dials fix the entropy per area, and so G? No: every dial is a pure number and the entropy per area needs a length; a step-size dial fixes G only by being set to match it. 8 checks | [folder](topics/4__gravity/4_4__time-study/4_4_9__g-dial/) |
| **4.4.10-S** | Time study: where the state-count lines fall for spinning black holes: ω = n·T·ln D + m·Ω_H; spin pushes them up and squeezes them together. 5 checks | [folder](topics/4__gravity/4_4__time-study/4_4_10__kerr-lines/) |
| **4.4.11-O** | Time study, the chain's line ladders against real LIGO–Virgo ringdowns. The data allow 2, 3, 4 and 6 states per step but can't pick one, and don't prefer area steps over plain general relativity: consistent, not confirmed. 5 checks | [folder](topics/4__gravity/4_4__time-study/4_4_11__ligo-check/) |
| **4.4.12-X** | Time study: does keeping probability at 1 supply "balanced for every observer"? No: light can ride along with a gravitational wave at probability exactly 1; only "nothing is here" (Einstein's vacuum) removes the riding-along pieces. 5 checks Also at 3.3. | [folder](topics/4__gravity/4_4__time-study/4_4_12__probability/) |
| **4.4.13-S** | Time study: does the same chain give quantum phase? Yes: with i in each step the chain turns like e^(−iEt), and the rate pattern that gives the wave's twist also shifts the phase, so one chain carries both. 6 checks Also at 3.1. | [folder](topics/4__gravity/4_4__time-study/4_4_13__quantum/) |
| **4.4.14-X** | Time study: does the law fix how many states each step holds? No, and a fixed count still wouldn't predict G; but the count would show up as evenly spaced lines in how black holes ring, with no step length needed. 7 checks | [folder](topics/4__gravity/4_4__time-study/4_4_14__states/) |
| **4.4.15-O** | Time study, do the gauge edge pieces at a horizon change the count of 2? Not the winding count, but maybe the step: if they ride on every step the area step grows from 2.77 to 5.55 (or 7.17). 6 checks | [folder](topics/4__gravity/4_4__time-study/4_4_15__edge-pieces/) |
| **4.4.16-S** | Time study: does the law force 2 states per step? Mostly: it allows only 2 or 1, and 1 gives no area steps; what stays assumed is that horizon steps wind. 6 checks | [folder](topics/4__gravity/4_4__time-study/4_4_16__forced-two/) |
| **4.4.17-S** | Time study: four or two? Two, once states are counted rather than phases: ψ, iψ, −ψ and −iψ are one state, and every structure from the time helix gives 2. 6 checks | [folder](topics/4__gravity/4_4__time-study/4_4_17__four-or-two/) |
| **4.4.18-S** | Time study: does the helix's winding force horizon steps to twist? Yes, for gauge-free fields (light's and the wave's own): a step that winds always twists, giving 2 states and an area step of 4 ln 2. 6 checks | [folder](topics/4__gravity/4_4__time-study/4_4_18__winding-twist/) |
| **4.4.19-O** | Time study, an open hypothesis: is the universe an append-only log? The law's steps lose nothing (a chain written forward undoes exactly; a snapshot keeps the state but drops the path), one carrier never scatters (a bound), many carriers scatter while the exact record stays whole, so entropy is the scattering; reading back needs the whole index (each digit of the steps buys about ten times more time), and a view is the index for a slice. The steps carry no arrow: the clumped start is still an input. Round 2: many event streams; a chaotic one (the cat map, a law element on matrices) costs its Kolmogorov–Sinai entropy, 1.39 digits per step, to replay, and its snapshot is as big as the replay; depth as the arrow swaps a clumped start for a simple one but still grows both ways. 15 checks Also at 1.8, 7.5. | [folder](topics/4__gravity/4_4__time-study/4_4_19__append-only-log/) |
| **4.4.20-O** | Time study: does the time helix have to grow one way, and is light speed how long it takes to write the log? The law doesn't force an arrow (undoing is a symmetry of the law). In the polar view about the wall a law step is a turn (arg m) plus a climb (ln\|m\|), so the helix is the law's own picture; turning can never carry an arrow, the climb can in exactly two ways, and choosing one is a single extra bit the law doesn't supply (not the wall, not the sign of k, not the cone). Given the bit, the reversible part is exactly the turning. On light: the law fixes that c can't be passed and is the same for every observer, not its value; a log that writes itself by the law and its undo is the wave equation, so its light runs at the write speed, but the cone opens both ways and the grid picks a frame. 12 checks; Dec 1: no arrow from the law alone and the self-writing log proved in Lean (claims C27, C28) | [folder](topics/4__gravity/4_4__time-study/4_4_20__grown-helix/) |
| **4.4.21-O** | Time study, arrow round 2: can the law give the log's written edge a direction with every write undoable and nothing erased? Yes, if the write looks back unevenly: next = last ∘ the one three back undoes exactly, yet its record shows which way it was written (forward it settles on one growth, the supergolden ratio; backward it never settles; no relabelling matches the two). Even memory (Fibonacci, the wave log) leaves no trace; 144 of 162 invertible three-entry rules are uneven. The arrow is in shape, not entropy rate; why nature's rule would be uneven is open. The wall picks a side only by erasing (kept as a bound); a running dial adds nothing new. Causal set study: growth without a universal now by label invariance; a scalar law field on a causal set is independent of birth order, a matrix one isn't; memory written by links (parents ∘ great-grandparents) stays label invariant, and on a branching causal set any memory shows its direction (the even/uneven difference is a chain effect). 13 checks; Dec 1: every write reads back, and the mirror test holds exactly for palindromic rules over all integers, proved in Lean (claim C29) | [folder](topics/4__gravity/4_4__time-study/4_4_21__written-edge/) |
| **4.4.22-O** | Time study, the written dial: can k change as the log is written, so one rule holds both geometry and dynamics? Yes, with nothing added: write the 4.4.20 log on whole maps y = mx + b and read each entry's dial off it, k = (m − 1)/b. Every write undoes, a composite's dial is the content-weighted mean of the dials, a cell is flat exactly when its climb is undone, curvature moves as two pulses at the write speed, and one dial in gives the plain law and the wave log back. The catch, kept as a bound: slopes multiply under any composition, so the climb runs by itself and drags the dial; the dial never steers the climb (no general-relativity-style push back from a one-number dial). No arrow: reversing time comes paired with a left-right mirror. Next: the direction dial, where only the determinant is forced to run alone. 9 checks; D1, D3, D5, D9 proved in Lean (claim C30) | [folder](topics/4__gravity/4_4__time-study/4_4_22__written-dial/) |
| **4.4.23-O** | Time study, the two-way dial: does a dial that pushes back on the climb give time a direction, as general relativity's two-way coupling might? No, and general relativity agrees: Einstein's equations are time-symmetric and its arrow comes from a smooth start (Past Hypothesis, Penrose's Weyl curvature hypothesis) plus gravitational clumping. The law gets push-back by carrying values (not slopes) between dials and writing value and dial by the law with their roles swapped (1 + k·a reads either way). The rule undoes exactly, gives the plain law on a uniform dial, and is its own time reverse with nothing undone or mirrored. Started smooth it does not clump: at first order value and dial are two free waves. Also corrects 4.4.22: on maps of the plane the whole matrix slope runs alone, not only its determinant. 11 checks; T1, T4 to T7 proved in Lean (claim C35) | [folder](topics/4__gravity/4_4__time-study/4_4_23__two-way-dial/) |

### 4.5 Quantum-gravity bridges

| Code | Page | Links |
|---|---|---|
| **4.5.1-O** | All the quantum–gravity bridges as one study, ours included. Every quantum–gravity bridge sits on one of two legs, entropy (an additive entropy equals area/4Għ) or phase (a phase equals action/ħ), and the legs meet at i (a boost is a rotation in imaginary time); where a bridge has a dial the standard result sits at its additive point, which is our k = 0 (Dong's Rényi branes are tensionless only at n = 1 = 1 − k); the shape is mostly known, the join to the law's k is ours; one lead: non-additive horizon entropies (Tsallis–Cirto, Barrow) can't be the entropy of linearly mixing quantum states, so in gravity they must be a tensioned surface; three candidate bridges offered and since run (Nov 28): C2 passed (Kerr's temperature and S = A/4 from the shifted source), C1 is narrower than hoped, C3 is known physics in the law's coordinates; follow-ups c2-one-body/, c2-two-body/, helix-from-law/ and winding-slowdown/ end with the clock slowdown and the helix as the real and imaginary parts of one composition, (1 + iv)², on the law's existing d dial; TALLY.md says what is derived and what is assumed. 8 checks, plus 39 in the five follow-up folders. | [folder](topics/4__gravity/4_5_1__bridges-study/) |
| ↳ **4.5.1.1-O** | C2 follow-up: does the river's two-body rule rebuild Kerr? (Nov 28, 2026) | [folder](topics/4__gravity/4_5_1__bridges-study/4_5_1_1__c2-two-body/) |
| ↳ **4.5.1.2-O** | Bridges study, candidates C1 to C3 (Nov 28, 2026) | [folder](topics/4__gravity/4_5_1__bridges-study/4_5_1_2__candidates/) |
| ↳ **4.5.1.3-O** | Deriving the Kerr helix from the law (on the d dial) | [folder](topics/4__gravity/4_5_1__bridges-study/4_5_1_3__helix-from-law/) |
| ↳ **4.5.1.4-S** | One spinning body: do the river's rules give the moved mass and the helix? | [folder](topics/4__gravity/4_5_1__bridges-study/4_5_1_4__c2-one-body/) |
| ↳ **4.5.1.5-S** | Phase winding at E/ħ and gravity's clock slowdown | [folder](topics/4__gravity/4_5_1__bridges-study/4_5_1_5__winding-slowdown/) |
| **4.5.2-O** | Physics bridges: where the law meets SO(10), heterotic strings, M-theory (Englert 1982), Einstein–Cartan (Cartan–Schouten 1926), loop quantum gravity and spin foams, Kaluza–Klein, Page–Wootters and Pin±; four are the same mathematics, the rest arithmetic or resemblance. Not a lead; 9 checks. | [folder](topics/4__gravity/4_5_2__physics-bridges/) |
| **4.5.3-S** | String theory: what it rests on, G as (coupling)² × length^(D−2), T-duality as the k = 1 inverse | [folder](topics/4__gravity/4_5_3__string-theory/) |
| **4.5.4-O** | The holographic entropy cone as the cube corner sum at k = −1 (physics published; cube reading ours; third pass: softened min cuts keep monogamy, proved; AdS3 gluing proved by shadows; 19 Lean theorems) Also at 2.1. | [folder](topics/4__gravity/4_5_4__holographic-entropy-cube/) |
| **4.5.5-O** | Penrose's spin networks, from angles to distances: Penrose's chance of moving one spin-½ unit is exactly (1 + cos θ)/2 for the triangle with sides a, b + ½, c + ½ at every spin (lengths = half the lift 2j + 1 at k = 2, the same j + ½ as Ponzano–Regge's tetrahedron); rotations are the law at dial 2i and boosts at dial 2, so Lorentz is one complex dial, and only 3 + 1 among all signatures is one complex dial (centroid test); no length unit comes out (the wall at k = 2 is spin −½). 13 checks, 6 figures, 6 Lean theorems. Also at 3.3. | [folder](topics/4__gravity/4_5_5__spin-networks/) |
| **4.5.5.1-O** | Why only one complex dial? A single complex dial is exactly one time and three space directions, and three requirements give it: one law per axis (the motions keeping a direction commute, so space has at most 3 directions: SO(d − 1) commutes only for d ≤ 3), one wall (no zero divisors; one time direction, so past and future stay apart; a split dial is two plain laws, Lean), and a turn about the axis (spin ½, quantum's i). Only the complex numbers pass; each requirement is a position, not derived from the law. 12 checks, 5 figures, 6 Lean theorems. | [folder](topics/4__gravity/4_5_5__spin-networks/4_5_5_1__one-dial/) |

### 4.6 Exotic spacetimes

| Code | Page | Links |
|---|---|---|
| **4.6.1-O** | Warp bubbles, wormholes and artificial gravity through the circle operation. No route; one wormhole reading. | [folder](topics/4__gravity/4_6_1__warp-bubble/) · `Topics/Lean_4_6_1__WarpWormhole` |
| **4.6.2-O** | Is space a Klein bottle? Space probably isn't a Klein bottle (the weak force's handedness rules it out); left-right-keeping twists (half-turn space) are still open; copies 27.3–33.3 Gpc away are testable; spinors pick up ±1 or ±i. Not a lead; 8 checks. | [folder](topics/4__gravity/4_6_2__klein-universe/) |

## 5 Fields, matter, heat, flow

Folder: [topics/5__fields/](topics/5__fields/).

### 5.1 Forces and their reach

| Code | Page | Links |
|---|---|---|
| **5.1.1-S** | Electromagnetism through the circle operation: light sets the dial d = −1/c² | [folder](topics/5__fields/5_1_1__electromagnetism/) · [page](topics/5__fields/5_1_1__electromagnetism/index.html) |
| **5.1.2-O** | Force reach: two dials, carrier mass m² = Δ/4 (minus the curvature reading) and open directions (dimension dial D = 1 = flux tube), linked by a keep/end switch. | [folder](topics/5__fields/5_1_2__force-reach/) |
| ↳ **5.1.2.1-S** | Flux-tube dial: a field exponent that makes a flux tube, threshold s = D/(D − 1) (3/2 in three dimensions), reached by Pagels–Tomboulis 1978's power δ = 1/4 via s = (2 + 4δ)/(1 + 4δ); known, not a lead. | [folder](topics/5__fields/5_1_2__force-reach/5_1_2_1__flux-tube-dial/) · `Topics/Lean_5_1_2_1__FluxTubeDial` |
| ↳ **5.1.2.2-O** | Does the theory predict a force we don't know about? | [folder](topics/5__fields/5_1_2__force-reach/5_1_2_2__new-force/) |

### 5.2 Heat and statistical models

| Code | Page | Links |
|---|---|---|
| **5.2.1-S** | Thermodynamics | [folder](topics/5__fields/5_2_1__thermodynamics/) · [page](topics/5__fields/5_2_1__thermodynamics/index.html) |
| **5.2.2-O** | Carnot cascade and the finite-time efficiencies (reopen S1): only Curzon–Ahlborn is a knob image of Carnot (τ → τ^λ at λ = ½); the other bounds are plane laws, the low-dissipation family is one parabola on the dial, and cascading pulls every max-power rule back to Curzon–Ahlborn. Not much further as a lead. 22 checks. Fig 5 (jet view): every heat-type bound has the same velocity layer tanh(β/2), with the dissipation ratio only in the scale layer, and no turn; 4 more checks (jet_checks.py). | [folder](topics/5__fields/5_2_2__carnot-cascade/) |
| **5.2.3-S** | Lee–Yang zeros (cluster test, fill-then-spill) | [folder](topics/5__fields/5_2_3__lee-yang/) · [page](topics/5__fields/5_2_3__lee-yang/page/index.html) |
| **5.2.4-S** | Point processes on the dial (fermions, Poisson, bosons as k = −1, 0, 1) | [folder](topics/5__fields/5_2_4__dial-point-processes/) · page source `index.html` in the folder |
| **5.2.5-S** | Diamond hierarchical lattice on the landscape (Potts model, Julia sets) | [folder](topics/5__fields/5_2_5__diamond-lattice/) · page source `index.html` in the folder |
| **5.2.6-S** | SSH chain checks | [folder](topics/5__fields/5_2_6__ssh-chain/) |

### 5.3 Fluids and vortices

| Code | Page | Links |
|---|---|---|
| **5.3.1-S** | Spacetime as a turbulent fluid the law works on, three rounds. On a flow, the law with the dial as a field gives a sonic horizon at −1/k and the Hawking rate (Unruh 1981, Visser 1998); in the law's own log coordinate the turbulent background's cross term vanishes; the log move is the Cole–Hopf trick for Burgers flow, swirl is its wall, and at the imaginary dial it gives quantised vortices whose tangles, blurred, flow like an ordinary fluid for about one turn (known quantum turbulence). All known; the one-dial reading is ours. No lead. | [folder](topics/5__fields/5_3_1__fluid-substrate/) · [page](topics/5__fields/5_3_1__fluid-substrate/README.md) |
| **5.3.2-S** | Fluid lens: a tool that treats a setting as a fluid, runs ordinary math there and translates back, in four layers with the same three steps (into, run, out_of). Things that compose by the law average from two numbers; swirl-free flows go through the Cole–Hopf move (a shock by plain heat flow, 7×10⁻⁸); swirl rides on a crowd of 2π vortices (0.8% off a Lamb–Oseen vortex with 1,600), but moving them is not linear; a churning dial settles to one smooth dial like 1/√L unless it churns at every scale or local walls open. Known mathematics packaged as a tool. 7 light checks in CI Also at 9 (a tool). | [folder](topics/5__fields/5_3_2__fluid-lens/) · [write-up](topics/5__fields/5_3_2__fluid-lens/README.md) |

### 5.4 Waves, PDEs and solitons

| Code | Page | Links |
|---|---|---|
| **5.4.1-S** | Solitons on the rungs | [folder](topics/5__fields/5_4_1__solitons-rungs/) · [page](topics/5__fields/5_4_1__solitons-rungs/page/index.html) |
| **5.4.2-S** | Common PDEs | [folder](topics/5__fields/5_4_2__common-pdes/) · [write-up](topics/5__fields/5_4_2__common-pdes/README.md) |

### 5.5 Against the data

| Code | Page | Links |
|---|---|---|
| **5.5.1-S** | Physical laws | [folder](topics/5__fields/5_5_1__physical-laws/) · [write-up](topics/5__fields/5_5_1__physical-laws/README.md) |
| **5.5.2-S** | The dial's potential: a scored search of 71 guesses (Higgs-like dial, rolling dark-energy dial) | [folder](topics/5__fields/5_5_2__dial-potential/) · [page](topics/5__fields/5_5_2__dial-potential/index.html) |
| **5.5.3-S** | Dark sector | [folder](topics/5__fields/5_5_3__dark-sector/) · [page](topics/5__fields/5_5_3__dark-sector/index.html) |
| **5.5.4-S** | Data that doesn't fit | [folder](topics/5__fields/5_5_4__data-that-doesnt-fit/) |

## 6 Big open problems

Folder: [topics/6__big-problems/](topics/6__big-problems/).

### 6.1 Riemann hypothesis

| Code | Page | Links |
|---|---|---|
| **6.1.1-O** | The Riemann hypothesis through the theory: our Lee–Yang step identity is Laguerre's operator, our p = 4 trick is one step of the de Bruijn–Newman heat flow, and the k dial on the prime cube is the primon gas fugacity; all keep zeros real in one direction only. Proved: running the step identity upward from Riemann's Ξ throws every zero off the line. Not a lead. | [folder](topics/6__big-problems/6_1_1__riemann/) |
| ↳ **6.1.1.1-O** | An elliptic object for zeta? Through the Cayley map z = 1 − 1/ρ, Riemann's zeros are dial points on the line d = 1; Li's criterion says each one is elliptic, with the same Chebyshev traces as Weil's bound for curves. Not a lead. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_1__elliptic-object/) |
| ↳ **6.1.1.2-X** | Riemann round 3: in fused coordinates the backward heat flow is reversible, but RH needs a sign (pairs cross the wall at t ≈ −0.00094 in the first 5,000 zeros, −0.00071 at Lehmer's pair); the Kerr turn swaps rewind and forward flow (known); a chain of tunnelling barriers is the Euler product (Bohr–Jessen); the Lee–Yang far zone and the Liebig knob don't reach it. No lead. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_2__round3/) · `Topics/Lean_6_1_1_2__RiemannRound3` |
| ↳ **6.1.1.3-X** | Riemann round 4: what has to stay positive along the rewind is the local fused discriminant at each extremum (Laguerre's expression of the nearest pair); its exact rate is 8 + D·(log H″)″, which leans on the next rung of the Laguerre ladder; the barrier chain under our dials and the hypernatural log (at an extremum the height drops out) don't tame it. No lead. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_3__round4/) · `Topics/Lean_6_1_1_3__RiemannRound4` |
| ↳ **6.1.1.4-X** | Riemann round 5: the untried dial pairs. Homothety and order re-express RH as growth bounds of a known kind (generalized Mertens); the order dial is the homothety dial summed; the height dial and light move the zeros of ζ out of view; flux tubes restate the zero count; the roundness detector is Laguerre's inequality, local only. No lead. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_4__round5/) · `Topics/Lean_6_1_1_4__RiemannRound5` |
| ↳ **6.1.1.5-X** | Riemann round 6: every pair of the dials, face power included (22 new pairs, 6 reused). No pair puts zeros on a line that wasn't already there; face power's zeros sit on Re s = 1/2 only where the shape is exactly round. Not a lead. 24 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_5__round6/) · `Topics/Lean_6_1_1_5__RiemannRound6` |
| ↳ **6.1.1.6-X** | Riemann, round 7: the quantum toolkit, solved shapes, and the hypothesis restated for sixteen fields. The prime gas, Hilbert–Pólya, random matrices and the trace formula each restate known mathematics; the curvature dial d is the local hypothesis, and ζ's local factor has d = 0, so for ζ it is purely global. Not a lead. 46 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_6__round7/) · `Topics/Lean_6_1_1_6__RiemannRound7` |
| ↳ **6.1.1.7-X** | Riemann, round 8: the two open ideas, holes and twists, and re-centring the blow-up. The q-deformed prime gas's zeros start as ζ's a-points (known theory); the rewind is a Calogero–Moser flow (in print); a twist takes a flat torus's spectral zeros off the line and flips every other rung on hyperbolic surfaces (standard double-cover factorisation); −χ caps the zeros that leave the line on a surface, and ζ has no χ. Not a lead. 33 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_7__round8/) · `Topics/Lean_6_1_1_7__RiemannRound8` |
| ↳ **6.1.1.8-O** | Riemann, round 9: the Hilbert–Pólya string probe. Candidate strings scored on the first 500 zeros and tested on the next 5,000; the best is the known one (smooth count plus one orbit per prime power, Bose, minus sign, no time reversal), placing every unseen zero in its own slot. New only as measured tolerances (orbit lengths log p to about 3 parts in 10⁵; free weights fitted back to p^(−m/2)/m). Not a lead. 34 checks; companion on Gram's law. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_8__round9/) · `Topics/Lean_6_1_1_8__RiemannRound9` |
| ↳ **6.1.1.9-O** | Gram's law and prime drift on the torus and the Klein bottle. Gram's law doesn't see zeros leave the line: Klein 46% of Gram intervals with one zero, torus 56%, odd half 74% with every zero off the line; the mean Gram value is exactly 8, 3, 5, so the twist only shifts Gram values by ∓1. The lattice count can't drift (Klein = torus/2 ∓ 0 or 1); the prime count drifts like X^1.286 (Davenport–Heilbronn, rebuilt from the zeros). Extra zeros sit in a far-left band of density log 2/π. Not a lead; a negative result. 18 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_9__klein-gram/) |
| ↳ **6.1.1.10-O** | Riemann, the known tools applied. All five known pieces from the recent rounds apply to the zeros: Newman's Λ and the heat-flow rewind (each close pair gives a lower bound; the closest pair in 5,500 zeros gives Λ ≥ −0.00094), the k dial on the Euler product, the Liouville layer, real-rooted parents (none can be easier than Φ) and the phase-border picture. The rewind is worth keeping as a measuring tool; none reaches RH, which needs the upper side. 13 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_10__known-tools/) |
| ↳ **6.1.1.11-X** | Riemann, a real physical model for the zeros under heat flow. The exact model isn't beads, it's shock waves: ζ's zeros under heat flow are the poles of a Burgers gas flow (Cole–Hopf), and a pair of zeros landing on the line is a front steepening into a shock. Beads match only on the wire (1/distance push: charged rods in oil, superconductor vortices); off the wire no energy-based force can match, since ζ's rule is the charge push mirrored in the wire. The threshold is a Hill radius, and half the zeros sit inside it. A picture, not a route to Λ = 0: all zeros on the line is the gas's unphysical sector. The Cole–Hopf link and pole dynamics are classical. 13 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_11__physical-model/) |
| ↳ **6.1.1.12-X** | Riemann, potential energy of the zeros under heat flow: an energy reading of the de Bruijn–Newman flow. For zeros on the line the flow is gradient descent of the log (Coulomb-gas) energy, which falls forever toward a crystal; t = 0 is partway down, an off-line zero has lower energy, and Λ shows up as the last energy spike, not a minimum. Not a lead toward a proof. 12 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_12__potential/) |
| ↳ **6.1.1.13-X** | Riemann, blow-up, outside pressure and a twisted heat time mapped onto the zeros' backward flow. Rewinding is a finite-time collapse with gap² = 8 × time left (two Keller–Segel particles, a per-pair threshold); a pressure that freezes the zeros is their own velocity, not a new dial; twisting heat time knocks every zero off the line. All three break at the same place: none says where t = 0 sits relative to Λ. Not a lead; the collapse law sharpens the rewind. 13 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_13__pressure-blowup-twist/) |
| ↳ **6.1.1.14-O** | Riemann, round 10: the repo's prime results against the zeros, the prime lifecycle, and hyper integrals. Every untried prime result either restates the sieve or reaches the zeros by a known road (Montgomery, Rubinstein–Sarnak, Cramér); the six lifecycle stages match the literature; rung-2 hyper integral = Volterra's product integral, on primes ∏(1 + k p⁻ˢ); against the jet-river layers only the trace layer survives the integral limit, while every layer survives on primes. Not a lead. 28 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_14__round10/) · `Topics/Lean_6_1_1_14__RiemannRound10` |
| ↳ **6.1.1.15-X** | Riemann, spin–orbit resonance applied: fits the zeros under heat flow except at t = 0 (which is RH): they pull on each other, a slow drift captures off-line pairs, and pairs sort into two families, but only for t > 0. Breaks for primes: nothing couples them, and each prime's lean toward 180° at the zeros fades with height. Not a lead. With the squeeze computation and a note on Λ (LAMBDA.md). 16 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_15__spin-orbit/) |
| ↳ **6.1.1.16-O** | Riemann, fixing Knauf's chain so it passes Lee–Yang. One extra compass spin makes the chain flip-symmetric and ferromagnetic with the same partition function; it passes the circle test only on the cold side (past β = 3/2 at n = 21), not at the edge where RH lives. 19 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_16__chain-fix/) |
| ↳ **6.1.1.17-O** | Riemann, cusp size. With the cusp tail fitted out, chains of length 17–33 recover ζ(β−1)/ζ(β) on Re β = 3/2 to 0.08% median; the cusp size A(β) is not zero at the zeros and matches no ζ formula yet. 6 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_17__cusp-size/) |
| ↳ **6.1.1.18-O** | Riemann, cusp tail. Most of a Knauf chain's zero wobble is its cusp (the edge states near 1/n from the Farey map's neutral point): at each zero ρ the chain's error behaves like A·n^(1−ρ), like the tail of a partial ζ sum. Fitting that shape out leaves zeros about 0.0005 off the line at lengths 29 to 33, 2 to 3 times better than blind averaging; wrong shapes do 1.4 to 20 times worse. Corrects length-smoothing's swing law (the turn is about −γ/n per length). Worth following; not a route to a proof as it stands. 13 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_18__cusp-tail/) |
| ↳ **6.1.1.19-O** | Riemann, the Dial-Wick turn. Turning the d dial to −d is a Wick turn (tan addition ↔ tanh addition); on ζ's zeros it is a quarter turn of the plane that makes the shock picture physical (forward heat, viscosity +1, no poles on the real line at any heat time). There RH says all the shock field's poles sit on the centreline: Newman's 1976 Lee–Yang form of RH, still open. Being physical follows from Φ > 0 whether RH holds or not, so it carries nothing back. Not a lead; rewinding = antiferromagnetic coupling, and Λ = how much of it ζ's spin can take. 15 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_19__dial-wick/) |
| ↳ **6.1.1.20-O** | Riemann, the k dial on the cusp. With the chain step a + b replaced by our law a + b + kab, the chain's sums are exactly the q-integers [m]_q with q = 1 + k, so the chain sum Σ φ(m)[m]_q^(−β) converges for every Re β > 0, with no cusp. Dialling back to k = 0 is a smooth Bose-weighted cutoff whose miss shrinks only like k (about 1% at k = 0.0002), slower than the cusp fit. 9 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_20__k-dial-cusp/) |
| ↳ **6.1.1.21-O** | Riemann, Knauf's temperature as a field via the roundness dial p. Temperature is p read on the height ruler; a Wick turn of p turns it into a field, and RH becomes a statement about zeros in that field. Nothing proves RH. 16 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_21__knauf-field/) |
| ↳ **6.1.1.22-O** | Riemann, length smoothing of Knauf chains. A single chain's zeros miss ζ's by about ±0.02 and swing to both sides of the line from length to length; averaging over 7 to 9 neighbouring lengths cuts the miss about 4×, sideways and in height (n ≤ 24). Too-wide windows drag zeros off again. Out to length 33 (8.6 billion states), a window of half the chain length keeps the wobble under 0.002, and each zero's error turns by about 0.05 × height per length. 13 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_22__length-smoothing/) |
| ↳ **6.1.1.23-O** | Riemann, the pendulum swap on the chain's spins. The hot–cold swap done on spins is Kramers–Wannier duality; in the dual frame 81% of the chain's energy lands in the half that rewinds safely, the most any flip of spins gives, but that half still pushes a few zeros off the line at n = 10 and 12, and the last 19% can't move because the links form triangles. The ½-as-an-area reading (ζ(0), the zero-point energy) runs up ζ(s − 1)'s critical line but does not pin zeros. 26 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_23__pendulum-swap/) |
| ↳ **6.1.1.24-O** | Riemann, ζ as a pendulum and the swing dial. Riemann's height variable is the log of a pendulum's period ratio and the functional equation is the swap of its two periods; fixing one swing gives Epstein's lattice zeta, and zeros stay on the line only at the swings with an Euler product. Nothing proves RH. 13 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_24__pendulum-zeta/) |
| ↳ **6.1.1.25-O** | Riemann, the rewind dial from the magnetic circle back to temperature. On the fixed chain at β = 3/2, turning the odd half of the energy keeps every zero on the line; turning the even half pushes zeros off at once, so the chain's RH question sits in the even half. 15 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_25__rewind-dial/) |
| ↳ **6.1.1.26-O** | Riemann, building ζ's spin from simple Lee–Yang spins with ferromagnetic links. Lee–Yang needs four things together: symmetric spins, ferromagnetic links, a linear field, and a system that exists. Independent simple spins have all four but can't make ζ (they force a 3x rule ζ breaks at its first zero); ζ's own spin Φ has 1, 3 and 4 (2 is RH); a symmetric primon gas has 1, 2 and 3 exactly, and RH ⇔ it is Lee–Yang at σ = ½, but it only exists for σ > 1; Knauf's spin chain has 1, 2 and 4. Worth following: it names one exact target (finite ferromagnetic systems whose limit carries the gas to σ = ½), which nobody has built. 9 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_26__spin-build/) |
| ↳ **6.1.1.27-O** | Riemann, the temperature mirror. The chain's safe-half rewind already splits as an exact mirror pair, F(z) = G(z) + G(−z), so a mirror was never the missing piece; what pins zeros is the mirror plus one-sidedness of G (Hermite–Biehler). G stays one-sided at every angle in the spin frame (n = 8 to 14) but breaks 1–3° in the dual frame, a few degrees before zeros leave, so no mirror closes that gap. At the far end the full chain's copies of ζ's zeros sit 0.005–0.03 right of the line. 17 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_27__temperature-mirror/) |
| ↳ **6.1.1.28-S** | Riemann: one hypothesis for the Lee–Yang p-ball rule and RH, and the real-rooted parent hunt. The unified statement is Newman's rewind constant Λ ≤ 0 (known); p-ball kernels sit below 0 where the rule holds, Riemann's Φ in [0, 0.2]; no real-rooted parent of Φ found among heat, factor, bath, three-level, antiderivative and multiplier parents. Not a lead. 18 checks. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_28__unified-hypothesis/) · `Topics/Lean_6_1_1_28__RiemannUnified` |
| ↳ **6.1.1.29-O** | Riemann, the chain's own operator. Written as an operator, the law's chain step is Mayer's Gauss-map transfer operator (1991); a 40×40 truncation's determinant vanishes at the first four zeros (the first to 15 digits), but the zeros enter as cusp resonances, so nothing pins them to the line. Kept as a waypoint showing where the law led. Not a lead. | [folder](topics/6__big-problems/6_1_1__riemann/6_1_1_29__chain-operator/) |
| **6.1.2-O** | Riemann-neighbours: RH's neighbours on the dial map (Ihara, Weil, Selberg, Lee–Yang, Davenport–Heilbronn, Bost–Connes); the proved ones are all an operator determinant plus positivity on the elliptic side; Mathlib hooks listed; no new dial (Lee–Yang coupling = k on each edge, Bartholdi t = d). Not a lead. 29 checks; dial map section 8. | [folder](topics/6__big-problems/6_1_2__riemann-neighbours/) · `Topics/Lean_6_1_2__RiemannNeighbours` |

### 6.2 Navier-Stokes

| Code | Page | Links |
|---|---|---|
| **6.2.1-S** | Navier–Stokes | [folder](topics/6__big-problems/6_2_1__navier-stokes/) · [write-up](topics/6__big-problems/6_2_1__navier-stokes/README.md) |
| **6.2.2-S** | Navier–Stokes at each rung | [folder](topics/6__big-problems/6_2_2__ns-rungs/) · [page](topics/6__big-problems/6_2_2__ns-rungs/page/index.html) |
| **6.2.3-S** | Navier–Stokes across dimensions | [folder](topics/6__big-problems/6_2_3__ns-continuum/) · [page](topics/6__big-problems/6_2_3__ns-continuum/page/index.html) |
| **6.2.4-O** | Navier–Stokes as two (and three) crossing flat flows. Every 3D flow in the periodic box is exactly two flat flows on crossing planes plus a plain 2D flow; all vortex stretching is one crossing term on the line where the planes meet. Ours: k on the crossing keeps energy exact (spin never grows at k = 0); runs from two crossing 2D flows grow total spin 1.2–1.9×; the quarter-turn twist (the tetracosm) is exactly the two-plane picture but trims growth by only 3%; the Klein pair's stretching all comes from the bend. Worth following as a lens, not a route to a proof as it stands. Section 8: three perpendicular planes is the cleaner exact split (no plane singled out; a plane never stretches its own spin, so all stretching sits on the three crossing lines), but it tames nothing: three planes crossing grow more than two. Section 9 (round 3): is there a limit on how fast two planes feed each other's spin? No: the flow that grows total spin fastest at an instant is itself a two-plane flow (two colliding vortex rings, no spin along their shared axis; two planes on the box diagonal reach its growth within 0.2%), so this route to a proof is closed; what matters is whether a flow stays two-plane (the tilt onto the shared line). Not a lead. Section 10 (round 4): is the 3D flow a limited view of a 4D one? No: in 4D the worst case is worse and keeps rising as the grid refines, and hidden 4th-direction motion only moves growth out of sight, so no limit comes from a 4th direction. Not a lead. Section 11 (round 5): a blow-up hunt with a dial from pressureless dust (gravity's collapse model) to real flow. With no push-back the grids close in on the exact fold time; as push-back rises the closing-in fades, and at real flow (Taylor–Green and a bent tube pair) it is gone. That matches the known picture, so it is not a counterexample and not a lead. Section 12 (round 6): with a wall, in the one setup where Euler blow-up is proved (a cylinder, Luo and Hou's start), the same tests find it clearly: finer grids close in, the singular strip shrinks like a power of the time left, and the fit lands near the known time; every push-back setting still blows up, push-back only delays it. A lead about where to look (a wall to pile up against), not a counterexample. Section 13 (round 7): a sticky wall with viscosity stops the blow-up (peak spin grows only 3 to 5 times, long past Euler's blow-up time), and turning the stickiness down switches the growth back on. Section 14 (round 8): the same box test, run on Hou's Navier–Stokes candidate, flags it: finer grids close in on a time near where Hou's own runs stopped (0.0022 to 0.0026). So "nothing in the box" is not just our grids being blind, though a faster or smaller candidate could still slip past. A check on our own tool, not a new lead. Section 15 (round 9): two parallel planes pushed together. Identical planes merge and grow like one plane; mirror-image planes leave a thin sheet spinning opposite ways above and below, a well-behaved flow that grows fastest of all (×2.9 by t = 2 on the finer grid, against ×2.0 for one plane). Talking through composition matters only when the planes are close, and there it is required. Section 16 (round 9b): the sheet as a plane-by-plane video. In the mirror sheet the twist between neighbouring planes (the turning rate Constantin and Fefferman showed must stay bounded for smoothness) keeps growing until each grid can no longer show it; one plane alone keeps it level. Not a lead yet: finer grids are needed. Round 9c (section 17): a dial turns a plane fractionally into a volume; the sheet fills in smoothly, flat-like up to about D = 2.25, with growth and twist picking up fastest near full 3D; not a lead yet. Round 10 (section 18): Miller's proved blow-up (Fourier-restricted Euler) built and checked two ways as the far end of a map from the proved-smooth plane, blowing up at t ≈ 2.06 in the shell equations; our grids are too coarse to show it; not a lead by itself. 74 checks. | [folder](topics/6__big-problems/6_2_4__ns-two-planes/) |
| **6.2.5-O** | Maths with the same shape as Navier–Stokes, with spacetime as a turbulent flow. | [folder](topics/6__big-problems/6_2_5__ns-same-shape/) |
| **6.2.6-O** | Fluid flow on a Klein bottle: decaying 2D turbulence ends as one lone vortex (24 of 24 runs) where the same-size torus ends as a band; one steady sweep instead of two, spin loses its sign, 3 largest-scale patterns instead of 2. Not a lead for Navier–Stokes or quantum gravity. 11 checks; 6 Lean theorems compiled in the Mathlib map. Follow-up `periodic-box/`: dialling to Clay's periodic box works one way (every Klein bottle × circle flow is a periodic-box flow with one extra symmetry); the height dial's wall does not move with the twist, but the twist lets 3D disturbances grow more than on the same-size torus (24 of 24 matched runs); 11 checks; 5 Lean theorems compiled in the Mathlib map as KleinBox. Blow-up hunt (DRAFT, `periodic-box/blowup/`): Kerr's antiparallel tubes run inside the twisted class pinch and relax as in the plain box (the twist's own nudges move the pinch by 0 to 2%); peak spin at the lowest viscosity is still open: 151 on 128³, 233 on 192³ and 314 on 256³, so check B9 (192³ vs 256³ within 10%) fails at 25.8%, while total spin (enstrophy) agrees to 0.6% (B10); 9 of 10 checks pass, B9 fails. [page](topics/6__big-problems/6_2_6__klein-flow/index.html) Also at 5.3. | [folder](topics/6__big-problems/6_2_6__klein-flow/) · `MathlibMap/KleinFlow`, `MathlibMap/KleinBox` |
| ↳ **6.2.6.1-O** | Dialling the Klein bottle flow to Clay's periodic box | [folder](topics/6__big-problems/6_2_6__klein-flow/6_2_6_1__periodic-box/) |
| ↳ ↳ **6.2.6.1.1-O** | Hunting for blow-up inside the twisted class | [folder](topics/6__big-problems/6_2_6__klein-flow/6_2_6_1__periodic-box/6_2_6_1_1__blowup/) |
| **6.2.7-O** | One polar pin per vortex. No committed run had tried polar coordinates on a vortex crowd; the closest was 2.3.2's single-origin "Navier–Stokes unchanged". Redone on a 2D crowd of six vortices: one origin cuts the plane into seven rings and its series diverges inside the crowd; a pin on each vortex makes each a pure turn and six numbers give the flow exactly everywhere. Two or three pins at group centres cost more than one (33 vs 110 and 66 numbers at r = 0.6) and never converge between the vortices: the gain is a pin on every vortex. In the law's letters a turn about c is the element a = c(1 − m) on dial k = −1/c (wall = pin); one pin composes by the law, two pins differ by the shift (1 − m₁)(1 − m₂)(c₁ − c₂); an opposite-spin pair is k = 0 and walks straight. Pins don't tame chaos (six vortices: a nudge grows 5·10⁵ by t = 20). Known fluid mechanics (Helmholtz, Kirchhoff, fast multipole) read in the law's letters. 28 checks. Also at 2.3, 5.3, 1.5. | [folder](topics/6__big-problems/6_2_7__vortex-pins/) |
| **6.2.8-O** | One polar pin per vortex in viscous Navier–Stokes, with a life cycle for the charts. A small 2D Navier–Stokes solver: one Lamb–Oseen vortex is exactly one chart (pin fixed, pure turn, s² grows by 4νt, finite spin at the pin where a point vortex blows up); a Burgers vortex's step is a spiral y = m·x + b with |m| < 1, core angle tan = G/(4πν). Several vortices: round charts give the velocity to 2–8% apart, 23–26% while merging; pins move by each other's charts; equal pairs merge past core/separation ≈ 0.24 (Meunier et al. 2002). Chart counts change (birth, death, merge, split; maxima + minima − saddles = 0 every frame). The law's turn generators add, giving the merge rule exactly for where (spin-weighted mean pin) and how much (spins add), not shape (nearly half the spread goes to arms). Quantum bridges: Madelung keeps vortices without viscosity (whole-number spin, no same-sign merge), Wick and Cole–Hopf keep viscosity without vortices; with ν = ħ/2m they differ by φ = ψ^i, a quarter turn of each chart's log that swaps vortex and sink. No lead for regularity; a spec for 1.5.5's field of walls. Round 2, charts that deform: an oval per vortex (affine, y = m·x + n·x̄ + b; the law is the n = 0 slice) cuts the error about 3× while apart and not at merger, where the core stays round and the skirt goes oval; an oval per ring plus a shift (m = 1) brings merger to 2.3%; stripping needs m up to 8. Each oval read off its neighbour's strain (Moore–Saffman/Kida patch, within 8°); losing the steady oval comes before every merge or stripping. Affine generators add about a matrix-weighted pin, but a merged vortex keeps no oval; past affine no finite family (Arnold). Coarse 3D: parallel tubes flatten most, crossing ones barely, antiparallel start to reconnect. 30 + 16 checks. Also at 2.3, 3, 1.5. | [folder](topics/6__big-problems/6_2_8__viscous-pins/) |

### 6.3 Yang-Mills mass gap

| Code | Page | Links |
|---|---|---|
| **6.3-O** | Yang–Mills mass gap: gap only in the circle class, = −Δ; four ways a gap closes; 4D Yang–Mills sits at the end of the coupling line; not a lead. | [folder](topics/6__big-problems/6_3__yang-mills-gap/) |

### 6.4 Three bodies

| Code | Page | Links |
|---|---|---|
| **6.4.1-O** | Three bodies on the 3-sphere; orbits found as action minimums. | [folder](topics/6__big-problems/6_4_1__three-body/) |
| **6.4.2-O** | From a three-body orbit's word to its start: a run-based period rule (12 times tighter than the known one, sharp only near equal masses), a word-to-orbit recipe, twin orbits born in pairs, hyperspherical and glued-sphere tests. | [folder](topics/6__big-problems/6_4_2__three-body-word-formula/) |
| **6.4.3-O** | Three bodies with our order tools: swap rule gives the line-up turns exactly (known, Montgomery); the period is nearly order-blind (run prices add); a run is a cusp trip on the modular surface; which runs sit side by side trims the period miss from 0.12% to 0.03%; nothing separates same-word twins or predicts stability. | [folder](topics/6__big-problems/6_4_3__three-body-order/) |
| **6.4.4-O** | The Conley index on a real three-body return map (4D reduced section, Li–Liao catalog): the index tells same-word twins apart but cannot tell stable from unstable, since in 4D a stable orbit and a fully unstable one both have index +1 at every iterate; a value-only degree count matches the Jacobian on 14 of 15 orbits; corrects three-body-order's instability numbers for 78 of 239 orbits. Follow-up: the Conley–Zehnder index of each lap does separate stable from unstable (692 of 692), as the known Bott–Long theory, plus Krein signs of 19 confirmed stable orbits (the figure-eight is mixed). Second follow-up: the word's runs do not fix the mean index (held-out miss about 4%, 15 times the period rule's; stable orbits' fractional part not reached). | [folder](topics/6__big-problems/6_4_4__three-body-conley/) |

### 6.5 Fermat

| Code | Page | Links |
|---|---|---|
| **6.5.1-S** | Fermat | [folder](topics/6__big-problems/6_5_1__fermat/) · [page](topics/6__big-problems/6_5_1__fermat/index.html) |
| ↳ **6.5.1.1-S** | Fermat in Pieces | [folder](topics/6__big-problems/6_5_1__fermat/6_5_1_1__route/) |
| **6.5.2-S** | Tracking the Lean FLT project (Buzzard; futarchy-fi fork) | [folder](topics/6__big-problems/6_5_2__flt-tracking/) |
| **6.5.3-S** | Fermat counterexample map (Wiles, Ribet, Mazur and genus steps are named assumptions in Lean, not proofs) | [folder](topics/6__big-problems/6_5_3__fermat-counterexample-map/) · [page](topics/6__big-problems/6_5_3__fermat-counterexample-map/index.html) |

### 6.6 P vs NP

| Code | Page | Links |
|---|---|---|
| **6.6-S** | P vs NP: what can't work, and where the circle operation touches it | [folder](topics/6__big-problems/6_6__p-vs-np/) · [page](topics/6__big-problems/6_6__p-vs-np/index.html) |

### 6.7 All the problems through the lens

| Code | Page | Links |
|---|---|---|
| **6.7-S** | Unsolved problems through the circle-operation lens | [folder](topics/6__big-problems/6_7__unsolved-problems-lens/) · [write-up](topics/6__big-problems/6_7__unsolved-problems-lens/README.md) |

### 6.8 Medium problems and real-world uses

| Code | Page | Links |
|---|---|---|
| **6.8-O** | Medium open problems and real-world uses, ranked by how well the law fits: a grip on union-closed sets (its known barrier is the law's equation p ∘₋₁ p = 1 − p) and on transparency layers, rounding error and attribution linking; no grip on sum–product or the open Erdős number-theory problems; Köthe's conjecture, stated in the law's words, refuted by others in 2026 | [folder](topics/6__big-problems/6_8__medium-problems-and-uses/) · [write-up](topics/6__big-problems/6_8__medium-problems-and-uses/README.md) |

## 7 Pure-math branches

Folder: [topics/7__pure-math/](topics/7__pure-math/).

### 7.1 Algebra

| Code | Page | Links |
|---|---|---|
| **7.1.1-S** | Algebra atlas | [folder](topics/7__pure-math/7_1_1__abstract-algebra/) · [page](topics/7__pure-math/7_1_1__abstract-algebra/index.html) |
| **7.1.2-S** | Linear algebra | [folder](topics/7__pure-math/7_1_2__linear-algebra/) · [page](topics/7__pure-math/7_1_2__linear-algebra/index.html) |
| **7.1.3-S** | Groups and Lie theory | [folder](topics/7__pure-math/7_1_3__groups-lie/) |
| **7.1.4-S** | Clifford's work, piece by piece, through the circle operation | [folder](topics/7__pure-math/7_1_4__clifford/) · [page](topics/7__pure-math/7_1_4__clifford/index.html) |
| **7.1.5-S** | Category theory | [folder](topics/7__pure-math/7_1_5__category-theory/) |
| **7.1.6-S** | Logic and sets | [folder](topics/7__pure-math/7_1_6__logic-sets/) |

### 7.2 Analysis and probability

| Code | Page | Links |
|---|---|---|
| **7.2.1-S** | Calculus from the circle operation ∘₁ (called mult-add before 1.0) | [folder](topics/7__pure-math/7_2_1__calculus/) · [page](topics/7__pure-math/7_2_1__calculus/index.html) |
| **7.2.2-S** | Complex analysis | [folder](topics/7__pure-math/7_2_2__complex-analysis/) |
| **7.2.3-S** | Functional analysis | [folder](topics/7__pure-math/7_2_3__functional-analysis/) |
| **7.2.4-S** | Differential geometry | [folder](topics/7__pure-math/7_2_4__differential-geometry/) |
| **7.2.5-S** | Numerical analysis | [folder](topics/7__pure-math/7_2_5__numerical-analysis/) |
| **7.2.6-S** | Dynamical systems | [folder](topics/7__pure-math/7_2_6__dynamical-systems/) |
| **7.2.7-S** | Measure and probability | [folder](topics/7__pure-math/7_2_7__measure-probability/) |
| **7.2.8-S** | Statistics from the circle operation | [folder](topics/7__pure-math/7_2_8__statistics/) · [page](topics/7__pure-math/7_2_8__statistics/index.html) |
| **7.2.9-S** | The jet solver: one small algebra (jets with the law as the step) and one solver for differential equations, from exponential growth to heat, wave and contest integrals; stability is the wall | [folder](topics/7__pure-math/7_2_9__jet-solver/) · [teachers' note, draft](docs/TEACHING-NOTE.md) · [coverage map](docs/COVERAGE.md) |
| **7.2.10-W** | The textbook side by side: 39 of Stewart's worked examples, limits to series, the textbook's method beside the law's; the law helps on 15 (mostly by giving a reason), same on 14, no help on 10 (existence, infinity, finding antiderivatives) | [folder](topics/7__pure-math/7_2_10__textbook-side-by-side/) · [teachers' note, draft](docs/TEACHING-NOTE.md) |

### 7.3 Topology and knots

| Code | Page | Links |
|---|---|---|
| **7.3.1-S** | Topology (K-theory, Adams operations, Hopf invariant one) | [folder](topics/7__pure-math/7_3_1__topology/) · [page](topics/7__pure-math/7_3_1__topology/index.html) |
| **7.3.2-S** | Knot theory | [folder](topics/7__pure-math/7_3_2__knot-theory/) |
| **7.3.3-S** | Toric geometry and the primes | [folder](topics/7__pure-math/7_3_3__toric/) · [page](topics/7__pure-math/7_3_3__toric/page.html) |

### 7.4 Numbers and primes

| Code | Page | Links |
|---|---|---|
| **7.4.1-S** | The birth of a prime | [folder](topics/7__pure-math/7_4_1__primes/) · [write-up](topics/7__pure-math/7_4_1__primes/README.md) |
| **7.4.2-S** | Elliptic curves lead | [folder](topics/7__pure-math/7_4_2__elliptic/) · [page](topics/7__pure-math/7_4_2__elliptic/page/index.html) |
| **7.4.3-O** | The hat monotile and primes. The hat itself is blind to primes: its counts only see √5 (periods mod p split by p mod 5), its tiles sit evenly over every Eisenstein prime, and its diffraction is a finite-rank Q(√5) quasicrystal, so it can't carry the zeta zeros (whose frequencies log p are independent). What works is painting a prime sieve on the hat's hexagon lattice: a non-repeating surface whose square-free density is 1/ζ(2) of the Eisenstein integers, built as a k = −1 union over primes; modest lead. Hats per H supertile = F(2n+3)², not found in print. 18 checks; 7 Lean theorems in the library as Topics.Lean_7_4_3__HatPrimes. Follow-up `hidden-space/`: the hidden space built from all the primes is two known halves (profinite integers for adding, the prime torus for multiplying, adeles where they meet); primes are a size-zero window, the zeros a slice of a torus that needs one angle per prime up to √(t/2π), and zeta's slice is a sharp point (turn a prime's angle and zeros leave the line); its stability margin, about a radian per gap and a few hundredths at the worst, is set by close pairs of zeros (Lehmer's phenomenon). Gap-minimizing functions, three ways: zeta's zero gaps can be pushed apart only by leaving zeta; the fastest closing turn (about 0.85 × gap²) finds Lehmer's pair at t = 7005 unaided; n² + n + 55661 has prime values 12% denser than Euler's n² + n + 41, Bateman–Horn holding to 0.3%. No new lead; 29 more checks. | [folder](topics/7__pure-math/7_4_3__hat-primes/) |
| ↳ **7.4.3.1-O** | A hidden space built from all the primes | [folder](topics/7__pure-math/7_4_3__hat-primes/7_4_3_1__hidden-space/) |
| **7.4.4-S** | Q across knots, primes, counting and physics | [folder](topics/7__pure-math/7_4_4__q-across/) · [page](topics/7__pure-math/7_4_4__q-across/page/index.html) |

### 7.5 Discrete maths and information

| Code | Page | Links |
|---|---|---|
| **7.5.1-S** | Combinatorics | [folder](topics/7__pure-math/7_5_1__combinatorics/) |
| **7.5.2-S** | Graph theory | [folder](topics/7__pure-math/7_5_2__graph-theory/) |
| **7.5.3-S** | Game theory | [folder](topics/7__pure-math/7_5_3__game-theory/) |
| **7.5.4-S** | Information theory | [folder](topics/7__pure-math/7_5_4__information-theory/) · [page](topics/7__pure-math/7_5_4__information-theory/index.html) |
| **7.5.5-S** | Information theory, full branch | [folder](topics/7__pure-math/7_5_5__information-theory-full/) |

## 8 Applied fields

Folder: [topics/8__applied/](topics/8__applied/).

### 8.1 Chemistry

| Code | Page | Links |
|---|---|---|
| **8.1-S** | Chemistry, all chapters (01 to 13) | [folder](topics/8__applied/8_1__chemistry/) |
| **8.1.1-S** | 01 Quantum chemistry | [folder](topics/8__applied/8_1__chemistry/8_1_1__01-quantum/) · [page](topics/8__applied/8_1__chemistry/8_1_1__01-quantum/index.html) |
| **8.1.2-S** | 02 Conservation of mass and charge | [folder](topics/8__applied/8_1__chemistry/8_1_2__02-conservation/) · [page](topics/8__applied/8_1__chemistry/8_1_2__02-conservation/index.html) |
| **8.1.3-S** | 03 Periodic law | [folder](topics/8__applied/8_1__chemistry/8_1_3__03-periodic/) · [page](topics/8__applied/8_1__chemistry/8_1_3__03-periodic/index.html) |
| **8.1.4-S** | 04 Bonding and valence | [folder](topics/8__applied/8_1__chemistry/8_1_4__04-bonding/) · [page](topics/8__applied/8_1__chemistry/8_1_4__04-bonding/index.html) |
| **8.1.5-S** | 05 Stoichiometry and proportions | [folder](topics/8__applied/8_1__chemistry/8_1_5__05-stoichiometry/) · [page](topics/8__applied/8_1__chemistry/8_1_5__05-stoichiometry/index.html) |
| **8.1.6-S** | 06 Gas laws | [folder](topics/8__applied/8_1__chemistry/8_1_6__06-gas-laws/) · [page](topics/8__applied/8_1__chemistry/8_1_6__06-gas-laws/index.html) |
| **8.1.7-S** | 07 Chemical thermodynamics (Gibbs) | [folder](topics/8__applied/8_1__chemistry/8_1_7__07-gibbs/) · [page](topics/8__applied/8_1__chemistry/8_1_7__07-gibbs/index.html) |
| **8.1.8-S** | 08 Equilibrium and mass action | [folder](topics/8__applied/8_1__chemistry/8_1_8__08-equilibrium/) · [page](topics/8__applied/8_1__chemistry/8_1_8__08-equilibrium/index.html) |
| **8.1.9-S** | 09 Rates and Arrhenius | [folder](topics/8__applied/8_1__chemistry/8_1_9__09-rates/) · [page](topics/8__applied/8_1__chemistry/8_1_9__09-rates/index.html) |
| **8.1.10-S** | 10 Electrochemistry and Nernst | [folder](topics/8__applied/8_1__chemistry/8_1_10__10-electrochemistry/) · [page](topics/8__applied/8_1__chemistry/8_1_10__10-electrochemistry/index.html) |
| **8.1.11-S** | 11 Acids and bases | [folder](topics/8__applied/8_1__chemistry/8_1_11__11-acids-bases/) · [page](topics/8__applied/8_1__chemistry/8_1_11__11-acids-bases/index.html) |
| **8.1.12-S** | 12 Organic chemistry | [folder](topics/8__applied/8_1__chemistry/8_1_12__12-organic/) · [page](topics/8__applied/8_1__chemistry/8_1_12__12-organic/index.html) |
| **8.1.13-S** | 13 Biochemistry | [folder](topics/8__applied/8_1__chemistry/8_1_13__13-biochemistry/) · [page](topics/8__applied/8_1__chemistry/8_1_13__13-biochemistry/index.html) |

### 8.2 Biology

| Code | Page | Links |
|---|---|---|
| **8.2-S** | Biology, all chapters | [folder](topics/8__applied/8_2__biology/) |
| **8.2.1-S** | 01 Molecular biology | [folder](topics/8__applied/8_2__biology/8_2_1__01-molecular/) · [page](topics/8__applied/8_2__biology/8_2_1__01-molecular/index.html) |
| **8.2.2-S** | 02 Metabolism | [folder](topics/8__applied/8_2__biology/8_2_2__02-metabolism/) · [page](topics/8__applied/8_2__biology/8_2_2__02-metabolism/index.html) |
| **8.2.3-S** | 03 Cell biology | [folder](topics/8__applied/8_2__biology/8_2_3__03-cell/) · [page](topics/8__applied/8_2__biology/8_2_3__03-cell/index.html) |
| **8.2.4-S** | 04 Genetics | [folder](topics/8__applied/8_2__biology/8_2_4__04-genetics/) · [page](topics/8__applied/8_2__biology/8_2_4__04-genetics/index.html) |
| **8.2.5-S** | 05 Developmental biology | [folder](topics/8__applied/8_2__biology/8_2_5__05-development/) · [page](topics/8__applied/8_2__biology/8_2_5__05-development/index.html) |
| **8.2.6-S** | 06 Physiology | [folder](topics/8__applied/8_2__biology/8_2_6__06-physiology/) · [page](topics/8__applied/8_2__biology/8_2_6__06-physiology/index.html) |
| **8.2.7-S** | 07 Neuroscience | [folder](topics/8__applied/8_2__biology/8_2_7__07-neuroscience/) · [page](topics/8__applied/8_2__biology/8_2_7__07-neuroscience/index.html) |
| **8.2.8-S** | 08 Evolution | [folder](topics/8__applied/8_2__biology/8_2_8__08-evolution/) · [page](topics/8__applied/8_2__biology/8_2_8__08-evolution/index.html) |
| **8.2.9-S** | 09 Population | [folder](topics/8__applied/8_2__biology/8_2_9__09-population/) · [page](topics/8__applied/8_2__biology/8_2_9__09-population/index.html) |
| **8.2.10-S** | 10 Ecology | [folder](topics/8__applied/8_2__biology/8_2_10__10-ecology/) · [page](topics/8__applied/8_2__biology/8_2_10__10-ecology/index.html) |
| **8.2.11-S** | 11 Behaviour | [folder](topics/8__applied/8_2__biology/8_2_11__11-behaviour/) · [page](topics/8__applied/8_2__biology/8_2_11__11-behaviour/index.html) |

### 8.3 Plants and soil

| Code | Page | Links |
|---|---|---|
| **8.3.1-S** | Photosynthesis | [folder](topics/8__applied/8_3_1__photosynthesis/) · [write-up](topics/8__applied/8_3_1__photosynthesis/README.md) |
| **8.3.2-S** | Mirrored and reversed twists on photosynthesis | [folder](topics/8__applied/8_3_2__photosynthesis-twists/) · [page](topics/8__applied/8_3_2__photosynthesis-twists/index.html) |
| **8.3.3-S** | Nitrogen and the Three Sisters | [folder](topics/8__applied/8_3_3__nitrogen-three-sisters/) · [write-up](topics/8__applied/8_3_3__nitrogen-three-sisters/README.md) |
| **8.3.4-O** | Liebig's minimum as the tropical stop of the rate knob (lead R5): one knob carries independent through additive to Liebig, with Liebig a reachable end; the old 17% gap closes as the knob runs. | [folder](topics/8__applied/8_3_4__liebig-tropical/) |

### 8.4 Economics and society

| Code | Page | Links |
|---|---|---|
| **8.4.1-S** | Economics and forecasting | [folder](topics/8__applied/8_4_1__econ-forecasting/) · [page](topics/8__applied/8_4_1__econ-forecasting/index.html) |
| **8.4.2-S** | Actuarial | [folder](topics/8__applied/8_4_2__actuarial/) · [page](topics/8__applied/8_4_2__actuarial/index.html) |
| **8.4.3-S** | Rulecraft | [folder](topics/8__applied/8_4_3__rulecraft/) · [page](topics/8__applied/8_4_3__rulecraft/index.html) |
| **8.4.4-O** | History in Rulecraft: what the model does when rules come one at a time Also at 1.6. | [folder](topics/8__applied/8_4_4__rulecraft-history/) |
| **8.4.5-S** | Consensus beyond proof of work | [folder](topics/8__applied/8_4_5__consensus/) · [page](topics/8__applied/8_4_5__consensus/index.html) |

### 8.5 Engineering and computing

| Code | Page | Links |
|---|---|---|
| **8.5.1-O** | Stronger fusion magnets: the limits are materials and engineering. | [folder](topics/8__applied/8_5_1__fusion-magnets/) |
| **8.5.2-S** | Data center energy | [folder](topics/8__applied/8_5_2__datacenter-energy/) · [page](topics/8__applied/8_5_2__datacenter-energy/index.html) |
| **8.5.3-O** | Q#'s body, Adjoint and Controlled on our shapes. | [folder](topics/8__applied/8_5_3__qsharp-functors/) |

## 9 Tools, maps, reviews

Folder: [topics/9__reviews/](topics/9__reviews/).

### 9.1 Lean library and Mathlib

| Code | Page | Links |
|---|---|---|
| **9.1.1-S** | Shared Lean library: 4,003 theorems, 186 modules | [folder](lean-library/) · [page](lean-library/PROOF-LIBRARY-PAGE.md) |
| **9.1.2-S** | Mathlib version of the Lean library: the 62 modules of the original library (1,750 theorems) on Mathlib's `PreQuasiregular`, plus the proof-complexity study. Built by CI | [folder](lean-library-mathlib/) · see `PORT-NOTES.md` |
| **9.1.3-O** | Mathlib candidates. The Tate curve over R⟦q⟧: c₄ = E₄, c₆ = −E₆, Δ = q · unit, split multiplicative reduction over k⸨q⸩, and E₄, E₆, Δ equal to the q-expansions of Mathlib's modular forms. Known mathematics; not yet sent to Mathlib. 41 theorems, built by CI | [folder](lean-library-mathlib/MathlibCandidates/) · `MathlibCandidates` |
| **9.1.4-S** | Mathlib map: links from the core library to Mathlib's ring theory (circle operation, quasispectrum, Neumann series, Jacobson radical, Chebyshev S), 19 theorems, plus the Lee–Yang ℓp-ball band stated (not proved) and its p = 3 constants, shared core and near-zone reasoning proved, out to p = 8 (25 theorems), and the shape dials' face sets (4 theorems). Built by CI | [folder](topics/9__reviews/9_1_4__mathlib-map/) · Mathlib map |
| **9.1.5-S** | Mathlib port: what it takes to merge (plan; no Mathlib pull request yet) | [folder](topics/9__reviews/9_1_5__mathlib-plan/) |
| **9.1.6-S** | Mathlib port check: does the Mathlib version prove the same 1,750 theorems? (read side by side) | [folder](topics/9__reviews/9_1_6__mathlib-port-check/) · no page |

### 9.2 How proofs behave

| Code | Page | Links |
|---|---|---|
| **9.2.1-S** | Proof engine | [folder](topics/9__reviews/9_2_1__proof-engine/) · [page](topics/9__reviews/9_2_1__proof-engine/index.html) |
| **9.2.2-S** | Proof shape gallery | [folder](topics/9__reviews/9_2_2__proof-gallery/) · [write-up](topics/9__reviews/9_2_2__proof-gallery/README.md) |
| ↳ **9.2.2.1-S** | Proof shape gallery | [folder](topics/9__reviews/9_2_2__proof-gallery/9_2_2_1__site/) |
| **9.2.3-X** | Proof complexity: proofs through the circle operation are not shorter (negative result; its Lean files are built in `lean-library-mathlib/`) | [folder](topics/9__reviews/9_2_3__proof-complexity/) |
| **9.2.4-S** | Common patterns pass | [folder](topics/9__reviews/9_2_4__patterns/) |

### 9.3 Leads and honesty ledgers

| Code | Page | Links |
|---|---|---|
| **9.3.1-O** | Already known vs new here, a running tally (Nov 28): 65 known, 31 new here, 31 unsure (127 items). What's new here is mostly links between fields and the Lean work, plus a few results (the fused hyperoperation ladder with its uniqueness proof, Lee–Yang on the roundness dial, the three-slit cap). One correction: the helix round's "new dial c" is the repo's existing d dial. "Yours" means nothing was found after searching, not a claim of priority. | [folder](topics/9__reviews/9_3_1__known-vs-new/) |
| **9.3.2-O** | Closed leads re-judged with the fuller theory: six reopened. | [folder](topics/9__reviews/9_3_2__closed-leads-revisit/) |
| **9.3.3-O** | Closed leads, looked at fresh from our own tools: three open (tunnelling as a hyperbolic triangle, elliptic functions one parameter off the plane dial, history as oriented area). | [folder](topics/9__reviews/9_3_3__closed-leads-fresh-look/) |
| **9.3.4-O** | New facts as levers. Every "not found in print" result tried against quantum gravity, then the Millennium problems; fuzzy monogamy is the one lead; the corner-sum threshold splits geometric from quantum states at five regions | [folder](topics/9__reviews/9_3_4__new-facts-levers/) |
| **9.3.5-S** | What could become a paper: literature check of every result, ranked | [folder](topics/9__reviews/9_3_5__paper-candidates/) |
| **9.3.6-O** | Bridge survey: every place the theory lands on an established field (about 739 bridges, 20 fields). | [folder](topics/9__reviews/9_3_6__bridge-survey/) |
| **9.3.7-S** | The polishing step: a cheap refinement after every number search, and what it changed. | [folder](topics/9__reviews/9_3_7__polish-audit/) |

### 9.4 Names

| Code | Page | Links |
|---|---|---|
| **9.4.1-S** | Names and notation review before the 1.0 freeze (recommendations only) | [folder](topics/9__reviews/9_4_1__names-review/) |
| **9.4.2-O** | Naming review, every name checked against the work (Nov 28, recommendations only): it is an algebra; "theory" is earned in the mathematical sense but not yet in the physics sense; three names want a small fix and nothing needs dropping. | [folder](topics/9__reviews/9_4_2__naming-review/) |
| **9.4.3-O** | A name for the whole theory, now that the cube is one shape among many | [folder](topics/9__reviews/9_4_3__theory-name/) |

### 9.5 Maps of the work

| Code | Page | Links |
|---|---|---|
| **9.5.1-S** | Dependency map: prerequisites for a G dial, how results depend on each other, and what each rests on ([DEPENDENCY-MAP.md](docs/DEPENDENCY-MAP.md)) | [folder](topics/9__reviews/9_5_1__dependency-map/) |
| **9.5.2-S** | Circle-operation crawl map | [folder](topics/9__reviews/9_5_2__crawl-map/) · [write-up](topics/9__reviews/9_5_2__crawl-map/README.md) |

## Other files worth finding

| File | What it is |
|---|---|
| [docs/COVERAGE.md](docs/COVERAGE.md) | Coverage map of the law: which pieces of the law the worked examples (gallery 0.5, jet solver 7.2.9, teachers' note) exercise, traced as they run, with a heat map, a CSV and the gaps; made by `tools/law_coverage.py` |
| [topics/6__big-problems/6_5_2__flt-tracking/lean/](topics/6__big-problems/6_5_2__flt-tracking/lean/) | FLT leads checked in Lean with Mathlib (part of 6.5.2) |
| [topics/8__applied/8_2__biology/LEAN-HANDOFF.md](topics/8__applied/8_2__biology/LEAN-HANDOFF.md) | Biology Lean handoff notes (history: all 11 files are now in the library) |
| [topics/9__reviews/9_4_1__names-review/THEORY-NAME.md](topics/9__reviews/9_4_1__names-review/THEORY-NAME.md) | Theory name: Root Composition Theory, built on Fused Hyperoperation Algebra |
