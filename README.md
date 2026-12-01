# Fused Hyperoperation Algebra and Root Composition Theory

***A map of maps***

*Formerly Affine Composition Theory, in the repo `affine-composition`. Brennan renamed it Root Composition on Dec 1, 2026, and GitHub forwards the old links.*

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24539304.svg)](https://doi.org/10.5281/zenodo.24539304)
[![CI](https://github.com/BrennanRPope/root-composition/actions/workflows/ci.yml/badge.svg)](https://github.com/BrennanRPope/root-composition/actions/workflows/ci.yml)
[![axioms: 3 standard](https://img.shields.io/badge/axioms-3%20standard-blue)](ASSUMPTIONS.md)
[![sorry: 0](https://img.shields.io/badge/sorry-0-brightgreen)](ASSUMPTIONS.md)

**The guiding principle: an idea, not a catalog.** More than anything, that is what this work is doing: trying to stay one idea, a theory, rather than a catalog of facts (Brennan, Nov 30, 2026). A theory is a compression. It stays small while what it explains grows, so each addition has to explain something it wasn't built for, and a fact added only for its own sake doesn't belong in the core.

> *"This work is all about changing perspective in a way that is repeatable and consistent and deterministic."* (Brennan Pope, Nov 30, 2026)

A change of perspective here is a move, like a change of units or of frame. The law makes the moves deterministic (the same move always does the same thing) and associative (stacked moves land in the same place however you group them). That is all the line claims.

Why a map of maps: each move is a map from one view to another, and the law is how those maps join up. Away from the wall every move can be undone (its slope is not 0), so a chain of moves loses nothing, unlike 3 × 0 = 0, which forgets the 3. Keep the links and you can dial from any view to any other. The pieces are known math; what is new here is laying them out on one map, side by side.

## It starts with y = mx + b

Everyone meets y = mx + b in school as a line to graph. Read it instead as a move you make on a number: scale it by m, then shift it by b. Make one move and then another, and you get another move of the same kind:

    first y = 2x + 1, then y = 3x − 1:   y = 3(2x + 1) − 1 = 6x + 2
    first y = 3x − 1, then y = 2x + 1:   y = 2(3x − 1) + 1 = 6x − 1

The slopes multiply (6 either way), but the shift depends on which move came first. That is about the simplest rule with both scaling and shifting in it, and already the order matters: a first taste of non-commutativity, from something a ninth grader knows.

![Two lines composed in both orders, and lines through one centre composed](docs/y-mx-b.svg)

Each move has a centre, the one point it leaves where it was (where its line crosses y = x). y = 2x + 1 keeps −1 in place; y = 3x − 1 keeps 1/2. Moves that share a centre don't care about order: y = 3x + 2 also keeps −1, and with y = 2x + 1 it gives y = 6x + 5 either way round.

That shared-centre family is this project's law. Put the centre at −1/k. A line through it is fixed by its intercept b, because its slope has to be m = 1 + k·b. Making the moves with intercepts a and b, in either order, gives the line with slope (1 + k·a)(1 + k·b) and intercept

    a ∘ₖ b = a + b + k·ab

So the law is how intercepts combine when lines share a centre, and the slope 1 + k·a, the lift, turns it into plain multiplication. One more piece is part of the law's statement since Dec 1, 2026: each point keeps its own clock, there is no shared clock, and a sync process makes neighbouring clocks tend to agree (Brennan: "no shared clocks. But a synchronization process that... tends for them to be the same, not shared"). [docs/LAW.md](docs/LAW.md) is the first stop for what is in the law, what is derived from it, what is borrowed and what is ruled out. At k = 1, a = 1 and b = 2 give 1 + 2 + 2 = 5: the y = 6x + 5 above. At k = 0 the centre has run off to infinity, every slope is 1, and ∘₀ is ordinary addition.

None of this is new: lines composed this way are the affine maps of the line, and those sharing a centre are what geometers call homotheties ([names, 0.1.4](topics/0__trunk/0_1_4__affine-names/README.md)). What the repo adds is following this one rule, with its dial k, through many parts of mathematics and physics. The working idea is that the rule is more basic than school makes it look; the pages below test how far that goes, and say where it stops.

### Three ways to read the slope

The same moves can be drawn three ways ([0.7, the law in m and b](topics/0__trunk/0_7__slope-intercept/README.md), with pictures):

- **Rectilinear.** Draw every line y = m·x + b as a point (b, m). One dial's lines then lie on one straight line through the do-nothing move (0, 1), and that line is itself m = k·b + 1: the dial k is its slope, and the wall −1/k is where it crosses m = 0, the move with slope 0. Two moves commute exactly when they sit on the same dial line; otherwise the intercepts differ by b₁·b₂·(k₁ − k₂).
- **Polar.** Write the slope m as a radius and an angle. Stacking multiplies the radii and adds the angles, and taking logs turns the law into plain adding. The wall is the polar origin, the one point with no angle.
- **Hyperbolic.** Going from one number to two needs a rule for ε², a second dial s. For s < 0 the angle is circular (polar), for s = 0 it is a plain slope (rectilinear, a shear), and for s > 0 it is hyperbolic, the rapidity of relativity. These three are classical (Clifford, Yaglom); they are the root families this one dial gives, not the only coordinate systems there are.

The letters run through the repo: an element a is the line with **slope m = 1 + k·a** (the lift) and **intercept b = a**. Where they fit, where they strain (b is also the law's second element; m is also mass) and where they don't apply (the higher rungs, the shape dials) is listed on the [0.7 page](topics/0__trunk/0_7__slope-intercept/README.md#where-the-letters-fit-and-where-they-strain).

### Where this sits in mathematics

The core is standard mathematics, and the repo uses its names.

- **Lie theory.** The moves x ↦ m·x + b with m ≠ 0 form the affine group of the line, the "ax + b group", a two-dimensional Lie group that does not commute. The elements of one dial are the moves that keep the point −1/k fixed: a one-dimensional subgroup, which the slope m = 1 + k·a carries onto the nonzero numbers under multiplication. Its half on the identity's side of the wall (m > 0) is a one-parameter subgroup, and k = 0 gives the translations. Fixing different points gives conjugate subgroups, so up to a change of coordinates there is one curved dial and one flat one. The matrix and quaternion levels sit inside the affine group of matrix space, with slopes in GL(n) ([groups and Lie, 7.1.3](topics/7__pure-math/7_1_3__groups-lie/README.md); [levels, 0.4.4](topics/0__trunk/0_4_4__law-at-levels/README.md)).
- **Formal group laws and ring theory.** a + b + k·ab is the multiplicative formal group law (Bochner 1946, Lazard 1955), and at k = 1 it is ring theory's circle operation, whose group is Jacobson's adjoint group (Perlis 1942, Jacobson 1945); Mathlib calls it `PreQuasiregular` ([Mathlib map, 9.1.4](topics/9__reviews/9_1_4__mathlib-map/README.md)).
- **Contraction.** Sending k to 0 contracts the scalings about −1/k to the translations, and the second dial s = ε² runs from turning (s < 0) through the Galilean shear (s = 0) to boosts (s > 0). Both are contractions in the sense of Inönü and Wigner (1953); the circular, plain and hyperbolic geometries are the Cayley–Klein geometries, as Yaglom laid them out (1968, 1979).
- **The Erlangen program.** Klein (1872) defined a geometry by its group of transformations. Reading the law as moves, and asking what each move keeps, is that program applied to one small group and its relatives.
- **Category theory.** A group is a category with one object in which every arrow can be undone, so composition is the primitive and the law is a rule for composing arrows. The circle operation is also a categorical product, in sets with partial functions, with the lift as a functor ([category theory, 7.1.5](topics/7__pure-math/7_1_5__category-theory/README.md)).

What is new is not a theorem at the core. It is the organization: one route from y = mx + b out to light cones, chaos and fractals, every page coded on the tree, and the misses kept. A few open questions on the way, such as what picks one time direction and how fractional iteration relates to the vortex temperature dial, may hold new results; the open leads are listed in [LEADS.md](docs/LEADS.md).

Many parts of mathematics and physics lean on the same few tricks without saying so: a log that turns products into sums, a shift by one, a turn by i. This project gives those known tricks one standard home, a standard toolkit, in the way a craftsman's loose set of tools becomes a standard kit, or browser standards let one page work in every browser. At its centre is one law, a ∘ₖ b = a + b + k·ab, with a few dials. Nearly every piece is known work, credited in [Credits](#credits). What the toolkit adds is one place where those pieces sit side by side, so it is easier to see when two of them are the same. It doesn't claim to solve quantum gravity or any famous problem. It shows that some ideas usually kept apart are the same idea; [What the lens made easy to see](#what-the-lens-made-easy-to-see) lists a few.

Cite all versions with DOI [10.5281/zenodo.24539304](https://doi.org/10.5281/zenodo.24539304), which always points to the newest release; each release also has its own version DOI, listed in the [version history](CHANGELOG.md#version-history).

Brennan Pope's math theory, with the proofs, checks, figures and write-ups gathered in one place. It has two layers, and the dependency runs one way ([layers](topics/9__reviews/9_4_3__theory-name/LAYERS.md)):

- **Fused Hyperoperation Algebra** (the algebra): the fused operation a ∘ₖ b = a + b + k·ab and the plane law (a + b + k·ab)/(1 − d·ab), their laws, the hyperoperation rungs with the hypernatural logarithm and exponential, and the Lean library. It stands alone.
- **Root Composition Theory** (the theory), built on the algebra: the shapes, the dials as settings and their readings, conics and affine spheres, the order dial and the physics bridges. Order isn't required, but a dial (q, or ħ over the star product) turns it on.

Brennan set it up this way on Nov 26 ([why](topics/9__reviews/9_4_3__theory-name/README.md)). The theory was called Hypercube Composition Theory on Nov 25, 2026, and Affine Composition Theory from Nov 26 until Dec 1, when Brennan renamed it Root Composition; the whole project was Fused Mult-Add Algebra before that. The repository (`root-composition`) and the citation files carry the theory's name.

**Why "root".** A root is what things grow from, and the law has roots in the plain sense too. The half-step of an element a is the c with c ∘ₖ c = a. In slopes that reads (1 + k·c)² = 1 + k·a, so c = (√(1 + k·a) − 1)/k (and c = a/2 at k = 0): the ordinary square root, read through the lift. Done twice, the move for c is the move for a, so c is what the literature calls a functional square root, or iterative root, of that affine map (Kuczma, Choczewski and Ger, *Iterative Functional Equations*, 1990). It exists on the identity's side of the wall (1 + k·a > 0) and fails past it, and one rung up, for the rung step eˣ − 1, no half step stays a real set of chances ([fractional steps, 0.2.4](topics/0__trunk/0_2_4__fractional-steps/README.md)). So the name marks the same edge the law shows everywhere else: where a move can be split and undone, and where it can't.

## What the lens made easy to see

Settled results, with no more work planned, that became easy to see once the pieces sat in one toolkit. Each is checked on main, most of the mathematics and physics is known, and each line names who found it. Nothing here is a new prediction.

- **Quantum mechanics' i is one shared quarter turn.** Two textbook facts, energy = ħ × turning rate and "only energy differences matter", force every Hamiltonian to turn states by the same quarter turn J with J² = −1, which does the job of i. The building blocks are Segal's and Ashtekar and Magnon's; the five-line proof wasn't found in print, and an expert should check it before it is called new. 32 checks, proved in Lean. ([rotations-force-i](topics/3__quantum/3_1__why-i/3_1_8__rotations-force-i/README.md))
- **Feynman's checkerboard and Kac's random walk are one chain.** Set the dial to −i and the chain is Feynman's checkerboard, which goes to Dirac's equation; set it to −1 and it is Kac's telegraph walk, which goes to diffusion. The link is known (Gaveau, Jacobson, Kac and Schulman 1984); the one-chain identity is ours. It is a continuation in the mass, not a Wick rotation. ([checkerboard](topics/3__quantum/3_1__why-i/3_1_2__checkerboard/README.md))
- **Special relativity and the black-hole river use the same operation.** Velocity addition is the circle operation in d = 2u/(1 − u). In the river picture of a black hole (Painlevé 1921, Gullstrand 1922, Hamilton and Lisle 2008) the clock and radial-ruler deficits are circle inverses, which shows at a glance why light bends twice Newton's angle. ([relativity](topics/4__gravity/4_1_1__relativity/), [general-relativity](topics/4__gravity/4_2_1__general-relativity/))
- **Gravity's four classical routes go through, and it is clear where the metric has to come in.** A dial that varies only by place can't give curvature in 3D or 4D (Schur's theorem). A dial on each pair of directions is a metric, and with it the routes of Jacobson (1995), teleparallel gravity, Lovelock (1971) and Deser (1970) all reach Einstein's equations. 65 checks, 22 Lean theorems. ([gr-bridges](topics/4__gravity/4_2_2__gr-bridges/README.md))
- **Three probability tools are one dial.** Sugeno's λ-measure (1974), Tsallis' q-algebra (1988) and α-determinantal point processes (Shirai and Takahashi 2003) are the same a + b + k·ab at different k. 101 checks, 40 Lean theorems. ([dial-point-processes](topics/5__fields/5_2_4__dial-point-processes/), [measure-probability](topics/7__pure-math/7_2_7__measure-probability/))
- **One plane holds the composition laws.** Every law (a + b + k·ab)/(1 − d·ab) is a point (k, d) on one plane, which is Coleman and McGuinness's 1991 classification of rational formal group laws; more than 44 known laws are placed on it, from velocity addition to Hirzebruch's genera. 65 checks, 27 Lean theorems. ([landscape](topics/0__trunk/0_4_1__landscape/))
- **One roundness dial reaches every angular shape.** Aimed at a polytope's faces, the ℓp dial gives a ball at p = 2 and the exact shape at p = ∞, for every regular polytope in 2D to 6D, permutohedra, associahedra and more. Checked, with Lean against Mathlib. ([shape-dials](topics/2__shapes/2_2_4__shape-dials/README.md))
- **The hyperoperation ladder's laws, for every rung.** Read through x ↦ 1 + x, Goodstein's 1947 ladder gets a fused twin at every rung, and which laws each rung keeps is proved in Lean. ([hyperoperation-ladder](topics/0__trunk/0_2_1__hyperoperation-ladder/))
- **Riemann's zeros under heat flow are shock waves.** They are the poles of a Burgers gas, through Cole's and Hopf's 1950–51 transform, and a pair of zeros landing on the line is a shock forming. Classical, and not a route to the Riemann hypothesis. 13 checks. ([physical-model](topics/6__big-problems/6_1_1__riemann/6_1_1_11__physical-model/README.md))

## Leads worth a first look

Open questions that clear five boxes: still open, resting on a result proved in Lean or passing a framework check on main, testable with the repo's own tools, tied to a big question or to the toolkit itself, and honest about what is shown. There is no fixed number. [docs/LEADS.md](docs/LEADS.md) explains the boxes and keeps the full list, including leads that fail a box and leads that are closed.

- **Lee–Yang on the ℓp ball.** For a spin spread evenly over the n-dimensional ℓp ball, every zero of its field function seems to be real exactly when n ≤ 1 + p², or when p is an even whole number. Most of it is proved, from Pólya's, Laguerre's and Cartwright and Levinson's theorems, with p from 1.1 to 8 done by computer-checked interval arithmetic; still open is the holding side at non-even p past 8. The rule is ours, not found in print. ([shape-dial-survey](topics/2__shapes/2_2_5__shape-dial-survey/README.md), section N3; Lean in [LeeYangCore](topics/9__reviews/9_1_4__mathlib-map/MathlibMap/LeeYangCore.lean))
- **Why the Newman–Janis shift works.** Shifting a non-spinning black hole's source along its axis by i·a gives Kerr's spinning black hole, a trick Newman and Janis found in 1965 that nobody has explained. In the river picture that one move sets each cell's speed and turn, and every field equation of empty space holds to 50 digits. Since i is a setting of the dial here, the theory might explain the shift; it doesn't yet. Proved in Lean in part. ([spinning-river](topics/4__gravity/4_2_4__gravity-from-theory/4_2_4_4__spinning-river/README.md))
- **A fractional power set without the axiom of choice.** With choice, there is no dial of power sets: the halves P^(1/2), P^(1/4), … would have to shrink forever, and that is proved in Lean. Without choice the obstruction goes away (Karagila 2014), and nobody has built the dial or ruled it out; a permutation model is a concrete line of attack. ([fractional-powerset](topics/1__dials/1_4_5__fractional-powerset/))
- **e at fractional rung heights.** Building e from the n-cube at any real rung height s gives a smooth family through 2, e and e^(e−1), using Szekeres's and Écalle's iteration theory. No closed form is known at the half rung (2.27102741…, which failed a 120-digit integer-relation search), and the follow-ups, starting with entropy and Rényi at height s, are open. The rung ladder at real height is a framework check. ([e-every-height](topics/0__trunk/0_2_2__fractional-rungs/0_2_2_1__e-every-height/))
- **The Tate curve for Mathlib.** Mathlib has no Tate curve. A draft is in Lean, built by CI, with its E₄, E₆ and Δ matched to Mathlib's modular forms. Still to do: merge it with the overlapping pieces of Buzzard's FLT project, then the uniformisation, where the circle operation's node law would be the q = 0 end. Not yet sent to Mathlib. ([MathlibCandidates](lean-library-mathlib/MathlibCandidates/))

## Start here

**Reviewing it?** Start with [docs/CLAIMS.md](docs/CLAIMS.md): a few headline theorems, then what the theory stands on, one sentence each, grouped by branch of the tree and on a ladder from strongest to weakest: 27 theorems proved in Lean, 13 results checked by script, 2 positions (readings we stand behind but haven't proved through the law) and 2 open questions. It opens with a core list: each row also has an importance score, 0 to 3, beside its rigor, under the written rule in [docs/IMPORTANCE.md](docs/IMPORTANCE.md) (how much it explains that the law wasn't built for, plus a step up for a real lead on a famous problem). Each is labeled known, reframing, new or unsure, says whether its page is a ready write-up or still a draft, points to its exact Lean theorem or check, and sits on a tree that grows from the law. AI agents can start from [llms.txt](llms.txt).

**Read, in this order:**

1. [The idea in plain words](#the-idea-in-plain-words) and [Where it unifies](#where-it-unifies), below.
2. [The Boolean lattice](topics/0__trunk/0_1_2__boolean-lattice/README.md): the theory's shape, short and picture-led, with 92 checks and 9 Lean theorems.
3. [What's here that could help mathematicians](#whats-here-that-could-help-mathematicians): the strict list of what is usable now.
4. [INDEX.md](INDEX.md): every page, as a tree. Each page has a code like `3.3.1-O`: where it hangs (main branch 3, quantum; branch line 3.3, the Born rule; page 1) and its state (W working, O open, S solid, X dead end kept). A page flagged **forced fit** had something tuned to match a target instead of derived; it says what was tuned, against what, and where it broke. [docs/TREE.md](docs/TREE.md) explains the codes and the flag.

**Run it yourself.** Python 3 and four packages are enough for the framework checks; Lean is needed only to rebuild the proofs. [docs/SETUP.md](docs/SETUP.md) has every step, matching CI.

```
python3 -m pip install numpy scipy sympy mpmath                        # or: -r tools/requirements-checks.txt for every check
python3 tools/run_checks.py --framework                                # expect: 18 of 18 check scripts pass.
python3 tools/run_checks.py topics/0__trunk/0_1_2__boolean-lattice/checks.py # rerun one check
bash lean-library/build.sh                                             # needs Lean (docs/SETUP.md); rebuilds and checks every proof
```

**Contribute.** Corrections, new checks, Lean proofs and sharper literature searches are all welcome. [CONTRIBUTING.md](CONTRIBUTING.md) explains how, and the [code of conduct](CODE_OF_CONDUCT.md) applies everywhere in the project. **Found a problem?** [Open an issue](https://github.com/BrennanRPope/root-composition/issues/new/choose): there are short forms for a mistake, a claim you think fails or a setup problem ([how to report a problem](CONTRIBUTING.md#reporting-a-mistake)). **Questions and ideas** go in [Discussions](https://github.com/BrennanRPope/root-composition/discussions).

## Design principles

**1. Build on existing published work first.** This project follows the literature wherever it can: its names, its
notation, its sign conventions and its results. It does not invent its own. Brennan's words: "I prefer to use existing
work to try to figure this out as opposed to just inventing new stuff."

In practice:
- Every claim is marked **known** (with the published work it rests on) or **new**, labeled plainly. The running tally
  [the running tally](docs/KNOWN-VS-NEW.md) does this for the whole project; a write-up can also carry its own Known vs
  new section.
- Names follow the literature, so mult-add is the *circle operation* of ring theory. Where one of our names still
  means something else elsewhere, [NAMING-COLLISIONS.md](docs/NAMING-COLLISIONS.md) says so.
- When an idea turns out to be a case of an existing theory, we say so and use that theory's language.

**2. Try every new fact against the main goals.** Each result marked "not found in print" is tried as a lever on
quantum gravity and the theory of everything first, then on the Millennium problems, and the outcome is written down,
including "no lead". [topics/9__reviews/9_3_4__new-facts-levers](topics/9__reviews/9_3_4__new-facts-levers/README.md) keeps that record.

**3. Look at the dial map first.** For any problem, start from the [dial map](topics/1__dials/1_1_1__dial-map/README.md) to find the
neighbouring work: the dials and results next to it, and what they already settled. Brennan's words: "for any problem
to find neighboring work."

**4. Neighbours include Mathlib.** The neighbour search covers Mathlib's Lean proofs as well as the literature. In
programming terms they are functions we can depend on or borrow instead of writing our own (Brennan: "functions that
we need that we might be able to just borrow"). [topics/9__reviews/9_1_4__mathlib-map](topics/9__reviews/9_1_4__mathlib-map/README.md) records the links
found so far.

**5. Watch for new dials.** Always be on the lookout for a new dial that fits the model, in the same vein of affine
composition, and add it to the dial map when one turns up.

**6. Prove it in Lean as soon as it is exact.** Any piece of the model that becomes clear enough to state as a theorem
goes into Lean right away (Brennan, Dec 1: "the more we can prove um, strongly, the better"). Numerical checks are
one-time runs with saved output and a picture, kept out of CI so CI stays quick. Every report says which parts went into
Lean and which stayed numerical.

**7. Write the rule-it-out test first.** Before a run, write down what result would kill the idea, then run it, and keep
the negatives (Brennan: "It's a lot like test-driven development").

**8. Ask before anything goes into the law.** A proved theorem does not change the law by itself. After each one,
Brennan is asked whether and how to fold it in, with what that would change; pieces added by hand stay marked
*borrowed* until they are derived (Brennan, Dec 1: "I do want to be asked if it should be"). Read
[docs/LAW.md](docs/LAW.md) before proposing any addition, and update it in the same push as any fold Brennan approves.

**9. Label every forced fit.** Trying a fit is fine, and a forced fit is never passed off as a result (Brennan, Dec 1:
"we're just trying to see how things fit, not trying to fit them... Sometimes you just have to try to fit them and then
see where it doesn't fit"). When a parameter, piece or form is chosen to match a target instead of derived, the page is
flagged **forced fit** on the tree and the claim in the `forced-fit` column of the claims table, each saying what was
tuned, against what, and where it broke ([docs/TREE.md](docs/TREE.md)).

See [CONTRIBUTING.md](CONTRIBUTING.md) for how this applies to changes and pull requests, and [FORKING.md](docs/FORKING.md)
for forking or reusing this work.

## What this rests on

Every result here rests on one of three things, and the repo keeps each one visible.

- **Lean's three standard axioms, and nothing else.** Each theorem in the library uses at most `propext`, `Classical.choice` and `Quot.sound`, the axioms every Lean and mathlib proof uses. [ASSUMPTIONS.md](ASSUMPTIONS.md) lists which ones each theorem uses ([assumptions.csv](assumptions.csv) has the same table), including how many use none. No `sorry`, `admit`, `axiom` or `opaque` appears anywhere in the library.
- **The hypotheses written into each theorem.** A theorem that needs, say, a ≠ −1 says so in its statement. Those are conditions on the inputs, not unproved claims.
- **Numeric checks, which are evidence and not proofs.** Each topic's `checks.py` tests its claims numerically or symbolically. A passing check shows the claim held on the cases tried; only the Lean library proves anything.

The checks come in three kinds, and only the first runs on every push (Brennan, Nov 29: "I only want the tests that behave as unit tests for the framework we rely on to run on each CI build").

- **Framework checks, on every push.** The [CI build](https://github.com/BrennanRPope/root-composition/actions/workflows/ci.yml) tests the framework itself: it rebuilds the whole library and its Mathlib version and map, compiles every topic's own Lean file, fails on any `sorry` or non-standard axiom, fails if ASSUMPTIONS.md is out of date, and runs the 18 Python checks of the cube, the rungs, the dials and the circle operation listed in [tools/checks_framework.txt](tools/checks_framework.txt). A red badge at the top means something new broke the framework.
- **Research checks, started by hand.** Every other quick check tests a result built on the framework (a physics reading, a prime pattern, a new tie). They run in the [research-checks](https://github.com/BrennanRPope/root-composition/actions/workflows/research-checks.yml) workflow, from the Actions tab (Run workflow).
- **Slow numeric runs, started by hand.** The long runs listed in [tools/checks_slow.txt](tools/checks_slow.txt), each over about a minute, run in the [slow-checks](https://github.com/BrennanRPope/root-composition/actions/workflows/slow-checks.yml) workflow.

Every check script is in exactly one of the three, so none is dropped. The scripts stay in their topic folders, next to the write-ups they check; the lists say which kind each one is. `python tools/run_checks.py --framework`, `--research` or `--slow-only` runs one kind locally. See [CI-COVERAGE.md](docs/CI-COVERAGE.md) for the details.

[DEPENDENCY-MAP.md](docs/DEPENDENCY-MAP.md) shows how the results depend on each other and how each link is backed (Lean, checks, a cited theorem or prose), and scores them against 22 prerequisites any quantum-gravity answer or G dial has to meet: 4 met, 7 met only with an input put in by hand, 7 not met, 2 with no conflict, 1 out of reach of chains and 1 under pressure from data. The biggest gap is the black-hole area law S = A/(4Għ). It also flags the results held up only by prose, including the dial ledger itself.

## The idea in plain words

Ordinary arithmetic throws information away. 0 × 4 = 0 forgets the 4, and 4 / 0 is simply "undefined". This project looks for operations that keep that information, and for one simple geometric picture that ties a lot of existing math together.

**The circle operation ∘₁ (called mult-add before 1.0).** The core operation is

    a ∘₁ b = a + b + ab = (1 + a)(1 + b) − 1

Draw a unit square, stretch it by a one way and by b the other. The new area minus the old one is a + b + ab: the two edge strips (the additions, linear) plus the corner patch (the multiplication, area). Nothing is lost. Do it with three numbers and you get a cube whose pieces come in layers of 1, 3, 3, 1, which is a row of Pascal's triangle. That "circle-operation cube" is the main foothold.

**Rungs, fused.** The shift x ↦ 1 + x turns the circle operation into ordinary multiplication and back. Conjugating any rung of the hyperoperation ladder (adding, multiplying, powers, and so on) by that shift gives its fused version, so every rung gets a circle-operation twin, with inverses that map back to the standard ring. This holds for every rung at once, and the laws each rung keeps or loses are proved rung by rung ([hyperoperation ladder](topics/0__trunk/0_2_1__hyperoperation-ladder/)). The fractional "rung heights" elsewhere in the repo are a different, commutative ladder that meets this one only at the circle operation.

**Numbers as structures.** In this view a number carries dimensions: additions are linear pieces, multiplications are areas, higher orders are higher-dimensional corners. Curves come in through i, which turns the picture into a helix.

**The big goal.** An "upgrade" of the standard ring where calculus falls out, and a common language in which different departments of math and physics can be seen through the same lens. The aim is not to solve famous open problems, but to see how each one looks from this angle.

**The rule.** An outcome only counts when it is geometric, with a geometric underpinning we are sure of before calling it good. Pictures are how the proofs are understood.

**Honesty note.** Each piece found so far matches known mathematics (formal group laws, jet and dual numbers, Clifford algebra, K-theory, the Hirota form of KdV solitons, and more). The possibly new part is the single geometric picture that unifies them. The write-ups say which is which.

## Where it unifies

It's easy to get stuck in one corner of mathematics and miss the forest for the trees. The point of the circle-operation box is that one shape shows up in areas that are usually kept apart. Stretch a unit square by a one way and b the other: the new area is (1 + a)(1 + b), and the part beyond the old square is a + b + ab. With n numbers the box has one corner piece for every subset of them, and a dial k can weigh the corner: a + b + k·ab.

![The circle-operation box in the middle, with counting, primes, probability, special relativity, general relativity and topology hanging off it](docs/where-it-unifies.svg)

The table adds two areas that came in after the picture was drawn: electromagnetism and Clifford algebra.

| Area | What the box says there | Already known as | Folder |
|---|---|---|---|
| Counting and power sets | Multiplying out ∏(1 + tₓ) gives one term per subset; all dials at 1 give the 2ⁿ subsets, and two random subsets joined have odds t ∘₁ s. | The multilinear expansion; p-biased product measures | [`fractional-powerset-dials`](topics/1__dials/1_4_6__fractional-powerset-dials/) |
| Primes and zeta functions | Put dial p⁻ˢ on each prime: subsets of primes are the squarefree numbers, so ∏(1 + p⁻ˢ) = ζ(s)/ζ(2s), and turning the dial k gives ∏(1 − k·p⁻ˢ)^(−1/k), which is ζ(s) itself at k = 1. On the Riemann hypothesis (DRAFT), the rounds and side studies so far each restate it in a known form or reduce it to the same open step, the nearest being one exact target nobody has built (a family of ferromagnetic systems carrying the primon gas down to σ = ½); the whole story starts at [`topics/6__big-problems/6_1_1__riemann/`](topics/6__big-problems/6_1_1__riemann/README.md). | Euler products; the fermionic and bosonic primon gases (Julia 1990, Spector 1990); Laguerre, de Bruijn–Newman, Li's criterion, Weil; Bohr–Jessen | [`dial-survey`](topics/1__dials/1_1_4__dial-survey/), [`riemann`](topics/6__big-problems/6_1_1__riemann/README.md), [`round3`](topics/6__big-problems/6_1_1__riemann/6_1_1_2__round3/README.md), [`round4`](topics/6__big-problems/6_1_1__riemann/6_1_1_3__round4/README.md), [`round5`](topics/6__big-problems/6_1_1__riemann/6_1_1_4__round5/README.md), [`round6`](topics/6__big-problems/6_1_1__riemann/6_1_1_5__round6/README.md), [`round7`](topics/6__big-problems/6_1_1__riemann/6_1_1_6__round7/README.md), [`round8`](topics/6__big-problems/6_1_1__riemann/6_1_1_7__round8/README.md), [`round9`](topics/6__big-problems/6_1_1__riemann/6_1_1_8__round9/README.md), [`round10`](topics/6__big-problems/6_1_1__riemann/6_1_1_14__round10/README.md), [`known-tools`](topics/6__big-problems/6_1_1__riemann/6_1_1_10__known-tools/README.md), [`spin-orbit`](topics/6__big-problems/6_1_1__riemann/6_1_1_15__spin-orbit/README.md), [`potential`](topics/6__big-problems/6_1_1__riemann/6_1_1_12__potential/README.md), [`pressure-blowup-twist`](topics/6__big-problems/6_1_1__riemann/6_1_1_13__pressure-blowup-twist/README.md), [`physical-model`](topics/6__big-problems/6_1_1__riemann/6_1_1_11__physical-model/README.md), [`dial-wick`](topics/6__big-problems/6_1_1__riemann/6_1_1_19__dial-wick/README.md), [`spin-build`](topics/6__big-problems/6_1_1__riemann/6_1_1_26__spin-build/README.md), [`unified-hypothesis`](topics/6__big-problems/6_1_1__riemann/6_1_1_28__unified-hypothesis/README.md), [`riemann-neighbours`](topics/6__big-problems/6_1_2__riemann-neighbours/README.md), [`tunnelling`](topics/3__quantum/3_5_3__tunnelling/README.md) |
| Probability and measure | k = −1 is "A or B" for independent events, p + q − pq. Sugeno's λ-measure is the dial with k = λ, and α-determinantal point processes are the dial with k = α (fermions −1, Poisson 0, bosons 1). | Sugeno 1974; Shirai and Takahashi 2003 | [`measure-probability`](topics/7__pure-math/7_2_7__measure-probability/), [`dial-point-processes`](topics/5__fields/5_2_4__dial-point-processes/) |
| Electromagnetism | The wave equation keeps its form under a dial boost only at d = −1/c², so light sets the dial (c²ε₀μ₀ = 1). A boost scales the light-line parts of E and B by D and 1/D, and D² − 1 composes by the circle operation. The phase around a loop is charge times flux, the same "loop turn = curvature × area" rule gravity follows. No new prediction. | Maxwell; Lorentz invariance of light; Aharonov–Bohm; Hestenes 1966 (∇F = J) | [`electromagnetism`](topics/5__fields/5_1_1__electromagnetism/) ([page](topics/5__fields/5_1_1__electromagnetism/README.md)) |
| Special relativity | Velocity addition is the circle operation in d = 2u/(1 − u). Then 1 + d is the Doppler factor squared, and the rapidity ½·log(1 + d) simply adds. | Rapidities add; Doppler factors multiply | [`relativity`](topics/4__gravity/4_1_1__relativity/) |
| General relativity | In the "river" picture of a black hole, one boost stretches clocks and radial rulers by circle inverses: (−g_tt − 1) ∘₁ (g_rr − 1) = 0. That's why time and space bend equally and light bends twice Newton's angle. | Painlevé 1921, Gullstrand 1922; Hamilton and Lisle's river model, 2008 | [`general-relativity`](topics/4__gravity/4_2_1__general-relativity/) |
| Composition laws | Every law (a + b + k·ab)/(1 − d·ab) is a point on one plane, and k itself is a choice of units (only its sign survives rescaling). Tsallis' q-algebra is the dial with Tsallis index q_T = 1 − k. | One-parameter Möbius groups (Lie, Klein); Tsallis 1988 | [`landscape`](topics/0__trunk/0_4_1__landscape/), [`dial-survey`](topics/1__dials/1_1_4__dial-survey/) |
| Clifford algebra | The circle operation's dial is the light-cone (null) element of the split-complex numbers. With vectors as inputs, x ∘₁ y = x + y + x·y + x∧y stays associative, and x ∘₁ y − y ∘₁ x is exactly twice the wedge product. Of 16 pieces of Clifford's work, 12 have exact analogs, 2 partial, 1 only by transfer, and 1 none (his 1878 theorem on special divisors). | The geometric product (Clifford, Grassmann) | [`clifford`](topics/7__pure-math/7_1_4__clifford/) |
| Topology | The Todd genus composes by the circle operation, the signature by velocity addition, and all of Hirzebruch's χ_y genera lie on one straight line of the plane. | Hirzebruch's genera | [`landscape`](topics/0__trunk/0_4_1__landscape/) |
| Shapes and polytopes | One roundness dial p covers every polytope, not just the cube: aimed at a polytope's faces, it gives a ball at p = 2 and the exact shape at p = ∞. Wythoff depth is not a new dial: it is a Minkowski sum of the corner shapes weighted by odds (Kostant; Postnikov). | ℓp slices, the Dikin ellipsoid, Wythoff's construction | [`shape-dials`](topics/2__shapes/2_2_4__shape-dials/README.md) |

Every link in this table is known mathematics. What the box adds is one shape that holds them all, so a fact in one row suggests where to look in another. No new theorem is claimed here.

## What's here that could help mathematicians

These are the pieces most worth a working mathematician's time. The bar is strict: an item is here only if it gives something usable (a formal check, a sharp open question, a measurable number, a negative result that saves effort, or a lookup tool). Pure re-derivations of known math are left out; INDEX.md has those.

Each entry says how solid it is (**proved in Lean**, **exact computation**, **numerical**, **open**) and how new it is. "Not found in the literature" means the write-up's own search, plus a spot check on Nov 25, 2026, found nothing; it is not a guarantee. Where the result is known, the entry says so and names the source.

### Questions worth a mathematician's attention

1. **A fractional power set needs the absence of choice.** With choice there is no "dial" of power sets: the iterated halves P^(1/2), P^(1/4), P^(1/8), … would have to shrink forever, and well-ordered sizes can't. Any monotone half power set must land strictly between κ and 2^κ; where 2^κ = κ⁺⁺ everywhere (consistent, Merimovich 2007) the plain successor is one, and odd gaps have none. Without choice the obstruction disappears (Karagila 2014: decreasing chains of sizes are consistent even with DC_κ), and we found no result building the dial or ruling it out. *Why care:* a crisp ZF question with a concrete line of attack: a permutation model from a group whose orbit counts grow like e^(c√n). *Status:* with choice, proved (Lean, on a well-ordered scale; 11 theorems); without choice, open. A half step can't be a functor on all sets either: no H has H∘H ≅ P, already at sizes 0, 1, 2 (`OrderDial.no_functor_half`), so the choice-free question must leave out finite sets or functoriality. *New?* The no-dial argument and the strictly-between bound are short and elementary, but not found stated anywhere. [`topics/1__dials/1_4_5__fractional-powerset/`](topics/1__dials/1_4_5__fractional-powerset/)

2. **Is there a category of signed objects whose product is a + b − ab?** The circle operation itself has an honest set model: in the category of partial functions, A ∘₁ B is the categorical product, with (1 + a)(1 + b) − 1 elements. Negative dial values (k = −1 is "OR", k = −2 is "XOR") have only Euler-characteristic models. Whether some category of signed or virtual objects has the k = −1 operation as its categorical product is open as far as we know. *Status:* open. [`topics/7__pure-math/7_1_5__category-theory/`](topics/7__pure-math/7_1_5__category-theory/)

### Tools you can use now

3. **A machine-checked library of the a + b + k·ab family.** 4,003 theorems in 186 modules, all compiling in core Lean 4 (no mathlib), none using `sorry`, each using only Lean's three standard axioms. It formalizes, among others: Sugeno λ-measures, Tsallis q-algebra, the void and variance laws of α-determinantal point processes, the diamond hierarchical lattice map, Lee–Yang ring zeros, and the bookkeeping of the Fermat proof. A Mathlib version of the original 62 modules is in [`lean-library-mathlib/`](lean-library-mathlib/PORT-NOTES.md), built by CI on every push; a side-by-side reading of all 1,750 ported theorems found 4 real changes, all small helper lemmas. A second Mathlib folder, [`topics/9__reviews/9_1_4__mathlib-map/`](topics/9__reviews/9_1_4__mathlib-map/README.md), links the core library to Mathlib's own ring theory: the operation at k = 1 is Mathlib's circle operation (`PreQuasiregular`, which about 1,550 Mathlib theorems build on), every invertible dial gives the same monoid, the walls an element meets as k turns sit at k = −1/λ for λ in its quasispectrum, and the Jacobson radical is exactly the elements that never meet a wall at any dial (19 theorems, no `sorry`, built by CI). The ring theory is known (the Jacobson radical by quasiregularity is textbook); the links in Lean are new. *Status:* proved in Lean. *New?* The formal checks are new; most of the statements are known mathematics. [`lean-library/`](lean-library/README.md), [`topics/9__reviews/9_1_6__mathlib-port-check/`](topics/9__reviews/9_1_6__mathlib-port-check/README.md)

4. **A map of one-parameter composition laws.** Every law (a + b + k·ab) / (1 − d·ab) is a point (k, d) on one plane, and the parabola k² = 4d splits it into three regions: two real walls (saturation, like velocity addition), one double wall (addition in disguise), no real wall (turning, like tan addition). The shape number s = k²/(k² − 4d) says which fractional rung a law looks like. More than 44 laws from the other topics are placed; four empty spots turn out to hold known laws (logistic growth and Kalman variance, the Riccati log-slope of a wave, and Hirzebruch's χ_y genus among them) and one spot is provably empty. *Why care:* read off a law's walls and the coordinate that turns it into plain addition at a glance. *Status:* 65 exact and numeric checks, 27 theorems in Lean. *New?* No: the plane is exactly Coleman and McGuinness's 1991 classification of rational formal group laws (split by k² − 4d), and the three kinds go back to Lie and Klein's one-parameter Möbius groups. What the map adds is the picture and the 44 placed laws. [`topics/0__trunk/0_4_1__landscape/`](topics/0__trunk/0_4_1__landscape/)

5. **A proved map of where the circle operation sits in gravity.** The circle operation's own rules build one fixed curvature (relativity's velocity space), and a dial that varies only by place can give any curvature in 2D but not in 3D or 4D, where Schur's theorem forces it to be constant. The smallest addition that works is a dial on each pair of directions, which is exactly a metric. With it, all four classical routes to Einstein's equations go through: Jacobson's heat flow across horizons (where the circle operation supplies the most: area bookkeeping and focusing), teleparallel gravity, Lovelock's uniqueness and Deser's bootstrap. The river picture of a black hole is exactly a teleparallel frame, its torsion is the river's velocity gradient, and moving mass makes the river swirl. A one-number dial, the sombrero included, gives only Nordström's scalar gravity, which bends no light and is ruled out. *Status:* 65 checks pass, 22 theorems in Lean. *New?* Every bridge is known physics (Jacobson 1995, TEGR, Lovelock 1971, Deser 1970, Freund–Nambu 1968); the circle-operation reading of each, and the exact point where the metric has to come in, are ours. It gives no new prediction: every route with the direction dial is general relativity exactly. [`topics/4__gravity/4_2_2__gr-bridges/`](topics/4__gravity/4_2_2__gr-bridges/), [page](topics/4__gravity/4_2_2__gr-bridges/README.md)

6. **A template for formalizing a proof's architecture.** Fermat's Last Theorem laid out as a map of where each would-be counterexample dies, with the deep inputs (Wiles, Ribet, Mazur, the genus step) as named hypotheses: 24 Lean theorems show FLT follows from exactly those. *Why care:* a pattern for formalizing famous results top-down before the hard parts exist in a library. *Status:* proved in Lean, conditional on the named inputs. *New?* The method, not the mathematics. [`topics/6__big-problems/6_5_3__fermat-counterexample-map/`](topics/6__big-problems/6_5_3__fermat-counterexample-map/)

7. **Closed forms for the diamond hierarchical lattice.** Writing the fixed points of the Potts diamond map as t = 1/y with Q = (y − 1)²(y + 1) gives the slope at every fixed point as (2y/(y + 1))², so the exponent is ν = ln 2 / (2 ln(2/(1 + t*))), with exact values at Q = 1 (golden ratio), Q = 2 (tribonacci), 32/27, 3, 16, 45. *Status:* exact computation (70 checks), 48 theorems in Lean. *New?* The fixed-point cubic and the closed forms at Q = 1, 3, 16 are in Chang, Roeder and Shrock (2020); the y-parametrization and the slope formula were not found written (elementary). [`topics/5__fields/5_2_5__diamond-lattice/`](topics/5__fields/5_2_5__diamond-lattice/)

### Negative results that save effort

8. **Elliptic near misses.** Two irrational rungs, s = (125 ± √11665)/90 ≈ 0.189 and 2.589, are copied by a genuine elliptic formal group through degree 7 and then fail at degree 8; no rung other than addition and multiplication matches to all orders. *Status:* exact computation. [`topics/7__pure-math/7_4_2__elliptic/`](topics/7__pure-math/7_4_2__elliptic/)

9. **Beraha numbers do not organize the laws.** Of 85 placed laws, none sits at the non-integer colour-count values k = 1 + 2cos(2π/n); the three hits are all at k = 2, and whole numbers do as well as the Beraha values. On the diamond lattice, ν(Q) is smooth through every Beraha value. *Status:* numerical, with the integer facts in Lean. [`topics/5__fields/5_2_3__lee-yang/`](topics/5__fields/5_2_3__lee-yang/), [`topics/5__fields/5_2_5__diamond-lattice/`](topics/5__fields/5_2_5__diamond-lattice/)

10. **Proving through the circle operation does not make proofs shorter.** Six known results (subset expansion, inclusion–exclusion, the signed corner count of a cube, the binomial theorem, the geometric series and tangent addition) were each proved three ways against Mathlib: Mathlib's own proof, through the circle operation, and a control with the same proof plan and the operation taken out. The operation route never beat the control on any yardstick; Mathlib's proof was the shortest every time, and dependency depth was about the same for all three. Where the operation route beat Mathlib, the saving came from the textbook proof plan, not the operation. ([write-up](topics/9__reviews/9_2_3__proof-complexity/README.md))

11. **Gram's law can't detect zeros off the line.** On the twisted halves of the square torus's spectral zeta, every zero is off the line, yet the half that keeps the twist's flipped tones passes Gram's test more often (74%) than the torus with every zero on the line (56%), and the other half less often (46%). The pass rate follows the first Dirichlet coefficient: the mean Gram value is exactly 8, 3 and 5. Only the prime count tells them apart, and that is von Koch's equivalence. *Status:* numeric, 18 checks, to height 2000. *New?* The mean values 3 and 5 are a short consequence of Titchmarsh's and Weishäupl's mean-value theorems; not found stated. [`topics/6__big-problems/6_1_1__riemann/6_1_1_9__klein-gram/`](topics/6__big-problems/6_1_1__riemann/6_1_1_9__klein-gram/)

12. **A three-body orbit's word does not fix its mean index.** For Li and Liao's equal-mass orbits, the mean Conley–Zehnder index (index gained per lap) grows about 1.13 per letter, but letters, reversals or a price per run predict it only to about 4% on held-out orbits (a typical miss of 3.4 on values up to 270), against 0.28% for the period from the same runs. On the 71 stable orbits the prediction of its fractional part, which carries the multiplier angles, is no better than a blind guess. *Status:* numerical, 570 of 692 orbits checked against the exact fractional part. [`topics/6__big-problems/6_4_4__three-body-conley/`](topics/6__big-problems/6_4_4__three-body-conley/)

13. **The Cayley map's miss on SU(3) is the cubic Casimir.** (1 + kA)(1 − kA)⁻¹ on su(3) lands in U(3) with det phase exactly −2·atan(k³ det H / (1 + k² tr H²/2)), A = iH, so it stays in SU(3) only on the cone det H = 0; SU(2) never misses because it has no d-symbol. *Open:* is Lemire–Popov–Reichstein's equivariant Cayley map for SL₃ this map with a correction cancelling det H? *Status:* exact identity, 23 numeric checks. *New?* Elementary; not found stated. [`topics/0__trunk/0_4_5__law-across-lie-families/0_4_5_1__su3/`](topics/0__trunk/0_4_5__law-across-lie-families/0_4_5_1__su3/)

### Known results, usefully reframed

Known mathematics, but the one-picture reading may help someone teaching or connecting fields. No novelty is claimed.

- **The hyperoperation ladder's laws, for every rung (proved in Lean; each fact elementary, the complete formal statement ours).** Commutative and associative exactly at addition and multiplication, an identity only at multiplication, and rung n + 1 distributes over rung n on the left exactly up to multiplication over addition, on the right exactly up to powers over multiplication. The giant rungs, whose values cannot be computed, are settled by remainders mod 7. Stated for Goodstein's ladder read through x ↦ 1 + x. [`topics/0__trunk/0_2_1__hyperoperation-ladder/`](topics/0__trunk/0_2_1__hyperoperation-ladder/)
- **Sugeno's λ-measure is the dial**, and the existence rule for α-determinantal point processes (Shirai–Takahashi; Maunoury) is the same "wall off the range" rule: P(no point) = (1 + k·(μ₁ ∘ₖ μ₂ ∘ₖ …))^(−1/k), where ∘ₖ is a + b + k·ab and μᵢ are the kernel's eigenvalues, with the variance a straight line in k. 40 Lean theorems, 101 checks. [`topics/5__fields/5_2_4__dial-point-processes/`](topics/5__fields/5_2_4__dial-point-processes/), [`topics/7__pure-math/7_2_7__measure-probability/`](topics/7__pure-math/7_2_7__measure-probability/)
- **The half power set under joining** is unique: dial √2 − 1 on every element (odds of inclusion), with a mirror twin √2 + 1 under complement; on the primes every reasonable half gives growth X/√(log X) (Selberg–Delange). 48 Lean theorems. [`topics/1__dials/1_4_6__fractional-powerset-dials/`](topics/1__dials/1_4_6__fractional-powerset-dials/)
- **One family of prime products from fermions to bosons:** ∏_p (1 − k·p^(−s))^(−1/k) gives ζ(s)/ζ(2s) at k = −1 and ζ(s) at k = 1, factors into zeta values with necklace-count exponents, and has its natural boundary at Re s = 0 exactly when k ≠ ±1 (Dahlquist 1952; k = 0 is Landau–Walfisz 1920). [`topics/1__dials/1_1_4__dial-survey/`](topics/1__dials/1_1_4__dial-survey/)
- **Entropy of affine branches from their shared centres (counting known: Cartier–Foata; the affine statement not found in print).** Affine maps commute exactly when they share a centre, so a family of branches is a trace monoid and its entropy is log of 1 over the smallest root of 1 + Σ[(1 − t)^m − 1], one term per centre class: φ² for three maps with two sharing, 2 + √2 for two pairs. Holds when composites don't collide by accident (checked exactly for small slopes; fails at slopes 1/2, 1/3, 1/5). [`topics/1__dials/1_6_4__chaos-composition/`](topics/1__dials/1_6_4__chaos-composition/)
- **Asano's proof of Lee–Yang as union-find (Lee–Yang 1952, Asano 1970 known; the union-find reading ours).** Build any graph's gas from loose edges by union steps; on the dial gas every stage keeps its zeros on |w| = 1 exactly when k ≥ 1, the order of unions never matters, and only products and attractive unions (not sums) are allowed moves. [`topics/1__dials/1_6_5__union-find/`](topics/1__dials/1_6_5__union-find/)
- **Squaring under the dial law is Newton's method (the group-law statement not found in print; likely folklore).** With x = 1/y, x ∘ x = (2x + kx²)/(1 − dx²) is Newton's method on y² + ky + d, and the m-fold power is König's root-finder of order m, so every (k, d) is a root-finder for its own dial polynomial 1 + kx + dx²; velocity addition is Newton finding c. On RP¹ the sign of Δ = k² − 4d switches the entropy between log 2 and 0. Related: a real polynomial with r distinct real roots has a Newton map of circle degree 2 − r (two lines from Lefschetz; not found stated). DRAFT. [`topics/1__dials/1_8_2__entropy-topology/`](topics/1__dials/1_8_2__entropy-topology/)
- **The law's three moves on phase space are three integrators (all known; the one-dial reading not found stated).** On the symplectic family the bare slope I + kA is explicit Euler, whose energy leak per step is exactly the slope's area miss k²·det A; the law's undo is implicit Euler; and the law's composite of the two, the Cayley transform, is the implicit midpoint rule, which keeps area and energy exactly. Its wall is the midpoint step breaking at h = 2/λ. On Heisenberg matrices the law's k is the size of ħ. 36 checks. [`topics/0__trunk/0_4_5__law-across-lie-families/0_4_5_2__symplectic/`](topics/0__trunk/0_4_5__law-across-lie-families/0_4_5_2__symplectic/)
- **Union-closed sets sit on the law's dial (Frankl 1979, Gilmer 2022 and followers known; the dial reading ours).** On 0/1 bits the law stays a bit only at k = −1 (union) and k = −2 (symmetric difference). At k = −2 the union-closed question is solved, every point in exactly half the members or none; at k = −1 it is Frankl's open conjecture. The entropy method's (3 − √5)/2 barrier is the k = −1 equation p ∘ p = 1 − p, where the squared lift (1 − p)² meets p and the lift is 1/φ. It explains the barrier and does not move it (best bound 0.38289, Costa and Sadhu 2026). The same page ranks twenty medium problems and real-world uses by fit and tries four. [`topics/6__big-problems/6_8__medium-problems-and-uses/`](topics/6__big-problems/6_8__medium-problems-and-uses/)
- **Signature 3 + 1 as the one single complex dial (Cartan's classification and so(3, 1) ≅ sl(2, C) known; the dial statement and the bound ours).** Among all so(p, q), only so(3, 1) has a centroid holding an i, so only 3 + 1 spacetime has a rotation-and-boost algebra that is one complex dial; on one axis rotations are the law at dial 2i and boosts at dial 2. What forces a single dial is narrowed on the child page 4.5.5.1 to three requirements, each with a picture: the motions keeping an axis compose by one law (caps space at three directions, since SO(d − 1) commutes only for d ≤ 3), one wall (one time direction), and a turn about the axis (spin ½); only complex numbers pass, and none of the three is derived from the law. On the same page, a useful negative: Penrose's spin-network chances are exact 3D triangles with lengths j + ½ at every spin, but no length unit comes out. Checked (13 checks, 6 Lean identities). [`topics/4__gravity/4_5_5__spin-networks/`](topics/4__gravity/4_5_5__spin-networks/)
- **A graphics fluid is Navier–Stokes with the grain as a viscosity, measured (Stam 1999, semi-Lagrangian damping, implicit LES and Farge–Schneider's coherent split known; the numbers and the dial reading ours).** Stam's stable fluids on Burgers is exact Cole–Hopf at ν + C·U·h to 1.1% (C = 0.17 to 0.33); in 2D energy asks about twice the viscosity shapes ask; the graphics error is 3 to 17× its grid's own cut; and with no viscosity each setting's back-to-start error is ordered by what it drops (exact 2×10⁻⁸, coherent split 0.6%, graphics 26 to 40%); across 27 filter settings on two flows that error is the drops added like spreads, √(Σ dₙ²), within a factor of 2 ([6.2.9.1](topics/6__big-problems/6_2_9__granularity-dial/6_2_9_1__arrow-from-drops/)), a 2D rule only: in 3D turbulence the flow stretches what is dropped, and the drops grown by that stretch predict the miss instead, within 2.2× ([6.2.9.1.1](topics/6__big-problems/6_2_9__granularity-dial/6_2_9_1__arrow-from-drops/6_2_9_1_1__in-3d/)); refined from 32² to 768², the graphics fluid closes on Navier–Stokes smoothly, with no kink or floor ([6.2.9.2](topics/6__big-problems/6_2_9__granularity-dial/6_2_9_2__refine-to-ns/)). **Numerical.** [`topics/6__big-problems/6_2_9__granularity-dial/`](topics/6__big-problems/6_2_9__granularity-dial/)
- **A writer of the log would hide its order and its cost (Rideout–Sorkin covariance, Landauer, Bell and Toner–Bacon known; the scorecard and the one-property reading ours).** The scalar law commutes, so every birth order of a causal set writes the same field (the matrix law's order shows), and composing loses records only at the wall, so Landauer heat lands only there; a deterministic writer reaches Bell's odds only with a write outside its cone, which can't signal or show its order. Proved in Lean (7 theorems), 8 checks. [`topics/4__gravity/4_4__time-study/4_4_26__writer-signatures/`](topics/4__gravity/4_4__time-study/4_4_26__writer-signatures/)
- **The log's writer can't be quantum and hidden, and the future's lean is readable only in hindsight (Bell, Toner–Bacon, Bancal et al. 2012, Hall 2010 and weak values known; the log's zero-bit and horizon results ours).** A hidden writer's finite-speed bit shows its speed (CHSH falls from 2√2 to 2 as detectors move apart); writing the future costs 0.046 bits of the later settings, and the law's log from a typical start gives exactly 0 between a source and far settings whose past cones overlap. No-signalling holds at every edge tried; a reader of the log sees exactly h writes ahead, then nothing. 7 checks. [`topics/4__gravity/4_4__time-study/4_4_26__writer-signatures/4_4_26_1__hidden-order-bell/`](topics/4__gravity/4_4__time-study/4_4_26__writer-signatures/4_4_26_1__hidden-order-bell/)
- **The self-writing log on random cells: exact undo survives, waves don't (causal-set sprinkling and nonlocal wave operators known; the log's version ours).** On a 1+1 sprinkling, making every small diamond obey the law freezes the log, and writing each cell from its smallest diamond can't run backward; a one-to-one pairing of diamonds undoes exactly and picks no frame, but some cells need values from outside (27% at 1600 cells, falling) and a log started from a wave drifts away faster with more cells. A measured negative for local rules, matching causal-set theory's need for nonlocal wave operators. 7 checks. [`topics/4__gravity/4_4__time-study/4_4_27__random-cells/`](topics/4__gravity/4_4__time-study/4_4_27__random-cells/)
- **Collapse as a write in the log: the bookkeeping fits, the energy needs a payer (decoherence, consistent histories, Sorkin's quantum measure, the WAY theorem, GRW and Diósi–Penrose known; the reading through the law's lift and the log ours).** Feynman's e^{iS/ħ} is the law's lift at k = i with the action as its flat coordinate (C61); summing only the paths through what the log has written gives collapse-then-evolve odds exactly; an exactly energy-balanced write of a reading that doesn't commute with energy errs 1/M with a flat M-level reservoir, ~1/M² at best, always with none; GRW heats with no payer, a scattered partner pays to 10⁻¹⁵ (C60). Useful negative: the law adds no new physics to collapse; outcome and timing stay outside. Open: does the log's cell give Diósi–Penrose's ħ/E_G clock? Checked, not proved. [4.4.28](topics/4__gravity/4_4__time-study/4_4_28__collapse-as-write/)
- **Penrose's gravity clock fits the log's cell only as a rewriting, and the mass can't sit on one cell (Diósi–Penrose and the Gran Sasso bound known; the cell reading and the bound ours).** τ = ħ/E_G is one write per 8π of squared clock-slope mismatch per Planck cell per tick, but a Planck-cell mass smear heats matter 10⁷⁴ above Donadi et al. 2021's bound, and a plain cell count is blind to mass (C64). Useful negative for any cell-level collapse rule. Checked, not proved. [4.4.28.1](topics/4__gravity/4_4__time-study/4_4_28__collapse-as-write/4_4_28_1__cell-clock-helix/)
- **Wick rotation is a change of units by i:** it moves a law from (k, d) to (i·k, −d), turning thermal tanh addition into quantum tan addition. [`topics/5__fields/5_2_1__thermodynamics/`](topics/5__fields/5_2_1__thermodynamics/)
- **Electromagnetism sets the dial at d = −1/c².** The wave equation survives a dial boost only there; E and B ride the boost along the light lines (scaled by the Doppler factor D and 1/D, with D² − 1 composing by the circle operation); the loop phase follows gravity's loop rule, charge × flux. EM is linear and gravity is not because gauge phases commute and boosts don't. No new prediction. 41 Lean theorems, 49 checks. [`topics/5__fields/5_1_1__electromagnetism/`](topics/5__fields/5_1_1__electromagnetism/), [page](topics/5__fields/5_1_1__electromagnetism/README.md)
- **In Schwarzschild, the clock and radial-ruler deficits are circle inverses,** (−g_tt − 1) ∘₁ (g_rr − 1) = 0, from one boost through the Painlevé–Gullstrand "river"; it shows at a glance why light bends twice the Newtonian amount. [`topics/4__gravity/4_2_1__general-relativity/`](topics/4__gravity/4_2_1__general-relativity/)

## Lean

All the Lean proofs are gathered in [`lean-library/`](lean-library/README.md): one shared library built on a single base of circle-operation laws. As of Nov 29, 2026 it holds 4,003 theorems in 186 modules ([ASSUMPTIONS.md](ASSUMPTIONS.md) keeps the current count), every one compiling with **core Lean 4 only** (no mathlib), none using `sorry`, and each using only Lean's three standard axioms. `lean-library/THEOREMS.md` lists them all; `bash lean-library/build.sh` rebuilds and re-checks them ([setup](docs/SETUP.md#3-the-lean-library)).

Some topic folders also keep the original Lean file they were first written in. The one file that imports mathlib, `topics/2__shapes/2_1_1__tesseract/TesseractCoords.lean`, writes the circle operation as `◯` (typed \bigcirc and scoped to `CircleOp`, since mathlib already uses `⊞` for biproducts). It compiled cleanly against mathlib v4.37.0-rc1 before the 1.0 rename (checked on Brennan's Mac Studio, Nov 25, 2026), and CI now builds the renamed file on every push. A Mathlib version of the library's first 62 modules lives in [`lean-library-mathlib/`](lean-library-mathlib/PORT-NOTES.md), together with the proof-complexity study; CI builds it on every push with Mathlib's prebuilt cache and checks it for `sorry` and non-standard axioms the same way.

## Releases

Releases are made automatically. To cut one, add a `## vX.Y.Z` section to [CHANGELOG.md](CHANGELOG.md), set the same number in [VERSION](VERSION) and in `version:` in [CITATION.cff](CITATION.cff), and push to main. The release workflow then tags it and publishes the GitHub release, and Zenodo archives that snapshot under a new permanent DOI. Pushes that leave VERSION unchanged make no release. The [version history](CHANGELOG.md#version-history) at the top of CHANGELOG.md lists every release with its DOI; once Zenodo mints a new one, add it there.

## Credits

**The tricks come from other people.** The ones this repo leans on most: the circle operation of ring theory and the Jacobson radical; Goodstein's hyperoperation ladder (1947); Cole (1951) and Hopf (1950) for the log move that linearises Burgers' equation; Coleman and McGuinness (1991) for the plane of composition laws; Sugeno (1974), Tsallis (1988) and Shirai and Takahashi (2003) for the probability dials; Lee and Yang (1952) and Asano (1970); Rota (1964) for the Boolean lattice; Moran (1946) for fractal dimension; Mayer (1991) for the Gauss-map transfer operator; Jacobson (1995), Lovelock (1971) and Deser (1970) for routes to Einstein's equations; Painlevé (1921), Gullstrand (1922) and Hamilton and Lisle (2008) for the river picture; Newman and Janis (1965); Gaveau, Jacobson, Kac and Schulman (1984); and Turaev and Viro. Each write-up cites its sources, and [the running tally](docs/KNOWN-VS-NEW.md) sorts what is known from what is ours.

**Community tools.** The proofs are checked by [Lean 4](https://lean-lang.org/), and the Mathlib folders build on [Mathlib](https://github.com/leanprover-community/mathlib4) and borrow from Buzzard's Lean FLT project where noted. The checks use NumPy, SciPy, SymPy and mpmath.

**What this repo adds.** One law and its dials, gathered in one place, with Lean proofs and framework checks of the law itself, and a record of which known results it reaches.

**Brennan Pope** came up with the circle-operation picture and the idea of one standard toolkit, set the questions, chose what to pursue, and reviewed every result. He is the author.

**Built with Claude, Anthropic's AI, as a working partner.** Claude wrote nearly all of the Lean proofs and framework checks and ran the tests. Brennan set the questions, chose what to pursue, and reviewed every result.

## License

Copyright 2026 Brennan Pope.

- **Code** (the Lean library and every `.lean` file, the Python checks and scripts, and the page-building code) is under the [Apache License 2.0](LICENSE).
- **Everything else** (the write-ups, READMEs, notes, pages, figures and the data we generated) is under [Creative Commons Attribution 4.0 International](LICENSE-docs) (CC BY 4.0): share and adapt it freely, with credit.
- Outside data copied in for checks, such as the Pantheon+ supernova tables, keeps its own source's terms.

## Where to look

- [INDEX.md](INDEX.md) lists every page as a tree, with its folder and its published page. The law is the trunk,
  [0](topics/0__trunk/), and there are nine main branches: [1 dials](topics/1__dials/), [2 shapes](topics/2__shapes/),
  [3 quantum](topics/3__quantum/), [4 gravity, spacetime and time](topics/4__gravity/),
  [5 fields, matter, heat and flow](topics/5__fields/), [6 big open problems](topics/6__big-problems/) (Riemann,
  Navier–Stokes, Yang–Mills, three bodies), [7 pure-math branches](topics/7__pure-math/),
  [8 applied fields](topics/8__applied/) (chemistry, biology, economics, engineering) and
  [9 tools, maps and reviews](topics/9__reviews/) (the Lean library, audits, naming, Mathlib). Every page carries a
  code and a status mark ([docs/TREE.md](docs/TREE.md)). Glossaries, ledgers and plans are in [docs/](docs/).
- [SETUP.md](docs/SETUP.md) says how to install what the checks need and run them, and [CONTRIBUTING.md](CONTRIBUTING.md) how to add to the project. [GOVERNANCE.md](docs/GOVERNANCE.md) says who decides what.
- [IN-PROGRESS.md](docs/IN-PROGRESS.md) is a historical log of how the repo was first assembled.
- [DATA.md](docs/DATA.md) lists the large files left out and where they came from.
- [CI-COVERAGE.md](docs/CI-COVERAGE.md) says what CI checks on every push and what it doesn't check yet.
- [CLAIMS.md](docs/CLAIMS.md) is the core claims table for reviewers, generated from [claims.csv](docs/claims.csv) by `tools/claims.py`, which also writes the short list [headlines.csv](docs/headlines.csv); both CSVs open in Excel. [IMPORTANCE.md](docs/IMPORTANCE.md) is the rule for the importance score each row carries beside its rung. CI runs the script to make sure every named theorem and check exists and both outputs are current.
- [INTUITIONS.md](docs/INTUITIONS.md) keeps Brennan's hunches as part of the story: each in his words, what led to it, what we tried and how it came out, misses included, and whether it was already known.
- [COVERAGE.md](docs/COVERAGE.md) is the coverage map of the law, generated by `tools/law_coverage.py`: which pieces of the law (the law, its identity and way back, the wall, the lift, the line y = mx + b, jets, the write rule, ...) the worked examples actually exercise, traced as they run like code coverage, with a heat map, a CSV and the gaps. CI keeps it current.
- [Operations catalog](topics/0__trunk/0_1_3__operations-catalog/README.md) names the moves the theory keeps using. Most are one known operation, transport of structure, done with different maps, and every dial move on the (k, d) plane comes from a slide and a rescale (known, Coleman–McGuinness 1991). Brennan picked five shorthands, all ours: ℓₖ (lift), φₖ (flip), a +⁽ˢ⁾ b (replaces B_s), fuse, and σ_c (slide). They are recorded for the 1.0 rename and not applied yet. 33 checks.

Each page folder (`topics/<branch>/<code>__<name>/`, for example `topics/3__quantum/3_3_1__born-from-law/`) usually holds the check scripts (`checks.py`), their saved output, the figure scripts and figures, any Lean proofs, and the page source (`index.html` or `page.html`).
