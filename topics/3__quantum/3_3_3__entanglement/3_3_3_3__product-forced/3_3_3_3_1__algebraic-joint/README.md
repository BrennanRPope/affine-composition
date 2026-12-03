**Tree [3.3.3.3.1-O](../../../../../docs/TREE.md)** · open · 3 Quantum › 3.3 Born rule and probability › [3.3.3 entanglement](../../README.md) › [3.3.3.3 is the product forced?](../README.md)

# No tear at the wall, in pure algebra: what the operation forces on the joint, and what it doesn't

> Brennan, Dec 3, 2026, 20:38 UTC: "Let's keep hammering away at the law from a purely mathematical approach. No
> picture", then at 20:40, on the tensor product: "I feel strongly that we should include [it] ... As well as we can."
> At 20:44: "this was one we solved partially with having 2 coordinate systems", and "each vortices would have its own
> coordinate system, and then there's not like a global one." At 20:48 he said yes to testing whether picking a frame
> moves the wall.

**Result. "No tear at the wall" does not follow from the operation, and no choice of frame or chart supplies it; but it
can be swapped for a purely algebraic reading, and with that reading adding follows for cells of every size, in Lean.**
Round 4 of [3.3.3.3](../README.md) left flagged axiom 7 resting on one reading: a cell's copy in the joint has no tear
at the wall. This page settles three things about it. (1) It is independent: a placement that multiplies, keeps numbers,
keeps every value and sends the wall to a wall still fails to add, because it tears at the wall (Lean, on integer cells;
checked on real and complex ones). (2) Frames and charts don't help: any change of frame that respects the operation
sends the wall to the wall, and there is only one wall (Lean); the second chart Brennan remembers (2.1.1) is glued by the
operation's own inverse and sees the impostor unchanged, tear and all. (3) The algebraic version works: if the joint is
built from a cell's entries by adding and multiplying only, the operation's own two moves, then multiplying and keeping
numbers force the placement to add, at any degree and any cell size (Lean). So axiom 7's flag stays, but the one reading
it rests on can now be said in algebra, and the step from it to adding is proved, where round 4's step was cited
representation theory checked only for 2 × 2 cells. **Lead: worth following.** It turns the last gap in the tensor
product into an algebraic statement about how the joint is built, the same kind of statement ("only the operation's own
moves") that flagged axiom 6 already reduces to (C104).

## The journey

**1. The impostor, in Lean.** Round 4 found its gap map for 2 × 2 complex cells, m ⊕ m̄·det m/|det m|, which needs an
absolute value core Lean doesn't have. The same trick works on real cells with the sign of the determinant instead of its
phase: P(m) = (m, s(m)·m) with s(m) = sign(det m). Lean checks, on 2 × 2 integer cells: it multiplies (`tear_mul`), so it
carries the operation on every dial through the lift (`tear_carries`); numbers stay numbers (`tear_number`); no two
values land on one copy (`tear_injective`); it scales with numbers (`tear_scale`); a wall slope goes to a wall
(`tear_wall`). And it doesn't add (`tear_not_additive`): I and diag(1, −1) add to the wall slope diag(2, 0), whose copy is
0, while their copies add to diag(0, 2). The tear itself (`tear_jump`): for every ε > 0 the copies of diag(1, ε) and
diag(1, −ε) differ by diag(2, 0), and the wall slope diag(1, 0) goes to 0. On real cells the check runs ε down to 10⁻¹²:
the jump stays exactly 2. **So no tear is real content: the operation, numbers and values kept, does not imply it.**

**2. A miss: one chart, then two.** Brennan remembered solving the wall partly with two coordinate systems. That is
[2.1.1](../../../../2__shapes/2_1_1__tesseract/README.md)'s toric charts (`ToricCharts`): the projective line is two
charts glued by x ↦ 1/x, and in the operation's coordinates (x = 1 + u) that gluing is exactly the operation's inverse,
u ↦ −u/(1 + u). The wall u = −1 is where you change charts. That gives the reason the operation needs more than one
chart: the inverse sends the wall to infinity, so for every value to have an inverse the line must gain a point at
infinity, and the result is a closed loop that no single chart covers. In the second chart y = 1/m the product is a
product again, the old wall goes off to infinity, and the old infinity, y = 0, becomes a wall that absorbs everything
(`chart_swaps_walls`). So two walls, swapped by the chart; each chart sees one.

Does the second chart rule out the impostor? No. The impostor multiplies, so it sends inverses to inverses:
M(1/m) = 1/M(m) (checked, error 10⁻¹⁴). In the second chart it is the same map, and it tears the same way at both walls.
More generally, a chart change is a smooth relabelling with a smooth inverse, and relabelling can't give a limit to
something that has none: whether a map settles at a point doesn't depend on the chart. Charts, local or global, give the
values their shape; they don't make a given map respect it. Brennan's "each vortex its own coordinate system, no global
one" is the same structure with more charts, and the same answer: charts that agree on overlaps define where smoothness
makes sense, not that the placement has it.

**3. A miss: picking a frame.** The idea put to Brennan on the call: perhaps the wall is only where one frame's
coordinates break down, like a horizon, and the right frame removes it. The algebra says no. Any change of frame that
carries the operation and reaches every value sends an element that absorbs everything to one that absorbs everything
(`wall_to_wall`), and there is only one such element (`absorbing_unique`). So every frame that respects the operation
has its wall in the same place. A change of units k ↦ k′ moves the wall's value from −1/k to −1/k′, but its slope is 0
on every dial (`units_move_wall`); that is local k's "a dial is only units" (4.4.29.37) seen from the wall. Comparing the
impostor's copies up to scale, which no choice of frame or units can affect, its copy near the wall still depends on the
direction of approach: the classes for phase 0 and phase π/2 stay 0.707 apart at t = 0.1, 10⁻⁴ and 10⁻⁸, while the
product's stay at 0. **The wall is the operation's, not a frame's.**

**4. A hit: say it in algebra.** Smoothness is analysis, and round 4 needed representation theory to use it. An algebraic
reading does the same job more simply: the joint is built from a cell's entries by adding and multiplying only, a
polynomial map, the same two moves the operation itself is made of. Two steps in Lean:

- `scale_of_mul`: a placement that multiplies and sends each number to the same number scales with numbers,
  P(t·m) = t·P(m). (Every carried, number-keeping map does this, the impostor included; it is not enough by itself.)
- `pieces_vanish`, `polynomial_is_linear_piece`, `polynomial_adds`: a polynomial map is a sum of pieces, the d-th
  scaling as the d-th power. If the sum scales with 2^j for every j, every piece but the first-degree one is zero, by
  an elimination that doubles the scale and subtracts the top power, with no binomials. So the placement is its
  first-degree piece and adds. This holds at any degree, in any target ring (order may matter), for cells of any size,
  wherever 2^a − 2^b cancels (the rationals, reals, complex numbers and matrices over them).

The impostor fails exactly here: the sign or phase of a determinant is not a polynomial. With adding, round 3's Lean
(`halving_of_additive`, `additive_of_units`) and round 2's no order between cells give the rest of 3.3.3.3's chain.

## What it means

- **Axiom 7's flag stays,** because "built by adding and multiplying" is a reading, not derived. But it is now an
  algebraic reading with a proved consequence for every finite cell, where round 4's was analytic with a cited one for
  2 × 2 cells.
- **The two flagged patches 6 and 7 now lean on the same kind of reading.** C104 found axiom 6 is exactly closure: a
  cell changes only by the operation's own steps. Here axiom 7's last piece is that the joint is built only by the
  operation's own moves. If "the theory is built on one operation" is read as "nothing acts except by adding and
  multiplying", both would follow. Reading it that way would change the axioms page, so it is a question for Brennan, not
  a change made here.
- **Frames, charts and units are settled as routes:** none of them moves or removes the wall, and none makes the
  impostor smooth. The two-chart structure does explain why the wall needs a partner at infinity.

## Raw or unproven

Nothing is fitted and nothing is compared with a measurement.

## Assumptions

- The placement P maps a cell's slopes m = 1 + k·a into the joint; carrying the operation means P multiplies (through
  the lift, C02); "numbers stay numbers" means P(t) = t for each number t, as round 4 read it from sync and the rulers.
- Section A's Lean model is on 2 × 2 integer cells; the real and complex versions (where ε can be small) are checked
  numerically, not in Lean. "Tear" is stated in Lean as the fixed jump, not as a limit.
- Section B assumes the placement is given as a finite sum of pieces, each scaling as a power of the number, and that
  the first-degree piece adds. That every polynomial map splits this way, and that a first-degree polynomial piece is
  linear, is known algebra, not proved here. The scale is tested only at powers of 2, and 2^a − 2^b must cancel.
- Section C's frame changes are maps that carry the operation and reach every value; units are k ↦ k′ with k′ ≠ 0.
- Labels (docs/REALITY-CHECK.md): the step from "built by adding and multiplying" to adding is **derived** (Lean); the
  reading itself is **unproven**; axiom 7 as a whole is **partly derived**.

## Known vs new

- **Known:** the projective line as two charts glued by x ↦ 1/x; absorbing elements are unique and preserved by onto
  homomorphisms; continuity at a point doesn't depend on the chart; a polynomial map that is homogeneous of degree one
  is linear (split by degree; the Vandermonde determinant); multiplicative maps of matrices built from det (Jodeit and
  Lam 1969).
- **Ours (reframing):** the sign-of-determinant placement as a Lean witness that no tear is independent of the operation;
  the observation that the second chart is the operation's inverse and sees the impostor unchanged; the wall as the one
  thing every operation-respecting frame keeps; and the algebraic reading "the joint uses only the operation's own
  moves" as the replacement for smoothness, with its consequence proved for every degree and cell size. **Novelty
  unsure** for the doubling elimination as a Lean proof; the facts it proves are textbook.
- Row C110 in [CLAIMS.md](../../../../../docs/CLAIMS.md).

## Checks

`python3 tools/run_checks.py topics/3__quantum/3_3_3__entanglement/3_3_3_3__product-forced/3_3_3_3_1__algebraic-joint/checks.py`
(under a second) prints the lines saved in `checks_output.txt`. Lean:
[`lean-library/FusedAlgebra/Topics/Lean_3_3_3_3_1__AlgebraicJoint.lean`](../../../../../lean-library/FusedAlgebra/Topics/Lean_3_3_3_3_1__AlgebraicJoint.lean).

## Sources

- 2.1.1, toric charts (`ToricCharts`): the projective line's two charts and the operation's inverse as their gluing.
- 3.3.3.3 rounds 2 to 4: the readings, the impostor, halving and adding.
- C. Jodeit and T. Y. Lam, "Multiplicative maps of matrix semi-groups", Arch. Math. 20 (1969).
