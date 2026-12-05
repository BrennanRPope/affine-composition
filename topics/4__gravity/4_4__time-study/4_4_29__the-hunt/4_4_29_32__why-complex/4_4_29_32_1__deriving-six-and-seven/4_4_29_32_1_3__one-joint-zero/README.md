**Tree [4.4.29.32.1.3-O](../../../../../../../docs/TREE.md)** · open · 4 Gravity, spacetime, time › 4.4 The time study › [4.4.29 the hunt](../../../README.md) › [4.4.29.32 why complex](../../README.md) › [4.4.29.32.1 deriving axioms 6 and 7](../README.md)

# One joint zero: does axiom 2 give axiom 7?

> Brennan, Dec 5, 2026, 02:17 UTC, in the main chat: "I just reset my usage and only have 8 hours, so please do your
> best to advance all projects". Earlier, on what the axioms should ask (Dec 3, 21:19): "we wanna have assumptions that
> require less".

**Result. Partly. If the pair has one zero, so that moving either cell's zero by a value moves the whole joint record
by that value, the joint is fixed by one record and the two cells' placements (Lean, on any sets). For cells whose
values are numbers that is the product a·b, and it adds in each cell with nothing assumed about how it is built: axiom
7's floor isn't needed there. The side-by-side pair fails the reading, because it keeps two zeros. For complex cells one
piece is left, smaller than before: the placement of a cell's turns into the joint must add. A placement that triples
each turn multiplies, keeps every real number and every size, and doesn't add (Lean).**

![Three panels: the product's record, the pair's two zeros, and a tripling placement](figures/one_joint_zero.png)

*Left: the product's record a·b. Moving cell A's zero by a size of 2 doubles the whole record (arrows). Middle: the
side-by-side pair (a, b). Moving A's zero by 2 should double the record if the pair had one zero (rings), but the pair
stretches A's entry only (dots); the lines show the gap. Right: the turns of a complex cell (dots) and where a tripling
placement puts them (squares). It multiplies and keeps sizes, but the place of 1 + i (red) isn't the sum of the places
of 1 and i (purple).*

## The question

[Axiom 7](../../../../../../../docs/AXIOMS.md) says two cells combine as a product. It rests on one reading: the joint
is built from a cell's entries and numbers by the operation itself, with no log
([3.3.3.3.1](../../../../../../3__quantum/3_3_3__entanglement/3_3_3_3__product-forced/3_3_3_3_1__algebraic-joint/README.md),
C108, C111). Round 6 ([4.4.29.32.1.2](../4_4_29_32_1_2__no-shared-zero/README.md), C119) drew axiom 6 from axiom 2's
own zero with no such reading. Can the same move carry axiom 7?

## The journey

1. **What separates the product from the pair.** Both keep every value of both cells. The difference shows when one
   cell's zero moves. Double A's value: the product's record a·b doubles as a whole; the pair's record (a, b) changes in
   one entry only (middle panel). The product's record has one zero and one size. The pair keeps two, side by side.
2. **The reading.** Axiom 2 gives each point its own zero, turn and size (round 6). Read a meeting's record as one
   point with one zero: moving a part's zero by a value c moves the joint's zero by c's place in the joint, ρ_A(c).
   Written out, J(c ∘ a, b) = ρ_A(c)·J(a, b), and the same for B.
3. **That fixes the joint** (`joint_from_zero`). Put a = e: J(c, b) = ρ_A(c)·J(e, b), and again for b. So
   J(a, b) = ρ_A(a)·ρ_B(b)·J(e, e): one joint zero, J(e, e), moved by the two placements. It is round 6's proof applied
   once per cell. No grouping, no "built by the operation", no smoothness: any sets with an identity.
4. **Cells of numbers: the product, and it adds** (`numbers_joint`, `numbers_joint_adds`). When a cell's values are
   numbers, c's place in the joint is the number c scaling the record. Then J(a, b) = a·b·J(1, 1), the product, and it
   adds in each cell for free. By brute force on numbers mod 2 and mod 3, every map was tried and exactly these pass
   (checks.py). This is the step axiom 7's floor was there to supply, now with no floor.
5. **Miss: the pair** (`pair_not_one_zero`, `pair_two_zeros`). The pair fails the one-zero reading (J(2, 1) = (2, 1),
   not 2·(1, 1)). It passes a two-zero version, where A's move scales A's entry only. So the reading is exactly what
   separates the product from the side-by-side joint. The product passes it (`product_one_zero`).
6. **Miss: complex cells.** A cell with complex values has two entries, and c's place in the joint is no longer just
   a number scaling. It is some ρ_A that multiplies (round 6 makes it a turn by a value). Does it add? Not forced. The
   placement ρ(z) = |z|·(z/|z|)³ multiplies, keeps every real number, keeps every size and triples each turn
   (`triple_keeps_reals`, `triple_mult`), and doesn't add: ρ(1 + i) = −1 + i, but ρ(1) + ρ(i) = 1 − i
   (`triple_witness`; right panel). In Lean it is written N(z)·ρ(z) = z³ to stay on Gaussian integers. Checked over
   the turn counts n = −5 to 5: every ρ_n multiplies, the odd ones keep the real numbers, and only n = 1 and n = −1
   add (checks.py). Those two are the value itself and its conjugate, and together they give the four products x·y and
   x·ȳ of C105.
7. **So the gap narrows to one turn.** For complex cells, the one-zero reading leaves exactly this: a cell's turn,
   placed in the joint, turns it once (n = ±1), not three times. Saying "c acts on the joint as itself, entry by entry"
   closes it, and that is axiom 7's floor again, now on the placement of a single cell's turns rather than on the whole
   joint. A way to close it from what is already in place isn't found here. One candidate, unchecked: the joint's tick
   is its cells' ticks (a pair with one cell idle turns at the other cell's rate), which with energy as a turning rate
   (C70) would rule out n = 3. On a grainy circle of four turns, n = 3 and n = −1 already agree; they part only for
   finer grain.

## What it means

Axiom 7's floor isn't the whole story any more. Most of it, that the joint is fixed by the two cells and multiplies
part by part, comes from axiom 2 read as round 6 read it, with the pair's record counted as one point with one zero.
For cells of numbers the product follows outright. For complex cells what's left is small and named: the placement of a
cell's turns must add (turn once, not three times). Axiom 7 stays flagged, now with a narrower floor if Brennan wants
it; no axiom has changed.

## Assumptions

- Section A: any sets with right identities. The reading: the pair's record has one zero, and moving a cell's zero by
  c moves it by c's place in the joint (ρ_A(c)).
- Section B: integers as the numbers, a two-entry joint record; the brute force mod 2 and 3 is checked only.
- Section D: Gaussian integers in Lean, with ρ written through N(z)·ρ(z) = z³; the survey of n = −5 to 5 and the
  figure are checked numerically only.
- The step from n = ±1 to adding uses continuity or graininess (on a smooth circle, turn-count placements are z^n only
  if continuous); not used in any Lean theorem here.

## Known vs new

- Known: a bilinear map out of two one-dimensional spaces is a·b times a fixed vector, and the tensor product is the
  home of bilinear maps (its universal property). The continuous characters of the circle are z ↦ z^n (Pontryagin
  duality), and z ↦ z³/|z|² is the standard non-additive multiplicative map of the complex numbers. The equivariance
  argument is round 6's (Cayley).
- Ours (reframing): reading the pair's record as one point with one zero (axiom 2), the Lean proof that it fixes the
  joint by the two placements and gives the product for number cells with no floor, and the bound that complex cells
  still need the turn placement to add, with the tripling placement as the witness.

## Checks

`python3 tools/run_checks.py` runs [checks.py](checks.py); saved output in [checks_output.txt](checks_output.txt).
Figure: [figure.py](figure.py). Lean:
[Lean_4_4_29_32_1_3__OneJointZero.lean](../../../../../../../lean-library/FusedAlgebra/Topics/Lean_4_4_29_32_1_3__OneJointZero.lean).

## Sources

- L. Pontryagin, *Topological Groups* (1939), for the characters of the circle.
- Any algebra text on tensor products (e.g. S. Lang, *Algebra*, ch. XVI).
- 3.3.3.3.1 (C108, C111), 4.4.29.32.1.2 (C119) and C105 in this repo.
