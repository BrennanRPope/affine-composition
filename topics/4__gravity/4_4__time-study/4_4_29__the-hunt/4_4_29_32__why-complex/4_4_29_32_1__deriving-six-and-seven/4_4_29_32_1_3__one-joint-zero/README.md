**Tree [4.4.29.32.1.3-O](../../../../../../../docs/TREE.md)** · open · 4 Gravity, spacetime, time › 4.4 The time study › [4.4.29 the hunt](../../../README.md) › [4.4.29.32 why complex](../../README.md) › [4.4.29.32.1 deriving axioms 6 and 7](../README.md)

# One joint zero: does axiom 2 give axiom 7?

> Brennan, Dec 5, 2026, 02:17 UTC, in the main chat: "I just reset my usage and only have 8 hours, so please do your
> best to advance all projects". Earlier, on what the axioms should ask (Dec 3, 21:19): "we wanna have assumptions that
> require less".

**Adopted (Dec 5, 02:51, Brennan: "Swap it"): axiom 7 now rests on these four rules.**

**Result. Yes, given one reading of axiom 1: every record, of any size, is a value in one set with the one
operation on it. If the pair has one zero, so that moving either cell's zero by a value moves the whole joint record by
that value, the joint is fixed by one record and the two cells' placements (Lean, on any sets). For cells of numbers
that is the product a·b. Round 1 left a gap for complex cells: a placement that triples each turn passes everything
but adding. Round 2 closes it: meetings group and keep information, so the placement is the value itself and the joint
is the operation (Lean). Round 3 handles records with more parts: with all records in one set, rounds 1 and 2 apply to
it directly, and keeping information picks the set. Every reading of two complex cells that adds in each cell is a
fixed mix of the four real products (Lean), so the four-product record (C105's) keeps all such readings can tell,
while the one-turn products a·b and a·b̄ each lose pairs (Lean). The tick idea was circular and is kept as a miss.**

![Three panels: the product's record, the pair's two zeros, and a tripling placement](figures/one_joint_zero.png)

*Left: the product's record a·b. Moving cell A's zero by a size of 2 doubles the whole record (arrows). Middle: the
side-by-side pair (a, b). Moving A's zero by 2 should double the record if the pair had one zero (rings), but the pair
stretches A's entry only (dots); the lines show the gap. Right: the turns of a complex cell (dots) and where a tripling
placement puts them (squares). It multiplies and keeps sizes, but the place of 1 + i (red) isn't the sum of the places
of 1 and i (purple).*

![Three circles: placing once, tripling and conjugating, each placed once and twice](figures/grouping.png)

*Round 2. The same turns met in two orders. Meeting a with (b then c) places a's turn once (dots); meeting (a with b)
and then c places it twice (rings), when b and c are left untouched. Placing once (left) lands each ring beside its dot
on the same ray. Tripling (middle) and conjugating (right) send them apart, so neither groups.*

![A mixing table and bars for three pairs](figures/records.png)

*Round 3. Left: each one-turn product is a fixed mix of the four real products x₁y₁, x₁y₂, x₂y₁, x₂y₂. Right: three
pairs read by the four products (left of the dashed line) and by the one-turn products (right). The four tell all three
pairs apart; a·b can't tell (i, −i) from (1, 1), and a·b̄ can't tell (i, i) from (1, 1).*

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
   closes it, but that is axiom 7's floor again, now on the placement of a single cell's turns rather than on the
   whole joint.

**Round 2 (Dec 5): checking the tick idea before asking.**

8. **Miss: the tick idea is circular.** The idea was that the pair's tick is its cells' ticks, so a pair with one
   cell idle turns at that cell's rate, which with energy as a turning rate (C70) would rule out tripling. But the
   pair's clock can only be read through the placement. "The pair turns at A's rate" already says A's turn is placed
   once. It restates the gap instead of closing it.
9. **Meetings group.** The operation groups (axiom 1). So should meetings: meeting a with b and then with c should give
   the same record as meeting a with the record of b and c. Take the record to be a value of the same kind as a cell's
   (so it can meet again), with one placement ρ for both slots. Then placing the zero gives the zero (`place_zero`),
   meeting an untouched cell records the placement, J(a, e) = ρ(a) (`meet_zero`), and grouping with b = c = e gives
   ρ(ρ(a)) = ρ(a): **placing twice is placing once** (`grouping_idem`; second figure). Tripling fails this:
   ρ(1 + i) = −1 + i, but ρ(−1 + i) = 1 + i (`triple_not_idem`). So does conjugation (`conj_not_idem`). Over the turn
   counts n = −5 to 5, only n = 1 groups (checks.py).
10. **Keeping information finishes it** (`grouping_keeps_is_op`). If the record keeps a's value (different a, different
   record), ρ(ρ(a)) = ρ(a) gives ρ(a) = a. The placement is the value itself, and the joint is J(a, b) = a ∘ b: the
   operation. That adds wherever the operation does, with no floor, no smoothness and no grain.
11. **Miss: grouping alone isn't enough.** On a grain of 12 turns, the map that keeps each turn's 2-power part (third
   turns go to zero) is idempotent, multiplies, keeps the half turn and the quarter turn, and doesn't add
   (checks.py). It loses information, which step 10 rules out. Without a grain, choice-built maps of the same kind
   exist, and keeping information rules them out too.
12. **Where the model choice bites.** Steps 9 and 10 treat the record as a value of the same kind as a cell's. C105's
   joint of two complex cells has four real entries, a different kind. There the same argument needs one placement
   rule at every level: if a cell's turn is placed n times into a pair and the pair's n times into a triple, grouping
   asks n·n = n, so n = 1. That step is argued, not in Lean.

**Round 3 (Dec 5): records with more parts.**

13. **The level step dissolves.** Round 2 needed the record to be a value of the same kind as a cell's, and records of
   two complex cells have four parts. Instead of asking for one placement rule at every level, put every record, of any
   size, in one set, with a cell's value as a one-cell record and the empty record as the zero. That is axiom 1 read
   on records: one operation for everything. Then rounds 1 and 2 apply to that set as it stands: the joining is the
   set's own operation, and it adds in each cell wherever the operation adds.
14. **Which set? Keeping information picks it.** Several sets fit. If both cells share one quarter turn, the record is
   the complex product a·b; with one turn reversed, a·b̄. Both add in each cell and have one zero, and both lose pairs:
   a·b can't tell (i, −i) from (1, 1) (`shared_loses`), and a·b̄ can't tell (i, i) from (1, 1) (`conj_loses`).
15. **The four products keep it all** (`bilinear_factors`). Every reading of two two-part cells that adds and scales
   in each cell is a fixed mix of the four products x₁y₁, x₁y₂, x₂y₁, x₂y₂, so a record of the four keeps everything
   any such reading can tell. The one-turn products are two such mixes (`shared_is_mix`, `conj_is_mix`; table in the
   third figure), and the four tell apart the pairs they lose (`four_keeps_witnesses`). The four products are the real
   tensor product, C105's record, and a·b and a·b̄ together carry the same as the four (the table is invertible). C105
   reached them from each cell's own turning direction; here keeping information reaches them too. Checked: the
   eight products of three cells span all eight directions, and a·b·c loses (i, i, −1) against (1, 1, 1).
   *Correction (Dec 5, after a review):* "keep it all" overstated this. The four can't tell both cells from both
   flipped, (a, b) against (−a, −b) (`four_flip`), and no reading that scales in each cell can (`adding_flip`). So a
   meeting's record can't keep the pair itself; what the four keep is everything any adding reading can tell, and
   every other such record can be read off them. That is the sense in which they are picked. "Keeping information"
   in step 10 means the placement of each cell keeps its value, a different sense, and the one that holds.
16. **What carries it now.** One reading: every record is a value in one set with the one operation on it (axiom 1
   on records), alongside axiom 2's own zero for a record, meetings grouping and meetings keeping information. Step 15
   is the textbook universal property of the tensor product, proved here for two-part cells over the integers; larger
   cells and three or more cells are checked numerically only.

## What it means

Axiom 7's floor ("built by the operation itself") can be swapped for things already near the axioms: axiom 1's one
operation acting on every record, axiom 2's own zero applied to a meeting's record (one zero for the pair), the
operation's grouping applied to meetings, and a meeting keeping information (the theme of the whole project). Together
they give the joint as the operation, and the four-product record as the one every other adding record can be read from (not one that keeps the pair: flipping both cells gives the same record). Axiom 7 stays
flagged; no axiom has changed.

## Assumptions

- Section A: any sets with right identities. The reading: the pair's record has one zero, and moving a cell's zero by
  c moves it by c's place in the joint (ρ_A(c)).
- Section B: integers as the numbers, a two-entry joint record; the brute force mod 2 and 3 is checked only.
- Section D: Gaussian integers in Lean, with ρ written through N(z)·ρ(z) = z³; the survey of n = −5 to 5 and the
  figure are checked numerically only.
- Section E (round 2): any set with a right identity; the record is a value of the same kind as a cell's, one placement
  serves both slots, the joint of two zeros is the zero, meetings group, and the placement keeps information. The
  level-by-level step (n·n = n) for records with more entries is argued only; the n survey and the grain-12 escape are
  checked numerically only.
- Section F (round 3): two-part cells over the integers in Lean. Reading: every record is a value in one set with the
  one operation on it, a cell's value being a one-cell record. "Keeps the most information" is taken as keeping every
  difference that some reading which adds in each cell can see. Three cells and the spans are checked numerically.

## Known vs new

- Known: a bilinear map out of two one-dimensional spaces is a·b times a fixed vector, and the tensor product is the
  home of bilinear maps (its universal property). The continuous characters of the circle are z ↦ z^n (Pontryagin
  duality), and z ↦ z³/|z|² is the standard non-additive multiplicative map of the complex numbers. The equivariance
  argument is round 6's (Cayley).
- Ours (reframing): reading the pair's record as one point with one zero (axiom 2), the Lean proof that it fixes the
  joint by the two placements and gives the product for number cells with no floor, and the bound that complex cells
  still need the turn placement to add, with the tripling placement as the witness; round 2's Lean proof that grouping and
  keeping information make the placement the value itself, and the grain-12 escape showing grouping alone isn't enough.
- Known for round 2: an idempotent injective map is the identity (standard); the idempotent endomorphisms of the circle's
  roots of unity are the projections onto prime-power parts (standard, via the profinite integers).
- Known for round 3: the tensor product's universal property (every bilinear map factors through it), and that the
  tensor product of commutative algebras is their coproduct; C ⊗_R C ≅ C × C. Ours: reaching C105's four-product record
  from keeping information, with the one-turn products as named losers.

## Checks

`python3 tools/run_checks.py` runs [checks.py](checks.py); saved output in [checks_output.txt](checks_output.txt).
Figures: [figure.py](figure.py), [figure_grouping.py](figure_grouping.py), [figure_records.py](figure_records.py). Lean:
[Lean_4_4_29_32_1_3__OneJointZero.lean](../../../../../../../lean-library/FusedAlgebra/Topics/Lean_4_4_29_32_1_3__OneJointZero.lean).

## Sources

- L. Pontryagin, *Topological Groups* (1939), for the characters of the circle.
- Any algebra text on tensor products (e.g. S. Lang, *Algebra*, ch. XVI).
- 3.3.3.3.1 (C108, C111), 4.4.29.32.1.2 (C119) and C105 in this repo.
