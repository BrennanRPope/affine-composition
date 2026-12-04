**Tree [7.1.5.1-W](../../../../docs/TREE.md)** · working · 7 Pure-math branches › 7.1 Algebra › [7.1.5 category theory](../README.md)

> **Names:** some words or symbols on this page (wall, dial, pointed, label) also mean something else in standard math, physics or computing, or inside this project. [NAMING-COLLISIONS.md](../../../../docs/NAMING-COLLISIONS.md) says which meaning is in play.

# Sets from the operation: what falls out of a ∘ₖ b, and what doesn't (Dec 4, 2026)

**The result.** Counting finite sets is the operation: give each set a "nothing", take the product, drop the one corner where both are nothing, and you have a ∘₁ b things; the Cartesian product is exactly what dial 1 adds over dial 0. From there power sets, unions inside a universe (negative dials) and division (the operation's undo) come out too, all proved in Lean. Two things do not: the size of a union of freely overlapping sets is not a function of the sizes, and for infinite sets the dial drops out (a ∘ₖ b = max(a, b)).

**Core result C117** (Brennan, Dec 4, 19:59: "yes"): the Cartesian product is the operation's cross term, dial 1 minus dial 0. **Core result C118** (Dec 4, 21:19: "Yes let's!"): power sets compose by the operation at the same dial ([docs/AXIOMS.md](../../../../docs/AXIOMS.md)). The rest of this page is not in the core results.

Brennan's ask (Dec 4, 2026, by voice): "I would love for sets to fall out of our theory", with every set operation considered, infinite sets included, then whether the operation can sensibly add to set theory, and set division ("I think so because it just makes sense"). Axiom 1 is in [docs/AXIOMS.md](../../../../docs/AXIOMS.md).

## What comes out, and what doesn't

| Set operation | From the operation? | How | Lean |
|---|---|---|---|
| Disjoint union | yes | dial 0: a ∘₀ b = a + b | (core) |
| Cartesian product | yes | the cross term: dial 1 minus dial 0 | `product_is_dial_gap`, `card_prod_eq_dial_gap` |
| "A, B or both" (pointed product) | yes | a ∘₁ b, lift (1+a)(1+b) | `allThese_length` (7.1.5), `card_lift` |
| Dial k | yes, as units | k kinds of "both"; k(a ∘ₖ b) = (ka) ∘₁ (kb) | `allTheseK_length`, `unitsIso`, `card_units` |
| Power set | yes | P(A ⊔ B) = P(A) × P(B); nonempty counts compose by ∘₁ | `powIso`, `nonempty_subsets`, `ones_compose` |
| Union, intersection, symmetric difference, complement | only for independent (product-shaped) sets in a universe | dials −1/N and −2/N; the cross term is the intersection; the wall is the universe | `card_union_cyl`, `card_inter_cyl`, `card_symmDiff_cyl`, `compl_cyl`, `slope_is_share`, `wall_is_universe` |
| Union of freely overlapping sets | **no** | the size of A ∪ B is not a function of the sizes | `union_not_of_sizes` |
| Division (quotient by a shared label) | yes, when the groups come out even | a ∘ x = c iff (1+a)(1+x) = 1+c | `undo_iff`, `undo_exists_iff`, `undo_unique`, `fibre` |
| Division when the groups don't come out even | **no** whole answer | 1 ∘ x = 2 has none | `undo_miss` |
| Infinite sets | **the dial drops out** | with choice, a ∘ₖ b = max(a, b) | `op_infinite` |
| Tie to the tensor product | yes, a count | dim((F×V) ⊗ (F×W)) = 1 + (v ∘₁ w) | `finrank_slope_joint` |

## The pictures

![Three panels. 1: a grid of 4 by 5 cells for picking from a 3-element set A, a 4-element set B, or both: the bottom-left corner is left white and marked empty, the cells along the two edges are blue (one side only, 3 + 4 of them, dial 0) and the 12 inside cells are orange (both, the product); all but the corner is (1+3)(1+4) − 1 = 3 ∘₁ 4 = 19. 2: the same edges with two stacked copies of the inside, orange and red: at dial 2 each "both" carries one of two labels, 3 + 4 + 2·3·4 = 31, and k(a ∘ₖ b) = (ka) ∘₁ (kb). 3: a cube whose eight corners are the subsets of {x, y, z}, seven filled green and the empty corner white: the nonempty subsets compose by ∘₁, 1 ∘ 1 ∘ 1 = 7 = 2³ − 1](figures/sf1_finite.png)

![Two panels. 4: a universe of 6 by 5 cells; the first two columns are the set X = A×V (10 cells), the bottom three rows are Y = U×B (18 cells); their overlap, 6 cells, is green. The union has 10 + 18 − 6 = 22 cells, which is 10 ∘ 18 at dial −1/30, the intersection is the cross term alone, and the wall −1/k sits at 30, the whole universe. 5: two pairs of one-element sets in a two-element set: {0} and {0} give a union of one element, {0} and {1} a union of two, though the sizes are 1 and 1 both times: for freely overlapping sets no dial can give the union](figures/sf2_universe.png)

![Three panels. 6: a 3 by 4 grid of pointed pairs with the corner empty, its four columns coloured by label: c = 11 things and a = 2 split into groups that are each a copy of 1 + A, 3 cells, so c + 1 = 12 makes 4 groups and x = 3, with no choosing of elements. 7: three cells, one empty, boxed in red into groups of two: the second group is left half empty, so 1 ∘ x = 2 has no whole answer. 8: a 5 by 5 grid of the natural numbers on two sides, edges blue and inside orange, numbered 0, 1, 2, ... along the diagonals: one walk counts the edges and the inside together, so ℵ₀ ∘ₖ ℵ₀ = ℵ₀, and with choice a ∘ₖ b = max(a, b) once either is infinite](figures/sf3_division_infinite.png)

Made by [figures.py](figures.py); every number drawn is one a Lean theorem proves.

## The journey

**Round 1: the product.** The first guess was the right one: at k = 1, a ∘ b = (1+a)(1+b) − 1 is the size of the set of picks "from A, from B, or both". That was already in the repo: page [7.1.5](../README.md) had the bijection `Option (A ∘₁ B) ≅ Option A × Option B` (Haskell's `These`), and [7.1.6](../../7_1_6__logic-sets/README.md) had the count. The new step was to read the Cartesian product off the operation: it is the cross term, the gap between dial 1 and dial 0 (`product_is_dial_gap`). So the product is not added by hand; it is what the dial measures.

**Round 2: the other dials.** Page 7.1.5 had tagged copies for k ≥ 0 as a list; here they get a no-repeats proof (`allTheseK_nodup`) and the reading that matters: k copies of "both" are a change of units, k(a ∘ₖ b) = (ka) ∘₁ (kb), proved as a bijection (`unitsIso`). That is the set-level face of the units result [C107](../../../../docs/CLAIMS.md).

**Round 3: power sets.** Subsets of A ⊔ B are pairs of subsets, so nonempty-subset counts 2ⁿ − 1 compose by ∘₁, and n single items compose to 2ⁿ − 1, the nonempty corners of the n-cube (`ones_compose`). The power set is the lift from dial 0 (sizes add) to dial 1.

**Round 4: unions, and the first miss.** The hope was that union is "the operation at some dial". It is not, in general: two pairs of sets with the same sizes can have unions of different sizes (`union_not_of_sizes`), so no rule on sizes can give the union. Kept. What survives is the independent case: inside a universe of N cells, the cylinders X = A×V and Y = U×B have |X ∪ Y| = x ∘ y at dial −1/N, |X ∩ Y| = xy/N is the cross term alone, symmetric difference is dial −2/N, the slope 1 + kx is the share of the complement, the complement of a union is the product of complements, and the wall −1/k is N, the whole universe. This partly overturns 7.1.5's finding 6 ("negative k has no set model"): negative dials have no model as *free* sets, but they do as sets inside a fixed universe. The formulas are inclusion–exclusion for independent events; the dial reading is ours.

**Round 5: infinite sets, the second miss.** With the axiom of choice, a ∘ₖ b = max(a, b) as soon as either is infinite, for every whole-number dial (`op_infinite`): the diagonal walk in picture 8 counts edges and inside together. So the dial carries no information at infinity. This matches [1.4.5](../../../1__dials/1_4_5__fractional-powerset/README.md), which found that ∘₁ going flat on infinite sizes is the axiom of choice (Tarski 1924), and that without choice the question of a fractional power set is open.

**Round 6: division.** Brennan asked whether multiplication has a division. On sizes, a ∘ x = c exactly when (1+a)(1+x) = 1+c (`undo_iff`), so there is an answer exactly when 1+a divides 1+c (`undo_exists_iff`), and it is unique (`undo_unique`). On sets the answer needs no choosing of elements: group the pointed pairs by their second part (their label), and each group is a copy of 1 + A (`fibre`). That is the quotient by a shared property, which is what "division" means in relational algebra too (Codd's division). Third miss, kept: 1 ∘ x = 2 has no whole answer (`undo_miss`), because 3 cells don't split into groups of 2.

**Round 7: the tie to the tensor product.** The core result's joint, the tensor product of two slope spaces (page [3.3.3.3](../../../3__quantum/3_3_3__entanglement/3_3_3_3__product-forced/README.md)), has dimension 1 + (v ∘₁ w) (`finrank_slope_joint`): the same count as the pointed product, one level up. So the set product and the tensor joint are one count; the tensor result still rests on axiom 7's reading, and this page doesn't change that.

## Can the operation add to set theory?

Mostly it re-reads things that are known:

- **Fuzzy sets.** Hamacher's t-conorms (1978) are the dial applied to odds; that was found on page 7.1.6. Only k = −1 (OR) and k = −2 (XOR) keep true and false. Known; the reading is ours.
- **Signed sets and measures.** Euler characteristic (Schanuel 1991) gives sets negative and fractional sizes; the open interval is the wall. Known (7.1.6).
- **Multisets.** Counts compose the same way as for sets (the bijections above don't use that elements are distinct), so nothing new.
- **Inclusion–exclusion.** The negative-dial union is inclusion–exclusion for independent sets; the cross term is the intersection.
- **Fractional power sets.** Pages 1.4.5 and 1.4.6 asked for P^{1/2}. The dials halve the power set by joining (√2 − 1, claim C19) but never by iteration (C20); with choice there is no dyadic dial, and without choice it is open. This page adds nothing to that; it is where the earlier work stopped.

What looks new, if anything, is small: the product read as the dial gap, negative dials as unions in a universe with the wall at the universe, and division as the operation's undo by grouping. Round 2, below, takes the bigger question Brennan raised: start from properties, not elements.

## Round 2: properties first

Brennan's words: "the sets with properties actually might be a really important idea", "we just need to handle the slipperiness... go to the work and actually handle it", and "relational algebra might have fixed a lot of it". Page [7.1.5.1.1](7_1_5_1_1__properties-log/README.md) does it: in the append-only log a property may only test entries already written, and then Russell's paradox goes away (nothing contains itself, no set of everything), extensional equality divides entries into sets, and relational division returns a product's factor, all in Lean. Known math (the iterative picture, type theory, Codd), read through the log. Its miss matches this page's: a whole-number log builds only finite sets.

## Assumptions

- Finite sets throughout, except `op_infinite`, which works in ZFC (Mathlib's cardinals use choice).
- The tagged count needs k ≥ 0 a whole number (a set of k labels). Negative dials need a fixed universe of N cells and sets of product shape (cylinders); outside that, union is not given by sizes.
- Division is over whole numbers; there is an answer only when 1+a divides 1+c.
- The tensor tie is over a field and finite dimensions; it is a count, and the tensor product's role in the theory still rests on axiom 7's reading (page 3.3.3.3).
- No numerical checks; every statement on this page is a Lean theorem.

## Known vs new

- The pointed product, `These`, the bijection Option(A ∘₁ B) ≅ Option A × Option B, and Par: known (category theory; page 7.1.5).
- Power set of a disjoint union, inclusion–exclusion for independent events, max(a, b) for infinite cardinals (Tarski, Hessenberg), dimension of a tensor product: known.
- Codd's relational division as a quotient: known (Codd 1972).
- Product as the gap between dial 1 and dial 0; dial k as units on sets; negative dials as unions in a universe with the wall at the universe; division as the operation's undo by grouping: reframings, ours. None is deep; their value is that one operation carries them all.
- The three misses (free overlap, uneven groups, the dial vanishing at infinity) are known facts, kept as bounds.

## Lean

- Core Lean: [Lean_7_1_5_1__SetsFromOperation.lean](../../../../lean-library/FusedAlgebra/Topics/Lean_7_1_5_1__SetsFromOperation.lean) (tagged counts, product as dial gap, units, power sets, division).
- Mathlib: [SetsFromOperation.lean](../../../../lean-library-mathlib/FusedAlgebra/Topics/SetsFromOperation.lean) (the same with Fintype, unions in a universe, the union miss, infinite sizes, the tensor tie).

## Sources

- E. F. Codd, "Relational completeness of data base sublanguages" (1972), relational division.
- H. Hamacher, "Über logische Verknüpfungen unscharfer Aussagen und deren zugehörige Bewertungsfunktionen" (1978).
- S. Schanuel, "Negative sets have Euler characteristic and dimension" (1991).
- A. Tarski, "Sur quelques théorèmes qui équivalent à l'axiome du choix" (1924).
