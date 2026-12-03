/-
  3.3.3.3 Is the product forced? Flagged axiom 7 from the operation
  ==================================================================

  Companion: topics/3__quantum/3_3_3__entanglement/3_3_3_3__product-forced/README.md and its checks.py.
  Core Lean 4.37.0-rc1 only (no mathlib), no `sorry`. Imports the core where order matters (0.4.4).

  Setting. Two cells with values in rings A and B. A joint is a ring J with maps f : A → J and g : B → J. The page asks
  four things of a joint, each in the operation's words (R1 to R4); this file proves the algebra behind them, which is
  what the tensor product's universal property rests on. Everything here is known algebra; the reading is new.

    1. hom_multiplies (R1): a map that adds, scales by the dial and carries the operation multiplies, wherever the dial
       can be cancelled.
    2. wall_absorbs_iff_unit (R2): the image w of a cell's wall (k·w = −f(1)) absorbs every joint value,
       w ∘ x = w, exactly when f(1) = 1. So "a cell's wall is a wall of the whole" rules out the side-by-side sum.
    3. order_free_iff, order_free_of_commute (R3): two values compose the same either way round exactly when
       k·ab = k·ba; commuting values always do. "No fact of order between cells" is commuting images.
    4. joint_mul: with commuting images, products obey (fa · gb)(fa' · gb') = (fa · fa')(gb · gb'), the
       multiplication of A ⊗ B. joint_lift: the lift joins them, 1 + k(fa ∘ gb) = (1 + k·fa)(1 + k·gb).
    5. split_* (complex cells): two commuting quarter turns iA, iB (iA² = iB² = −1) give u = iA·iB with u² = 1, so
       p = 1 − u and q = 1 + u split the pair (p² = 2p, q² = 2q, pq = 0, p + q = 2); on p the two quarter turns are the
       same (iA·p = iB·p), on q opposite (iA·q = −(iB·q)). Stated in a commutative ring: the ring the two commuting
       quarter turns make is commutative.

  Not proved here: the universal property itself (core Lean has no tensor product), the double centraliser theorem
  (checked numerically, T3), the dimension counts, and the infinite case (where the forcing fails: Tsirelson's problem).
-/
import FusedAlgebra.Topics.Lean_0_4_4__LawNonComm

namespace ProductForced

open Lean.Grind
open CircleOp.LawNonComm (circN)

set_option linter.unusedSectionVars false

section Noncomm
variable {J : Type} [Ring J]

/-- 1. (R1) A map that adds, takes the dial to the dial and carries the operation also multiplies,
    wherever the dial can be cancelled. -/
theorem hom_multiplies {A : Type} [Ring A] (f : A → J) (kA : A) (kJ : J)
    (hadd : ∀ x y : A, f (x + y) = f x + f y) (hs : ∀ x : A, f (kA * x) = kJ * f x)
    (hcancel : ∀ u v : J, kJ * u = kJ * v → u = v) (a b : A)
    (h : f (circN kA a b) = circN kJ (f a) (f b)) : f (a * b) = f a * f b := by
  apply hcancel
  unfold circN at h
  rw [hadd, hadd, Semiring.mul_assoc kA a b, hs, Semiring.mul_assoc kJ (f a) (f b)] at h
  grind

/-- 2. (R2) Let w be where a cell's wall lands, so k·w = −e with e = f(1). Then w absorbs every joint value exactly
    when e is the joint's 1. -/
theorem wall_absorbs_iff_unit (k w e : J) (hkw : k * w = -e) :
    (∀ x : J, circN k w x = w) ↔ e = 1 := by
  constructor
  · intro h
    have h1 := h 1
    unfold circN at h1
    rw [hkw, Semiring.mul_one] at h1
    grind
  · intro he x
    unfold circN
    rw [hkw, he, Ring.neg_mul, Semiring.one_mul]
    grind

/-- 3. (R3) Two values compose the same either way round exactly when k·ab = k·ba. -/
theorem order_free_iff (k a b : J) : circN k a b = circN k b a ↔ k * (a * b) = k * (b * a) := by
  unfold circN
  rw [Semiring.mul_assoc k a b, Semiring.mul_assoc k b a]
  constructor
  · intro h; grind
  · intro h; rw [h]; grind

/-- 3a. Values that commute (two cells with no fact of order between them) compose the same either way round. -/
theorem order_free_of_commute (k a b : J) (hc : a * b = b * a) : circN k a b = circN k b a := by
  rw [order_free_iff, hc]

/-- 4. With commuting images, the joint's products multiply like the tensor product's:
    (fa · gb)(fa' · gb') = (fa · fa')(gb · gb'). -/
theorem joint_mul (fa fa' gb gb' : J) (hc : gb * fa' = fa' * gb) :
    (fa * gb) * (fa' * gb') = (fa * fa') * (gb * gb') := by
  rw [Semiring.mul_assoc fa gb (fa' * gb'), ← Semiring.mul_assoc gb fa' gb', hc,
    Semiring.mul_assoc fa' gb gb', ← Semiring.mul_assoc fa fa' (gb * gb')]

/-- 4a. The lift joins the two cells: 1 + k(fa ∘ gb) = (1 + k·fa)(1 + k·gb), the operation's k·ab term being the
    joint product fa · gb. (The lift of 0.4.4, read in the joint.) -/
theorem joint_lift (k fa gb : J) (hk : ∀ x : J, k * x = x * k) :
    1 + k * circN k fa gb = (1 + k * fa) * (1 + k * gb) :=
  CircleOp.LawNonComm.lift k fa gb hk

/-- 4b. With commuting images the joined slopes commute too: order between the two cells drops out of the lift. -/
theorem joined_slopes_commute (k fa gb : J) (hk : ∀ x : J, k * x = x * k) (hc : fa * gb = gb * fa) :
    (1 + k * fa) * (1 + k * gb) = (1 + k * gb) * (1 + k * fa) := by
  rw [← joint_lift k fa gb hk, ← joint_lift k gb fa hk, order_free_of_commute k fa gb hc]

end Noncomm

section Complex
variable {J : Type} [CommRing J]

/-- 5. Two commuting quarter turns: u = iA · iB squares to 1. -/
theorem split_square_one (iA iB : J) (hA : iA * iA = -1) (hB : iB * iB = -1) :
    (iA * iB) * (iA * iB) = 1 := by
  have e : (iA * iB) * (iA * iB) = (iA * iA) * (iB * iB) := by grind
  rw [e, hA, hB]; grind

/-- 5a. p = 1 − u is twice an idempotent: p² = p + p. -/
theorem split_idem_same (iA iB : J) (hA : iA * iA = -1) (hB : iB * iB = -1) :
    (1 - iA * iB) * (1 - iA * iB) = (1 - iA * iB) + (1 - iA * iB) := by
  have e : (1 - iA * iB) * (1 - iA * iB) = 1 - iA * iB - iA * iB + (iA * iB) * (iA * iB) := by grind
  rw [e, split_square_one iA iB hA hB]; grind

/-- 5b. q = 1 + u is twice an idempotent: q² = q + q. -/
theorem split_idem_opp (iA iB : J) (hA : iA * iA = -1) (hB : iB * iB = -1) :
    (1 + iA * iB) * (1 + iA * iB) = (1 + iA * iB) + (1 + iA * iB) := by
  have e : (1 + iA * iB) * (1 + iA * iB) = 1 + iA * iB + iA * iB + (iA * iB) * (iA * iB) := by grind
  rw [e, split_square_one iA iB hA hB]; grind

/-- 5c. The two halves don't overlap: p · q = 0. -/
theorem split_orth (iA iB : J) (hA : iA * iA = -1) (hB : iB * iB = -1) :
    (1 - iA * iB) * (1 + iA * iB) = 0 := by
  have e : (1 - iA * iB) * (1 + iA * iB) = 1 - (iA * iB) * (iA * iB) := by grind
  rw [e, split_square_one iA iB hA hB]; grind

/-- 5d. On the half p the two quarter turns are the same: iA · p = iB · p. -/
theorem split_same (iA iB : J) (hA : iA * iA = -1) (hB : iB * iB = -1) :
    iA * (1 - iA * iB) = iB * (1 - iA * iB) := by
  have l : iA * (1 - iA * iB) = iA - (iA * iA) * iB := by grind
  have r : iB * (1 - iA * iB) = iB - iA * (iB * iB) := by grind
  rw [l, r, hA, hB]; grind

/-- 5e. On the half q they are opposite: iA · q = −(iB · q). -/
theorem split_opposite (iA iB : J) (hA : iA * iA = -1) (hB : iB * iB = -1) :
    iA * (1 + iA * iB) = -(iB * (1 + iA * iB)) := by
  have l : iA * (1 + iA * iB) = iA + (iA * iA) * iB := by grind
  have r : iB * (1 + iA * iB) = iB + iA * (iB * iB) := by grind
  rw [l, r, hA, hB]; grind

end Complex

end ProductForced
