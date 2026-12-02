/-
  Lean_6_1_1_30_1__StraightLines: straight-line elements force the operation (tree 6.1.1.30.1)
  ==========================================================================================

  If every element a acts on the line as a straight line, y = m(a)·x + a (intercept a, some slope m(a)),
  and the rule a, x ↦ m(a)·x + a is commutative, then m(a) = 1 + k·a with k = m(1) − 1. So the rule is
  a ∘ₖ x = a + x + k·a·x. A rule whose elements bend (an elliptic curve's addition, the level-2 rule
  of 6.1.1.30.1) can't keep y = m·x + b.

  The converse direction (the operation's maps are straight and commute) is in
  lean-library Lean_0_7__SlopeIntercept (lawMap_comm). Core Lean 4 only (no mathlib, no `sorry`);
  `grind` does the ring arithmetic.
-/

namespace StraightLines

open Lean.Grind

variable {R : Type} [CommRing R]

/-- Straight-line elements plus commutativity force the slope m(a) = 1 + k·a, with k = m(1) − 1. -/
theorem straight_comm_forces_slope (m : R → R)
    (h : ∀ a x : R, m a * x + a = m x * a + x) (a : R) :
    m a = 1 + (m 1 - 1) * a := by
  have h1 := h a 1
  grind

/-- So the rule itself is the operation: m(a)·x + a = a + x + k·a·x with k = m(1) − 1. -/
theorem straight_comm_is_operation (m : R → R)
    (h : ∀ a x : R, m a * x + a = m x * a + x) (a x : R) :
    m a * x + a = a + x + (m 1 - 1) * a * x := by
  have hs := straight_comm_forces_slope m h a
  rw [hs]
  grind

/-- And the operation's slopes do commute, for every dial k: the hypothesis is never empty. -/
theorem operation_slopes_commute (k a x : R) :
    (1 + k * a) * x + a = (1 + k * x) * a + x := by
  grind

end StraightLines
