/-
One wall forces the operation, with no order-free assumption (page 6.1.1.30.1.1).

Over any field, let each element a act as the line x ↦ m(a)·x + a. Ask only that chaining two
elements gives another element's line (closure: the composite's intercept c = m(a)·x + a has
m(c) = m(a)·m(x)), that 0 does nothing (m 0 = 1), and that at most one element has slope 0 (one
wall). Then m(a) = 1 + k·a, so the rule is a + b + k·ab, and order-freeness follows.
Core Lean 4, no mathlib.
-/
namespace OneWall
open Lean.Grind
variable {F : Type} [Field F]

/-- A non-translation element's fixed point always has slope zero. -/
theorem fixed_point_is_wall (m : F → F)
    (hc : ∀ a x : F, m (m a * x + a) = m a * m x) (a : F) (hu : m a ≠ 1) :
    m (a / (1 - m a)) = 0 := by
  have hne : (1 - m a) ≠ 0 := by
    intro h; apply hu; grind
  have hfix : m a * (a / (1 - m a)) + a = a / (1 - m a) := by
    grind
  have h := hc a (a / (1 - m a))
  rw [hfix] at h
  grind

theorem one_wall_forces_slope (m : F → F) (h0 : m 0 = 1)
    (hc : ∀ a x : F, m (m a * x + a) = m a * m x)
    (hw : ∀ c d : F, m c = 0 → m d = 0 → c = d) :
    ∃ k : F, ∀ a : F, m a = 1 + k * a := by
  by_cases hz : ∃ c, m c = 0
  · obtain ⟨c, hcz⟩ := hz
    have hc0 : c ≠ 0 := by intro h; subst h; grind
    refine ⟨-(1 / c), fun a => ?_⟩
    by_cases hu : m a = 1
    · have h := hc a c
      rw [hu, hcz] at h
      have hca : c + a = c := hw _ _ (by grind) hcz
      have : a = 0 := by grind
      subst this; grind
    · have hfp := fixed_point_is_wall m hc a hu
      have heq : a / (1 - m a) = c := hw _ _ hfp hcz
      have hne : (1 - m a) ≠ 0 := by intro h; apply hu; grind
      grind
  · refine ⟨0, fun a => ?_⟩
    by_cases hu : m a = 1
    · grind
    · exact absurd ⟨_, fixed_point_is_wall m hc a hu⟩ hz

/-- Order-freeness is not assumed: it follows. -/
theorem one_wall_commutes (m : F → F) (h0 : m 0 = 1)
    (hc : ∀ a x : F, m (m a * x + a) = m a * m x)
    (hw : ∀ c d : F, m c = 0 → m d = 0 → c = d) (a x : F) :
    m a * x + a = m x * a + x := by
  obtain ⟨k, hk⟩ := one_wall_forces_slope m h0 hc hw
  rw [hk a, hk x]; grind

/-- Without the one-wall condition, closure alone allows every nonzero element
to be a constant map: the condition can't be dropped. -/
theorem many_walls_counterexample [DecidableEq F] (a x : F) :
    let m : F → F := fun t => if t = 0 then 1 else 0
    m (m a * x + a) = m a * m x := by
  intro m
  by_cases ha : a = 0
  · subst ha
    simp only [m]
    grind
  · simp only [m]
    grind

end OneWall
