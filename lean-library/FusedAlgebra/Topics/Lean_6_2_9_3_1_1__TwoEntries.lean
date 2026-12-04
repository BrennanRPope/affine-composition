/-
  6.2.9.3.1.1 Two entries from no time direction: does axiom 5 follow?
  ====================================================================

  Companion: topics/6__big-problems/6_2_9__granularity-dial/6_2_9_3__particles-on-dial/6_2_9_3_1__with-momentum/
  6_2_9_3_1_1__two-entries/README.md and its checks.py. Core Lean 4.37.0-rc1 only (no mathlib), no `sorry`, no imports.

  Axiom 5 (flagged) says each point's next entry is written from its last x entries, with x = 2 used so far and a
  memory dial μ. This file asks whether "no time direction" (a run read backwards obeys the same rule; C35 makes time
  directionless) decides x and μ, in algebra only.

  A. `one_entry_undoes`, `one_entry_no_pull`: a one-entry rule with no time direction undoes itself, so a linear sync
     pull a ↦ a − c·a is allowed only with c = 0 (no pull) or c = 2 (a flip). One entry can't hold a pull.
  B. `two_entry_undoes`, `verlet_undoes`, `undoing_forces_no_loss`: a two-entry rule with no time direction satisfies
     G a (G a b) = b; the momentum rule a + μ·(a − b) + F(a) does for every pull F when μ = 1 (Verlet), and for no
     other μ once F is not zero.
  C. (round 2) `three_entry_conditions`, `three_entry_exists`, `three_entry_ghost`, `verlet_still`, `verlet_flip`:
     no time direction alone doesn't stop at two entries (three-entry rules with any pull b exist), but every linear
     three-entry rule with no time direction carries a motion its pull doesn't set: a value that stays put (c = 1) or
     flips each tick (c = −1). The two-entry rule with a pull w has neither, unless w = 0 (no pull) or w = 4 (the flip
     at the edge of stability).
  D. (round 3) `one_entry_not_steady`, `steady_two_entry`, `steady_forces_no_loss`, `verlet_free_steady`,
     `second_difference_is_pull`, `three_steady_geometric`, `geometric_steady`, `three_steady_squares`: ask only that
     with no pull a frame's clock runs steady (its reading changes by the same amount each tick, any rate allowed).
     One entry can't; a two-entry linear rule must be the Verlet step x + (x − y), so μ = 1 with no further reading,
     and then whatever departs from steady is the pull. A three-entry rule that keeps steady clocks also runs
     1, c, c², … (steady only if c = 1) or, when c = 1, the squares: a motion no pull set, unless it ignores its oldest
     entry (c = 0).
-/
open Lean.Grind
namespace TwoEntries

/-! ## A. Reading one entry: a rule with no time direction only flips or stands still -/
def iter {R : Type} (g : R → R) (a : R) : Nat → R
  | 0 => a
  | n + 1 => g (iter g a n)

/-- If every run of the one-entry rule, read backwards, obeys the same rule, the rule undoes itself. -/
theorem one_entry_undoes {R : Type} (g : R → R)
    (h : ∀ s : Nat → R, (∀ n, s (n + 1) = g (s n)) → ∀ n, s n = g (s (n + 1))) (a : R) :
    g (g a) = a := by
  have := h (iter g a) (fun _ => rfl) 0
  simp only [iter] at this
  exact this.symm

/-- So a linear sync pull a ↦ a − c·a with no time direction has c = 0 (no pull) or c = 2 (a flip). -/
theorem one_entry_no_pull {R : Type} [CommRing R] (hdom : ∀ x y : R, x * y = 0 → x = 0 ∨ y = 0) (c : R)
    (h : ∀ a : R, (a - c * a) - c * (a - c * a) = a) : c = 0 ∨ c = 2 := by
  have h1 := h 1
  have : c * (c - 2) = 0 := by grind
  rcases hdom _ _ this with h | h
  · exact Or.inl h
  · exact Or.inr (by grind)

/-! ## B. Reading two entries: a pull with no time direction exists, and forces no loss -/
def run2 {R : Type} (G : R → R → R) (b a : R) : Nat → R × R
  | 0 => (b, a)
  | n + 1 => let p := run2 G b a n; (p.2, G p.2 p.1)

/-- If every run of the two-entry rule, read backwards, obeys the same rule, then G a (G a b) = b. -/
theorem two_entry_undoes {R : Type} (G : R → R → R)
    (h : ∀ s : Nat → R, (∀ n, s (n + 2) = G (s (n + 1)) (s n)) → ∀ n, s n = G (s (n + 1)) (s (n + 2)))
    (a b : R) : G a (G a b) = b := by
  let s : Nat → R := fun n => (run2 G b a n).1
  have hs : ∀ n, s (n + 2) = G (s (n + 1)) (s n) := by
    intro n; simp only [s, run2]
  have := h s hs 0
  simp only [s, run2] at this
  exact this.symm

/-- The momentum rule: next = a + μ·(a − b) + F(a), with a the last entry, b the one before. -/
def momentum {R : Type} [CommRing R] (μ : R) (F : R → R) (a b : R) : R := a + μ * (a - b) + F a

/-- With μ = 1 (the Verlet step, no loss) it undoes itself for every pull F. -/
theorem verlet_undoes {R : Type} [CommRing R] (F : R → R) (a b : R) : momentum 1 F a (momentum 1 F a b) = b := by
  unfold momentum; grind

/-- And no other memory dial does, once there is any pull at all. -/
theorem undoing_forces_no_loss {R : Type} [CommRing R] (hdom : ∀ x y : R, x * y = 0 → x = 0 ∨ y = 0) (μ : R) (F : R → R)
    (h : ∀ a b, momentum μ F a (momentum μ F a b) = b) (hF : ∃ a, F a ≠ 0) : μ = 1 := by
  obtain ⟨a, ha⟩ := hF
  have h00 := h 0 0
  have h01 := h 0 1
  have ha0 := h a 0
  have ha1 := h a 1
  unfold momentum at h00 h01 ha0 ha1
  have e : (1 - μ) * F a = 0 := by grind
  rcases hdom _ _ e with h | h
  · grind
  · exact absurd h ha
end TwoEntries

/-! ## C. Three entries: allowed, but with a motion no pull sets (round 2) -/
namespace TwoEntries.Three
def step3 {R : Type} [CommRing R] (a b c : R) (x y z : R) : R := a * x + b * y + c * z

/-- A three-entry linear rule (x newest) with no time direction: read backwards, it obeys the same rule. -/
theorem three_entry_conditions {R : Type} [CommRing R] (a b c : R)
    (h : ∀ x y z : R, z = step3 a b c y x (step3 a b c x y z)) :
    c * c = 1 ∧ a + c * b = 0 ∧ b + c * a = 0 := by
  have h1 := h 0 0 1
  have h2 := h 0 1 0
  have h3 := h 1 0 0
  unfold step3 at h1 h2 h3
  exact ⟨by grind, by grind, by grind⟩

/-- Such rules exist with any pull b (c = 1, a = −b), so no time direction alone doesn't stop at two entries. -/
theorem three_entry_exists {R : Type} [CommRing R] (b : R) :
    ∀ x y z : R, z = step3 (-b) b 1 y x (step3 (-b) b 1 x y z) := by
  intro x y z; unfold step3; grind

/-- But each carries the motion s n = cⁿ, whatever its pull: it stays put (c = 1) or flips each tick (c = −1). -/
theorem three_entry_ghost {R : Type} [CommRing R] (a b c : R) (hc : c * c = 1) (hab : a + c * b = 0) :
    c * c * c = step3 a b c (c * c) c 1 := by
  unfold step3; grind

/-- The two-entry rule with pull w stays put only with no pull ... -/
theorem verlet_still {R : Type} [CommRing R] (w : R) (h : momentum 1 (fun a => -(w * a)) 1 1 = 1) : w = 0 := by
  unfold momentum at h; grind

/-- ... and flips each tick only at w = 4, the edge of stability. -/
theorem verlet_flip {R : Type} [CommRing R] (w : R) (h : momentum 1 (fun a => -(w * a)) (-1) 1 = 1) : w = 4 := by
  unfold momentum at h; grind
end TwoEntries.Three

/-! ## D. (round 3) A steady clock with no pull: two entries and no loss, nothing else -/
namespace TwoEntries.Steady
open TwoEntries TwoEntries.Three

/-- One entry can't keep every steady clock: from the reading alone it can't tell the rate. -/
theorem one_entry_not_steady (g : Int → Int) : ¬ ∀ r m : Int, g r = r + m := by
  intro h; have h0 := h 0 0; have h1 := h 0 1; omega

/-- A two-entry linear rule (newest x, older y) that keeps every steady clock is x + (x − y): the Verlet step. -/
theorem steady_two_entry (a b : Int) (h : ∀ r m : Int, a * (r + m) + b * r = r + 2 * m) : a = 2 ∧ b = -1 := by
  have h1 := h 0 1; have h2 := h 1 0; constructor <;> grind

/-- The momentum rule with no pull keeps every steady clock only with no loss, μ = 1. -/
theorem steady_forces_no_loss (μ : Int) (h : ∀ r m : Int, momentum μ (fun _ => 0) (r + m) r = r + 2 * m) : μ = 1 := by
  have h1 := h 0 1; simp only [momentum] at h1; grind

/-- With no loss and no pull, every run is a steady clock: each step repeats the last change. -/
theorem verlet_free_steady (a b : Int) : momentum 1 (fun _ => 0) a b - a = a - b := by
  simp only [momentum]; grind

/-- With no loss, whatever departs from a steady clock is the pull: the second difference is F. -/
theorem second_difference_is_pull (F : Int → Int) (a b : Int) : momentum 1 F a b - 2 * a + b = F a := by
  simp only [momentum]; grind

/-- A three-entry linear rule that keeps every steady clock also runs the geometric run 1, c, c², c³, … -/
theorem three_steady_geometric (a b c : Int)
    (h : ∀ r m : Int, step3 a b c (r + 2 * m) (r + m) r = r + 3 * m) (n : Int) :
    step3 a b c (n * c * c) (n * c) n = n * c * c * c := by
  have h1 := h 0 1; have h2 := h 1 0; simp only [step3] at h1 h2 ⊢
  have ea : a = c + 2 := by grind
  have eb : b = -1 - 2 * c := by grind
  subst ea; subst eb; grind

/-- That geometric run is a steady clock only if c = 1. -/
theorem geometric_steady (c : Int) (h : c - 1 = c * c - c) : c = 1 := by
  have e : (c - 1) * (c - 1) = 0 := by grind
  rcases Int.mul_eq_zero.mp e with h | h <;> omega

/-- When c = 1 the rule also runs the squares 0, 1, 4, 9, …, which is no steady clock (its change grows by 2). -/
theorem three_steady_squares (a b : Int)
    (h : ∀ r m : Int, step3 a b 1 (r + 2 * m) (r + m) r = r + 3 * m) (k : Int) :
    step3 a b 1 ((k + 2) * (k + 2)) ((k + 1) * (k + 1)) (k * k) = (k + 3) * (k + 3) := by
  have h1 := h 0 1; have h2 := h 1 0; simp only [step3] at h1 h2 ⊢
  have ea : a = 3 := by grind
  have eb : b = -3 := by grind
  subst ea; subst eb; grind

end TwoEntries.Steady
