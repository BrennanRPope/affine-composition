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
