/-
  3.3.3 Entanglement against the axioms: the pieces proved
  =========================================================

  Companion: topics/3__quantum/3_3_3__entanglement/README.md and its checks.py.
  Core Lean 4.37.0-rc1 only (no mathlib), no `sorry`. Imports Base only.

  What is proved here (the page's check labels in brackets):

    1. Bell's bound for any mix of fixed answers [E1]. A pair that met, synced frames and parted carries a list of
       fixed answers (one entry per hidden start). Each entry gives CHSH = ±2, so the total over any list of n entries
       lies between −2n and 2n: the average stays within 2. (4.4.26 proved one entry; this is the mix.)
    2. Mermin's bound for three places [E8]: fixed answers at three spots give
       a₁b₁c₁ − a₁b₂c₂ − a₂b₁c₂ − a₂b₂c₁ = ±2, so any mix stays within 2, where quantum mechanics reaches 4.
    3. One cell, not two frames [E8]. Two separate frames can only make a table of amplitudes that is an outer
       product, and an outer product has determinant 0, in any commutative ring. The singlet's table [[0, 1], [−1, 0]]
       has determinant 1, so it is not two frames, wherever 1 ≠ 0.
    4. The half turn trades nothing [E5]. A reading rule that is a straight line in the settled frame,
       c + d·x (the half turn is 1/2 + (1/2)·b·n), averages over the other side's draw to c·(total weight) +
       d·(average frame): only the average frame enters, and the other side's choice can't move it.
    5. The sharp rule trades [E5]: on the lopsided pair (3/5, 4/5), Bob reading along z gets 9/25 both ways with the
       half turn, but 9/25 or 0 with the sharp rule (numbers in fiftieths squared, from checks.py).

  What is not proved here, and why: the quantum values themselves (2√2, Mermin's 4, Toner and Verstraete's
  monogamy) need square roots and complex numbers, which core Lean lacks; they are floating-point checks in checks.py.
-/
import FusedAlgebra.Lean_0_1__Base

namespace Entanglement

open Lean.Grind

set_option linter.unusedSectionVars false

/-- A fixed answer, ±1, written as a Bool. -/
def val (b : Bool) : Int := if b then 1 else -1

/-- CHSH for one hidden start: fixed answers A₀, A₁ on one side and B₀, B₁ on the other. -/
def chshFixed (s : Bool × Bool × Bool × Bool) : Int :=
  let (a₀, a₁, b₀, b₁) := s
  val a₀ * val b₀ + val a₀ * val b₁ + val a₁ * val b₀ - val a₁ * val b₁

/-- 1a. Every hidden start gives CHSH = 2 or −2. -/
theorem chshFixed_pm (s : Bool × Bool × Bool × Bool) : chshFixed s = 2 ∨ chshFixed s = -2 := by
  obtain ⟨a₀, a₁, b₀, b₁⟩ := s
  cases a₀ <;> cases a₁ <;> cases b₀ <;> cases b₁ <;> decide

/-- 1b. Bell's bound for any mix: summed over any list of hidden starts, CHSH lies within ±2 × (number of starts). -/
theorem chsh_mix (l : List (Bool × Bool × Bool × Bool)) :
    -2 * (l.length : Int) ≤ (l.map chshFixed).sum ∧ (l.map chshFixed).sum ≤ 2 * (l.length : Int) := by
  induction l with
  | nil => simp
  | cons s t ih =>
    simp only [List.map_cons, List.sum_cons, List.length_cons]
    rcases chshFixed_pm s with h | h <;> rw [h] <;> omega

/-- Mermin's sum for three spots with fixed answers. -/
def merminFixed (s : Bool × Bool × Bool × Bool × Bool × Bool) : Int :=
  let (a₁, a₂, b₁, b₂, c₁, c₂) := s
  val a₁ * val b₁ * val c₁ - val a₁ * val b₂ * val c₂ - val a₂ * val b₁ * val c₂ - val a₂ * val b₂ * val c₁

/-- 2a. Fixed answers at three spots give Mermin's sum = ±2. -/
theorem merminFixed_pm (s : Bool × Bool × Bool × Bool × Bool × Bool) :
    merminFixed s = 2 ∨ merminFixed s = -2 := by
  obtain ⟨a₁, a₂, b₁, b₂, c₁, c₂⟩ := s
  cases a₁ <;> cases a₂ <;> cases b₁ <;> cases b₂ <;> cases c₁ <;> cases c₂ <;> decide

/-- 2b. Mermin's bound for any mix of three-spot hidden starts. -/
theorem mermin_mix (l : List (Bool × Bool × Bool × Bool × Bool × Bool)) :
    -2 * (l.length : Int) ≤ (l.map merminFixed).sum ∧ (l.map merminFixed).sum ≤ 2 * (l.length : Int) := by
  induction l with
  | nil => simp
  | cons s t ih =>
    simp only [List.map_cons, List.sum_cons, List.length_cons]
    rcases merminFixed_pm s with h | h <;> rw [h] <;> omega

section Ring
variable {R : Type} [CommRing R]

/-- 3a. Two separate frames u and v make the table uᵢvⱼ, whose determinant is 0. -/
theorem two_frames_det (u₀ u₁ v₀ v₁ : R) : (u₀ * v₀) * (u₁ * v₁) - (u₀ * v₁) * (u₁ * v₀) = 0 := by
  grind

/-- 3b. The singlet's table [[0, 1], [−1, 0]] is not made by two frames, wherever 1 ≠ 0. -/
theorem singlet_one_cell (h : (1 : R) ≠ 0) :
    ¬ ∃ u₀ u₁ v₀ v₁ : R, u₀ * v₀ = 0 ∧ u₀ * v₁ = 1 ∧ u₁ * v₀ = -1 ∧ u₁ * v₁ = 0 := by
  rintro ⟨u₀, u₁, v₀, v₁, h00, h01, h10, h11⟩
  have hd := two_frames_det u₀ u₁ v₀ v₁
  rw [h00, h01, h10, h11] at hd
  exact h (by grind)

/-- 4. A straight-line reading rule averages to the average frame: over the other side's two outcomes with
    weights w₁, w₂ and settled frames x₁, x₂, the reader's chance is c·(w₁ + w₂) + d·(w₁x₁ + w₂x₂). -/
theorem straight_rule_average (c d w₁ w₂ x₁ x₂ : R) :
    w₁ * (c + d * x₁) + w₂ * (c + d * x₂) = c * (w₁ + w₂) + d * (w₁ * x₁ + w₂ * x₂) := by
  grind

end Ring

/-- 5. The lopsided pair (3/5, 4/5), Bob reading along z, chances in units of 1/2500. Alice drawing along z:
    weights 18/50 and 32/50, Bob's frames +z and −z. Drawing along x: weights 25/50 each, Bob's frame has z-part
    −7/25. Half turn: 50·(1 + z)/2 gives 50, 0 and 18; sharp rule: 50, 0 and 0. -/
theorem half_turn_trades_nothing : 18 * 50 + 32 * 0 = 25 * 18 + 25 * 18 := by decide

theorem sharp_rule_trades : 18 * 50 + 32 * 0 ≠ 25 * 0 + 25 * 0 := by decide

end Entanglement
