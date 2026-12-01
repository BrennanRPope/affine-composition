/-
  0.4.4 The law at more levels: the core facts where order matters (quaternions, matrices)
  ========================================================================================

  Companion: topics/0__trunk/0_4_4__law-at-levels/README.md. Core Lean only (no mathlib), no `sorry`.

  Base proves the law a ∘ₖ b = a + b + k·a·b over commuting numbers. Brennan, Dec 1, 2026: the law already runs
  on quaternions and other number systems (0.4.4), so its core facts should be proved there too. Here the values
  live in any ring R where order may matter (quaternions, n×n matrices); the dial k is an ordinary number, so it
  commutes with every value (`hk`). Proved:
    1. the lift: 1 + k·(a ∘ b) = (1 + k·a)(1 + k·b)  (`lift`);
    2. grouping (associativity) and the identity 0  (`assoc`, `zero_circ`, `circ_zero`);
    3. the order gap: a ∘ b − b ∘ a = k·(ab − ba)  (`order_gap`);
    4. the half turn, in general: if a's slope u = 1 + k·a squares to −1, then a ∘ a sits at slope −1 (value −2/k,
       the identity's mirror across the wall) and four copies come home to slope 1 (value 0)  (`half_turn`,
       `full_turn_home`);
    5. the half turn on actual quaternions (integer entries, k = 1): with a = i − 1, a ∘ a = −2 and
       (a ∘ a) ∘ (a ∘ a) = 0  (`quat_half_turn`, `quat_full_turn`).
-/
namespace CircleOp.LawNonComm
open Lean.Grind

section General
variable {R : Type} [Ring R]

/-- The law with values that need not commute; k is the dial. -/
def circN (k a b : R) : R := a + b + k * a * b

theorem lift (k a b : R) (hk : ∀ x : R, k * x = x * k) :
    1 + k * circN k a b = (1 + k * a) * (1 + k * b) := by
  unfold circN
  have e1 : (1 + k * a) * (1 + k * b) = 1 + k * b + k * a + k * a * (k * b) := by
    rw [Semiring.right_distrib, Semiring.one_mul, Semiring.left_distrib, Semiring.mul_one]; grind
  have e2 : k * a * (k * b) = k * (k * a * b) := by
    rw [Semiring.mul_assoc k a, ← Semiring.mul_assoc a k b, ← hk a, Semiring.mul_assoc k a b,
      ← Semiring.mul_assoc k (k * a) b, Semiring.mul_assoc k k a, Semiring.mul_assoc]
  rw [e1, e2, Semiring.left_distrib, Semiring.left_distrib]; grind

theorem zero_circ (k a : R) : circN k 0 a = a := by
  unfold circN; rw [Semiring.mul_zero, Semiring.zero_mul]; grind

theorem circ_zero (k a : R) : circN k a 0 = a := by
  unfold circN; rw [Semiring.mul_zero]; grind

theorem order_gap (k a b : R) : circN k a b - circN k b a = k * (a * b - b * a) := by
  unfold circN
  rw [Ring.sub_eq_add_neg (a * b), Semiring.left_distrib, Ring.mul_neg, Semiring.mul_assoc k a b,
    Semiring.mul_assoc k b a]; grind

theorem assoc (k a b c : R) (hk : ∀ x : R, k * x = x * k) :
    circN k (circN k a b) c = circN k a (circN k b c) := by
  unfold circN
  have l : k * (a + b + k * a * b) * c = k * a * c + k * b * c + k * (k * a * b) * c := by
    rw [Semiring.left_distrib, Semiring.left_distrib, Semiring.right_distrib, Semiring.right_distrib]
  have r : k * a * (b + c + k * b * c) = k * a * b + k * a * c + k * a * (k * b * c) := by
    rw [Semiring.left_distrib, Semiring.left_distrib]
  have m : k * (k * a * b) * c = k * a * (k * b * c) := by
    have h1 : k * (k * a * b) * c = k * (k * (a * (b * c))) := by
      simp only [Semiring.mul_assoc]
    have h2 : k * a * (k * b * c) = k * (a * (k * (b * c))) := by
      simp only [Semiring.mul_assoc]
    have h3 : a * (k * (b * c)) = k * (a * (b * c)) := by
      rw [← Semiring.mul_assoc, ← hk a, Semiring.mul_assoc]
    rw [h1, h2, h3]
  rw [l, r, m]; grind

/-- The half turn: a slope that squares to −1 puts a ∘ a at slope −1, the identity's mirror. -/
theorem half_turn (k a u : R) (hk : ∀ x : R, k * x = x * k) (hu : 1 + k * a = u) (huu : u * u = -1) :
    1 + k * circN k a a = -1 := by
  rw [lift k a a hk, hu, huu]

/-- Two half turns (a full 4π) come home to slope 1. -/
theorem full_turn_home (k a u : R) (hk : ∀ x : R, k * x = x * k) (hu : 1 + k * a = u) (huu : u * u = -1) :
    1 + k * circN k (circN k a a) (circN k a a) = 1 := by
  rw [lift k _ _ hk, half_turn k a u hk hu huu, Ring.neg_mul, Semiring.one_mul, Ring.neg_neg]

end General

/-! ## Actual quaternions (integer entries) -/

/-- A quaternion w + x·i + y·j + z·k with integer entries. -/
structure Quat where
  w : Int
  x : Int
  y : Int
  z : Int
deriving DecidableEq, Repr

def Quat.add (p q : Quat) : Quat := ⟨p.w + q.w, p.x + q.x, p.y + q.y, p.z + q.z⟩
def Quat.mul (p q : Quat) : Quat :=
  ⟨p.w*q.w - p.x*q.x - p.y*q.y - p.z*q.z, p.w*q.x + p.x*q.w + p.y*q.z - p.z*q.y,
   p.w*q.y - p.x*q.z + p.y*q.w + p.z*q.x, p.w*q.z + p.x*q.y - p.y*q.x + p.z*q.w⟩
/-- The law at k = 1 on quaternions. -/
def Quat.circ (a b : Quat) : Quat := Quat.add (Quat.add a b) (Quat.mul a b)

def qi : Quat := ⟨0, 1, 0, 0⟩
def qj : Quat := ⟨0, 0, 1, 0⟩

/-- Order matters on quaternions: i·j = k but j·i = −k. -/
theorem quat_order_matters : Quat.mul qi qj ≠ Quat.mul qj qi := by decide

/-- a = i − 1 has slope 1 + a = i; a ∘ a = −2: a full 2π turn lands on the identity's mirror. -/
theorem quat_half_turn : Quat.circ ⟨-1, 1, 0, 0⟩ ⟨-1, 1, 0, 0⟩ = ⟨-2, 0, 0, 0⟩ := by decide

/-- ... and 4π comes home: (a ∘ a) ∘ (a ∘ a) = 0. -/
theorem quat_full_turn :
    Quat.circ (Quat.circ ⟨-1, 1, 0, 0⟩ ⟨-1, 1, 0, 0⟩) (Quat.circ ⟨-1, 1, 0, 0⟩ ⟨-1, 1, 0, 0⟩) = ⟨0, 0, 0, 0⟩ := by
  decide

end CircleOp.LawNonComm
#print axioms CircleOp.LawNonComm.lift
#print axioms CircleOp.LawNonComm.zero_circ
#print axioms CircleOp.LawNonComm.circ_zero
#print axioms CircleOp.LawNonComm.order_gap
#print axioms CircleOp.LawNonComm.assoc
#print axioms CircleOp.LawNonComm.half_turn
#print axioms CircleOp.LawNonComm.full_turn_home
#print axioms CircleOp.LawNonComm.quat_order_matters
#print axioms CircleOp.LawNonComm.quat_half_turn
#print axioms CircleOp.LawNonComm.quat_full_turn
