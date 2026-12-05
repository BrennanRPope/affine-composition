/-
  4.4.29.32.1.4 Own-zero tick: does axiom 2 give axiom 6's tick part?
  ===================================================================

  Companion: topics/4__gravity/4_4__time-study/4_4_29__the-hunt/4_4_29_32__why-complex/4_4_29_32_1__deriving-six-and-seven/
  4_4_29_32_1_4__own-zero-tick/README.md and its checks.py. Core Lean 4.37.0-rc1 only (no mathlib), no `sorry`.

  Axiom 6's one flag is its tick part: a frame's tick, which writes the next entry from the last two, counts as one of
  axiom 6's turns only if the last two entries are read as one two-part value. Round 6 (4.4.29.32.1.2) drew the rest of
  axiom 6 from axiom 2's own zero. Here the same reading is put on a frame's history.

  A. `tick_from_zero`: if moving the frame's zero by c moves both entries by c and the next entry by c, the tick sees
     only the step between the entries (built by the operation): next = now ∘ h(step).
  B. `tick_from_rest`: if, besides, moving the frame's zero of rate (its rest) by c moves the step by c, then
     h(step) = step ∘ w with one fixed w: next = now ∘ step ∘ w, the steady clock plus a constant pull.
  C. `dial0_tick`, `dual_tick`: on dial 0 over the integers that is next = 2·now − before + w, and on the pair
     (step, now) it is multiplication by the dual value 1 + ε after a shift by w: the last two entries are one two-part
     value, and the tick turns it.
  D. Misses kept. `meeting_loses`: reading the two entries as a meeting record (round 3 of 4.4.29.32.1.3) gives their
     product, which loses them. `spring_moves_zero`: a pull with a centre (a spring at a fixed place) depends on where
     the zero sits, so a pull has to come from relative places. `ring3_zero`: a pull toward neighbours keeps the own
     zero. `cubic2_zero`, `cubic2_not_linear`: so does a cubic pull, which isn't linear, so own zero alone doesn't make
     a pull linear.
-/
namespace OwnZeroTick

/-! ## A–B. A tick that can't tell where the frame's zero, or its rest, sits -/
section General
variable {X : Type} (op : X → X → X) (e : X) (inv : X → X)

/-- A tick that moves with the frame's zero sees only the step `inv x ∘ y` between the entries. -/
theorem tick_from_zero (assoc : ∀ a b c, op (op a b) c = op a (op b c)) (op_e : ∀ a, op a e = a)
    (op_inv : ∀ a, op a (inv a) = e) (inv_op : ∀ a, op (inv a) a = e)
    (T : X → X → X) (h : ∀ c x y, T (op c x) (op c y) = op c (T x y)) :
    ∀ x y, T x y = op x (T e (op (inv x) y)) := by
  intro x y
  have hx := h x e (op (inv x) y)
  rw [op_e, ← assoc, op_inv] at hx
  have ey : op e y = y := by rw [← op_inv y, assoc, inv_op, op_e]
  rw [ey] at hx
  exact hx

/-- If moving the frame's rest by c moves the step by c, the step rule is one fixed multiplication. -/
theorem tick_from_rest (op_e : ∀ a, op a e = a) (H : X → X) (h : ∀ c s, H (op c s) = op c (H s)) :
    ∀ s, H s = op s (H e) := by
  intro s
  have hs := h s e
  rw [op_e] at hs
  exact hs
end General

/-! ## C. Dial 0: the steady clock, and the dual turn -/
/-- On dial 0 the tick is next = now + step + w, with step = now − before. -/
def tick0 (w now before : Int) : Int := now + (now - before) + w

theorem dial0_tick (w now before : Int) : tick0 w now before = 2 * now - before + w := by
  simp only [tick0]; grind

/-- Both readings of A–B hold for `tick0`: moving the zero moves everything; moving the rest moves the step. -/
theorem tick0_zero (w c now before : Int) : tick0 w (c + now) (c + before) = c + tick0 w now before := by
  simp only [tick0]; grind
theorem tick0_rest (w c s now : Int) :
    tick0 w now (now - (c + s)) - now = c + (tick0 w now (now - s) - now) := by
  simp only [tick0]; grind

/-- Dual values (step, now): (a, b)·(c, d) = (a·c, a·d + b·c), with ε = (0, 1). -/
def dmul (x y : Int × Int) : Int × Int := (x.1 * y.1, x.1 * y.2 + x.2 * y.1)

/-- The tick on (step, now) is multiplication by 1 + ε after the step is shifted by the pull w. -/
theorem dual_tick (w s now : Int) :
    (s + w, tick0 w now (now - s)) = dmul (s + w, now) (1, 1) := by
  simp only [tick0, dmul, Prod.mk.injEq]
  constructor <;> grind

/-! ## D. Misses -/
/-- A meeting record of two numbers is their product, which can't tell (1, 6) from (2, 3). -/
theorem meeting_loses : (1 : Int) * 6 = 2 * 3 ∧ ((1 : Int), (6 : Int)) ≠ (2, 3) := by decide

/-- A spring with a centre at 0: next = 2·now − before − w·now. Moving the zero by 1 doesn't move it by 1. -/
def spring (w now before : Int) : Int := 2 * now - before - w * now
theorem spring_moves_zero : spring 1 (1 + 0) (1 + 0) ≠ 1 + spring 1 0 0 := by decide

/-- Three cells in a ring, each pulled toward its neighbours: the pull sees only differences. -/
def ring3 (w : Int) (x y : Int × Int × Int) : Int × Int × Int :=
  (2 * x.1 - y.1 + w * (x.2.1 - 2 * x.1 + x.2.2),
   2 * x.2.1 - y.2.1 + w * (x.2.2 - 2 * x.2.1 + x.1),
   2 * x.2.2 - y.2.2 + w * (x.1 - 2 * x.2.2 + x.2.1))
def shift3 (c : Int) (x : Int × Int × Int) : Int × Int × Int := (c + x.1, c + x.2.1, c + x.2.2)

/-- A pull toward neighbours keeps the frame's own zero. -/
theorem ring3_zero (w c : Int) (x y : Int × Int × Int) :
    ring3 w (shift3 c x) (shift3 c y) = shift3 c (ring3 w x y) := by
  simp only [ring3, shift3, Prod.mk.injEq]
  refine ⟨?_, ?_, ?_⟩ <;> grind

/-- A cubic pull toward one neighbour keeps the own zero too, and isn't linear: own zero doesn't force linearity. -/
def cubic2 (w : Int) (x y : Int × Int) : Int × Int :=
  (2 * x.1 - y.1 + w * (x.2 - x.1) ^ 3, 2 * x.2 - y.2 + w * (x.1 - x.2) ^ 3)
theorem cubic2_zero (w c : Int) (x y : Int × Int) :
    cubic2 w (c + x.1, c + x.2) (c + y.1, c + y.2) = (c + (cubic2 w x y).1, c + (cubic2 w x y).2) := by
  simp only [cubic2, Prod.mk.injEq]
  refine ⟨?_, ?_⟩ <;> grind
theorem cubic2_not_linear :
    cubic2 1 (2, 0) (0, 0) ≠ ((cubic2 1 (1, 0) (0, 0)).1 * 2, (cubic2 1 (1, 0) (0, 0)).2 * 2) := by decide
end OwnZeroTick
