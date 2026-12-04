/-
  4.4.20.1 A leaning helix: is a particle's speed the tilt of its clock?
  =====================================================================

  Companion: topics/4__gravity/4_4__time-study/4_4_20__grown-helix/4_4_20_1__leaning-helix/README.md.
  Core Lean 4.37.0-rc1 only (no mathlib), no `sorry`, no imports.

  A lean of a clock's time direction is a pair (a, b): the new time direction is a·(time) + b·(space), and its speed
  is b / a. Two ways to lean: circular (a² + b² = r², the way axiom 6's turns turn) or hyperbolic (a² − b² = 1).

  A. `circ_speed_unbounded`, `circ_clock_fast`: a circular lean has no speed limit (b / a passes any N, at whole-number
     points) and makes a moving clock run fast.
  B. `hyper_speed_below_one`, `hyper_clock_slow`, `hyper_compose`: a hyperbolic lean keeps every speed below 1, makes a
     moving clock run slow, and leans compose by multiplying, staying hyperbolic (speeds add as (u + v)/(1 + uv)).
  C. `tilted_phase`, `mass_shell`: a clock that turns at rate w along its own leaning time τ = a·t − b·x has, read in
     the frame, frequency w·a and a wave across space with wavenumber w·b, and (w·a)² − (w·b)² = w²: de Broglie's
     matter wave and the mass shell.
  D. `Wall`: is the operation's own wall the hyperbolic lean? With lift s (s = 1 + d, d an element of the circle
     operation; s = (1 + v)/(1 − v), Doppler factor squared, Relativity.dop_lift), the speed is v = (s − 1)/(s + 1).
     `light_iff_wall`: v = −1 exactly at the wall s = 0. `below_light_iff`: |v| < 1 exactly when s > 0;
     `past_wall`: |v| > 1 across it. `lean_hyperbola`: the lean (a, b) with a² = (s + 1)²/(4s), b² = (s − 1)²/(4s)
     is hyperbolic, a² − b² = 1. `clock_stops_near_wall`: the clock rate 1/a² = 4s/(s + 1)² goes below any ε
     near the wall. `undo_flips`: the undo s ↦ 1/s turns v into −v, so the other light speed sits at s = ∞, which no
     element reaches. `forced_hyperbola`: a real lean that stretches one light-cone axis by s and shrinks the other
     by 1/s (as the operation multiplies lifts) keeps no circle, only the hyperbola P·M (s² ≠ 1).
     Composition is velocity addition: Relativity.dop_vel.
-/
namespace LeaningHelix

/-! ## A. A circular lean: no speed limit, and moving clocks run fast -/

/-- On the circle a² + b² = r² (whole numbers) the speed b / a passes any N. -/
theorem circ_speed_unbounded (N : Int) (hN : 0 ≤ N) :
    ∃ a b r : Int, a * a + b * b = r * r ∧ 0 < a ∧ N * a < b := by
  refine ⟨2 * (2 * N + 2), (2 * N + 2) * (2 * N + 2) - 1, (2 * N + 2) * (2 * N + 2) + 1, by grind, by omega, ?_⟩
  have e : (2 * N + 2) * (2 * N + 2) - 1 - N * (2 * (2 * N + 2)) = 4 * N + 3 := by grind
  omega

/-- A circular lean shortens the frame's time per tick of the moving clock: a < r, so it runs fast. -/
theorem circ_clock_fast (a b r : Int) (h : a * a + b * b = r * r) (hb : b ≠ 0) : a * a < r * r := by
  have : 0 < b * b := by
    rcases Int.lt_or_gt_of_ne hb with hb | hb
    · have := Int.mul_pos (Int.neg_pos_of_neg hb) (Int.neg_pos_of_neg hb); rw [Int.neg_mul_neg] at this; exact this
    · exact Int.mul_pos hb hb
  omega

/-! ## B. A hyperbolic lean: every speed below 1, moving clocks run slow -/

/-- On the hyperbola a² − b² = 1 the speed b / a stays below 1: b² < a². -/
theorem hyper_speed_below_one (a b : Rat) (h : a * a - b * b = 1) : b * b < a * a := by grind

/-- A hyperbolic lean (a > 0) stretches the frame's time per tick of the moving clock: a ≥ 1, so it runs slow. -/
theorem hyper_clock_slow (a b : Rat) (h : a * a - b * b = 1) (ha : 0 < a) : 1 ≤ a := by
  have hb : 0 ≤ b * b := by
    rcases @Rat.le_total 0 b with hb | hb
    · exact Rat.mul_nonneg hb hb
    · have := Rat.mul_nonneg (show 0 ≤ -b by grind) (show 0 ≤ -b by grind)
      grind
  rcases @Rat.le_total 1 a with h1 | h1
  · exact h1
  · have m : a * a ≤ a * 1 := Rat.mul_le_mul_of_nonneg_left h1 (Rat.le_of_lt ha)
    grind

/-- Two hyperbolic leans compose by multiplying and stay on the hyperbola. -/
theorem hyper_compose (a₁ b₁ a₂ b₂ : Rat) (h₁ : a₁ * a₁ - b₁ * b₁ = 1) (h₂ : a₂ * a₂ - b₂ * b₂ = 1) :
    (a₁ * a₂ + b₁ * b₂) * (a₁ * a₂ + b₁ * b₂) - (a₁ * b₂ + b₁ * a₂) * (a₁ * b₂ + b₁ * a₂) = 1 := by
  have e : (a₁ * a₂ + b₁ * b₂) * (a₁ * a₂ + b₁ * b₂) - (a₁ * b₂ + b₁ * a₂) * (a₁ * b₂ + b₁ * a₂)
      = (a₁ * a₁ - b₁ * b₁) * (a₂ * a₂ - b₂ * b₂) := by grind
  rw [e, h₁, h₂]; grind

/-! ## C. The leaning clock's phase: a matter wave on the mass shell -/

/-- The moving clock's own time, read at frame time t and place x. -/
def ownTime (a b t x : Rat) : Rat := a * t - b * x

/-- Read in the frame, the clock's phase w·τ climbs at rate w·a in time and falls at rate w·b across space. -/
theorem tilted_phase (w a b t x d : Rat) :
    w * ownTime a b (t + d) x - w * ownTime a b t x = (w * a) * d ∧
    w * ownTime a b t (x + d) - w * ownTime a b t x = -((w * b) * d) := by
  simp only [ownTime]; constructor <;> grind

/-- Frequency w·a and wavenumber w·b sit on the mass shell: (w·a)² − (w·b)² = w². -/
theorem mass_shell (w a b : Rat) (h : a * a - b * b = 1) :
    (w * a) * (w * a) - (w * b) * (w * b) = w * w := by
  have e : (w * a) * (w * a) - (w * b) * (w * b) = w * w * (a * a - b * b) := by grind
  rw [e, h]; grind

/-! ## D. The operation's wall is the hyperbolic lean's light speed -/

namespace Wall

/-- The speed of the lean with lift s: v = (s − 1)/(s + 1). -/
def speed (s : Rat) : Rat := (s - 1) / (s + 1)

/-- The speed is light (−1) exactly at the operation's wall s = 0. -/
theorem light_iff_wall (s : Rat) (h : s + 1 ≠ 0) : speed s = -1 ↔ s = 0 := by
  unfold speed
  constructor
  · intro e
    have : (s - 1) / (s + 1) * (s + 1) = -1 * (s + 1) := by rw [e]
    rw [Rat.div_mul_cancel h] at this; grind
  · intro e; subst e; grind

/-- Below light exactly on the wall's near side: (s − 1)² < (s + 1)² iff s > 0. -/
theorem below_light_iff (s : Rat) : (s - 1) * (s - 1) < (s + 1) * (s + 1) ↔ 0 < s := by
  constructor <;> intro h <;> grind

/-- Across the wall (s < 0) the speed passes light. -/
theorem past_wall (s : Rat) (h : s < 0) : (s + 1) * (s + 1) < (s - 1) * (s - 1) := by grind

/-- The lean is hyperbolic: (s + 1)²/(4s) − (s − 1)²/(4s) = 1. -/
theorem lean_hyperbola (s : Rat) (h : s ≠ 0) :
    (s + 1) * (s + 1) / (4 * s) - (s - 1) * (s - 1) / (4 * s) = 1 := by
  have h4 : 4 * s ≠ 0 := by grind
  grind

/-- Near the wall the moving clock's rate squared, 4s/(s + 1)², falls below any ε: the clock stops at light. -/
theorem clock_stops_near_wall (ε : Rat) (hε : 0 < ε) :
    ∃ s : Rat, 0 < s ∧ 4 * s < ε * ((s + 1) * (s + 1)) := by
  refine ⟨ε / 8, by grind, ?_⟩
  have h1 : 0 ≤ ε / 8 := by grind
  have h2 : 1 ≤ (ε / 8 + 1) * (ε / 8 + 1) := by
    have := Rat.mul_nonneg h1 h1; grind
  have h3 : ε * 1 ≤ ε * ((ε / 8 + 1) * (ε / 8 + 1)) := Rat.mul_le_mul_of_nonneg_left h2 (by grind)
  grind

/-- The undo 1/s reverses the speed: the other light speed sits at s = ∞. -/
theorem undo_flips (s : Rat) (h : s ≠ 0) (h1 : s + 1 ≠ 0) : speed (1 / s) = -speed s := by
  unfold speed
  have e1 : 1 / s - 1 = (1 - s) / s := by grind
  have e2 : 1 / s + 1 = (1 + s) / s := by grind
  rw [e1, e2]; grind

/-- A real squeeze (P, M) ↦ (sP, M/s) with s² ≠ 1 keeps a quadratic form only if it is β·P·M: no circle, only the hyperbola. -/
theorem forced_hyperbola (s α β γ : Rat) (hs : s ≠ 0) (h1 : s * s ≠ 1)
    (keep : ∀ P M : Rat, α * (s * P) * (s * P) + β * (s * P) * (M / s) + γ * (M / s) * (M / s)
                          = α * P * P + β * P * M + γ * M * M) :
    α = 0 ∧ γ = 0 := by
  have hα := keep 1 0
  have hγ := keep 0 1
  simp only [Rat.mul_zero, Rat.zero_mul, Rat.add_zero, Rat.zero_add, Rat.mul_one] at hα hγ
  constructor
  · have : α * (s * s - 1) = 0 := by grind
    rcases Rat.mul_eq_zero.mp this with h | h
    · exact h
    · exact absurd (by grind) h1
  · have e : γ * (1 / s) * (1 / s) * (s * s) = γ := by
      have : (1 / s) * s = 1 := by rw [Rat.div_mul_cancel hs]
      grind
    have : γ * (1 - s * s) = 0 := by grind
    rcases Rat.mul_eq_zero.mp this with h | h
    · exact h
    · exact absurd (by grind) h1

end Wall

end LeaningHelix
