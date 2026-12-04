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

end LeaningHelix
