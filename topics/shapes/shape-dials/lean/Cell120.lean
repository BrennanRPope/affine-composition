/-
  The 120-cell and the three dodecahedral gluings (DRAFT).

  A regular dodecahedron has three pentagons at each corner, so its dihedral angle θ and face corner α
  satisfy cos θ = c / (1 + c) with c = cos α. Gluing opposite faces with a twist of k × 36° makes edges meet
  m = 3, 5 or 2 at a time (k = 1, 3, 5), which forces θ = 360°/m.

  Proved here, with no `sorry`:
    * `cell_corner_120`: c = −1/3 gives cos θ = −1/2 (θ = 120°): the 120-cell's own cell, Poincaré's space.
    * `cell_corner_72`: c = 1/√5 gives cos θ = (√5 − 1)/4 = cos 72°: Seifert–Weber's hyperbolic dodecahedron.
    * `cell_corner_180`: c = −1/2 gives cos θ = −1 (θ = 180°): a hemisphere, projective 3-space.
    * `flat_corner`: the flat pentagon corner 108° has cos = (1 − √5)/4, giving cos θ = −1/√5 (θ ≈ 116.57°).
    * `incidences_120cell`: 120 cells × 30 edges = 1200 edges × 3 cells, 120 × 12 faces = 720 × 2, and the
      surface's alternating count 600 − 1200 + 720 − 120 = 0.
    * `gluing_chi`: corner classes − edge classes + 6 face pairs − 1 cell = 0 for all three gluings (5, 10),
      (1, 6), (10, 15).
  Numerical companions: shape-dials/cell120.py (9 checks; homology by Smith normal form there).
-/
import Mathlib

namespace MathlibMap.Cell120

/-- 120-cell / Poincaré: face corner with cos = −1/3 gives dihedral cos = −1/2. -/
theorem cell_corner_120 : ((-1 / 3 : ℝ)) / (1 + (-1 / 3)) = -1 / 2 := by
  norm_num

/-- Seifert–Weber: face corner with cos = 1/√5 gives dihedral cos = (√5 − 1)/4, the cosine of 72°. -/
theorem cell_corner_72 :
    (1 / Real.sqrt 5) / (1 + 1 / Real.sqrt 5) = (Real.sqrt 5 - 1) / 4 := by
  have hs : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have hp : 0 < Real.sqrt 5 := Real.sqrt_pos.mpr (by norm_num)
  have hs3 : Real.sqrt 5 ^ 3 = 5 * Real.sqrt 5 := by rw [pow_succ, hs]
  rw [div_eq_div_iff (by positivity) (by norm_num)]
  field_simp
  nlinarith [hs, hs3, hp]

/-- Projective 3-space: face corner with cos = −1/2 (120°) gives dihedral cos = −1 (180°). -/
theorem cell_corner_180 : ((-1 / 2 : ℝ)) / (1 + (-1 / 2)) = -1 := by
  norm_num

/-- The flat dodecahedron: cos 108° = (1 − √5)/4 gives dihedral cos = −1/√5. -/
theorem flat_corner :
    ((1 - Real.sqrt 5) / 4) / (1 + (1 - Real.sqrt 5) / 4) = -1 / Real.sqrt 5 := by
  have hs : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have hp : 0 < Real.sqrt 5 := Real.sqrt_pos.mpr (by norm_num)
  have h3 : Real.sqrt 5 < 5 := by nlinarith
  have hd : (5 - Real.sqrt 5) ≠ 0 := by linarith
  have hd4 : (1 + (1 - Real.sqrt 5) / 4) = (5 - Real.sqrt 5) / 4 := by ring
  rw [hd4, div_div_div_cancel_right₀ (by norm_num : (4 : ℝ) ≠ 0)]
  rw [div_eq_div_iff hd hp.ne']
  nlinarith [hs]

/-- Double counting on the 120-cell, and its surface's alternating count. -/
theorem incidences_120cell :
    120 * 30 = 1200 * 3 ∧ 120 * 12 = 720 * 2 ∧ (600 : ℤ) - 1200 + 720 - 120 = 0 := by
  norm_num

/-- χ = 0 for the three closed gluings (corner classes, edge classes). -/
theorem gluing_chi :
    (5 : ℤ) - 10 + 6 - 1 = 0 ∧ (1 : ℤ) - 6 + 6 - 1 = 0 ∧ (10 : ℤ) - 15 + 6 - 1 = 0 := by
  norm_num

end MathlibMap.Cell120
