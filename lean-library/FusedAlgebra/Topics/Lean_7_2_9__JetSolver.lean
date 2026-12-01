/-
  7.2.9 The jet solver
  ====================

  Companion: topics/7__pure-math/7_2_9__jet-solver/README.md, jets.py and checks.py.
  Core Lean 4.37.0-rc1 only (no mathlib), no `sorry`. `grind` does the ring arithmetic.

  Brennan (Dec 1, 2026): a usable algebra, with a geometric view, for solving differential
  equations, with the tools as simple as they can be.

  A jet of order 1 with step k is a value and a rate, a + b·ε with ε² = k·ε; it is the same thing
  as two samples k apart, a and a + k·b. What is proved here, all at order 1:

    1. The corner (`eps_corner`): with ε² = k·ε, (a + bε)(c + dε) = ac + (ad + bc + k·bd)ε.
    2. Samples (`sample_hom`): reading the far sample a + k·b turns that product into plain
       multiplication, so the jet ring is two copies of the number line side by side.
    3. The discrete product rule (`product_rule_step`): one step of f·g grows by
       f·Δg + g·Δf + Δf·Δg, the rectangle and its corner.
    4. The law (`rates_by_law`): stepping by relative rates r and s multiplies the values, and
       the product steps by the relative rate r ∘ₖ s = r + s + k·r·s.
    5. The steps of an equation y' = λy (over a field):
       - the implicit step's slope is the lift of the law's inverse (`backward_is_law_inverse`),
         and the law's inverse undoes the law (`law_inv_cancel`) away from the wall;
       - the explicit step is not undone by running time backwards (`forward_reversed`), the
         symmetric step is (`symmetric_reversed`).

  What is not proved here: the higher orders (Newton's form, the falling-factorial product, the
  exact power rule D t^(j) = j t^(j−1), the inverse's sample pivots) and every numerical claim
  (the oscillator, the heat equation, the contest integrals). Those are checked in checks.py.
-/
import FusedAlgebra.Lean_0_1__Base

namespace JetSolver

open Lean.Grind
open CircleOp

set_option linter.unusedSectionVars false

section Ring
variable {R : Type} [CommRing R]

/-- The step's corner: if ε² = k·ε then (a + bε)(c + dε) = ac + (ad + bc + k·bd)ε. -/
theorem eps_corner (k a b c d e : R) (h : e * e = k * e) :
    (a + b * e) * (c + d * e) = a * c + (a * d + b * c + k * b * d) * e := by
  have h1 : (a + b * e) * (c + d * e) = a * c + (a * d + b * c) * e + b * d * (e * e) := by grind
  rw [h1, h]
  grind

/-- Reading the far sample a + k·b is a ring map: the corner product becomes plain multiplication. -/
theorem sample_hom (k a b c d : R) :
    a * c + k * (a * d + b * c + k * b * d) = (a + k * b) * (c + k * d) := by
  grind

/-- One step of a rectangle f × g: Δ(fg) = f·Δg + g·Δf + Δf·Δg. -/
theorem product_rule_step (f0 f1 g0 g1 : R) :
    f1 * g1 - f0 * g0 = f0 * (g1 - g0) + g0 * (f1 - f0) + (f1 - f0) * (g1 - g0) := by
  grind

/-- Relative rates on one step combine by the law: if f steps by rate r and g by rate s, then
    f·g steps by rate r ∘ₖ s. -/
theorem rates_by_law (k f g r s : R) :
    (f + k * (r * f)) * (g + k * (s * g)) = f * g + k * (circK k r s * (f * g)) := by
  unfold circK
  grind

/-- The explicit step run forward and then with time reversed leaves 1 − k²λ², not 1. -/
theorem forward_reversed (k l : R) : (1 + k * l) * (1 + k * (-l)) = 1 - k * k * l * l := by
  grind

end Ring

section Field
variable {K : Type} [Field K]

/-- The law's inverse with dial k (Brennan's div-minus): −a/(1 + k·a). -/
def lawInv (k a : K) : K := -a / (1 + k * a)

/-- The law's inverse undoes the law, everywhere off the wall 1 + k·a = 0. -/
theorem law_inv_cancel (k a : K) (h : 1 + k * a ≠ 0) : circK k a (lawInv k a) = 0 := by
  unfold circK lawInv
  grind

/-- The implicit (backward) step y(t) = y(t + k) − k·λ·y(t + k) has slope 1/(1 − kλ); that slope
    is the lift of the law's inverse of −λ. -/
theorem backward_is_law_inverse (k l : K) (h : 1 - k * l ≠ 0) :
    (1 + k * lawInv k (-l)) * (1 - k * l) = 1 := by
  unfold lawInv
  grind

/-- The symmetric step (half forward, half back, written here with the half step k) is undone by
    running time backwards: m(λ)·m(−λ) = 1. -/
theorem symmetric_reversed (k l : K) (h1 : 1 - k * l ≠ 0) (h2 : 1 + k * l ≠ 0) :
    ((1 + k * l) / (1 - k * l)) * ((1 + k * (-l)) / (1 - k * (-l))) = 1 := by
  grind

end Field

end JetSolver
