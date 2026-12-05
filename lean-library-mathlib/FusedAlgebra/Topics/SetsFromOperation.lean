module

public import Mathlib

/-!
# Sets from the operation (page 7.1.5.1)

The operation `a ∘ₖ b = a + b + k·a·b`, read on the sizes of sets: which set operations come out
of it, and which do not. This file uses Mathlib (it says so here, as the repo's convention asks)
and is built with `lean-library-mathlib/`. Its core-Lean half is
`lean-library/FusedAlgebra/Topics/Lean_7_1_5_1__SetsFromOperation.lean`.

## Main results

1. **Picks.** `Picks K α β = α ⊕ β ⊕ (K × α × β)`: an item of `α` alone, an item of `β` alone,
   or a pair carrying one of `k` tags. Its size is `a ∘ₖ b` (`card_picks`). With one tag it is
   "at most one from each set, something picked" (`picks_one_equiv`), and the lift is the
   product of pointed sets (`liftEquiv`, `card_lift`). The Cartesian product is the cross
   term: dial 1 minus dial 0 (`card_prod_eq_dial_gap`).
2. **Units.** Dial `k` on sets is dial 1 on sets copied `k` times (`unitsEquiv`), so
   `k · (a ∘ₖ b) = (k·a) ∘₁ (k·b)` (`card_units`).
3. **Power sets.** Subsets of `α ⊕ β` are pairs of subsets (`powEquiv`), so nonempty-subset
   counts combine by `∘₁` (`card_nonempty_subsets`); `n` single items give `2ⁿ − 1`
   (`ones_compose`).
4. **Unions inside a universe (negative dial).** In a finite universe `U × V` of size `N`, the
   cylinder sets `A × V` and `U × B` (independent by construction) have union of size `x ∘ₖ y`
   with `k = −1/N` (`card_union_cyl`), intersection `x·y/N`, the cross term
   (`card_inter_cyl`), and symmetric difference at `k = −2/N` (`card_symmDiff_cyl`). The slope
   `1 + k·x` is the complement's share (`slope_is_share`, `compl_cyl`), and the wall is the
   whole universe (`wall_is_universe`).
5. **A miss, kept.** For sets that overlap freely, the size of a union is not a function of the
   two sizes (`union_not_of_sizes`). The operation sees sizes only, so it gives unions only where
   the shape fixes the overlap (independence).
6. **Infinite sizes.** For cardinals, if either size is infinite, every whole-number dial gives
   the larger size, `a ∘ₖ b = max a b` (`op_infinite`): the dial disappears. Mathlib's cardinals
   use choice.
7. **Tie to the tensor product (C107, C108).** For a field `F`,
   `dim ((F × V) ⊗ (F × W)) = 1 + (v ∘₁ w)` (`finrank_slope_joint`): the joint of two slope
   spaces (one unit plus the values) has size one plus the operation of the value sizes, the
   same count as the pointed product in 1.
8. **Freely overlapping sets.** Every union is the operation at the overlap dial
   `k = −|A ∩ B|/(|A|·|B|)` (`card_union_overlap`): disjoint sets sit at dial 0, nested sets at
   `−1/|B|` with the bigger set as the wall (`overlapDial_disjoint`, `overlapDial_nested`), and the
   dial is held in Fréchet's window (`overlap_window`). The miss: one dial cannot chain three sets
   that overlap freely (`three_way_miss`).
9. **Infinite sets, measured.** In a finite measure space of size `N`, independent sets have union
   `μ A ∘ₖ μ B` at `k = −1/N` (`measure_union_indep`): measuring instead of counting brings the
   dial back for infinite sets.

All of this is known mathematics (counting, inclusion–exclusion for independent events, cardinal
arithmetic, the dimension of a tensor product, Fréchet's bounds, measure of a union). The readings on the dial (units, the negative dial
as one over the universe size, the wall as the universe) are ours.
-/

@[expose] public section

namespace SetsFromOperation

open Finset

/-- The operation `a ∘ₖ b = a + b + k·a·b`, in any commutative semiring (whole numbers, fractions,
cardinals). -/
def op {R : Type*} [CommSemiring R] (k a b : R) : R := a + b + k * a * b

theorem op_def {R : Type*} [CommSemiring R] (k a b : R) : op k a b = a + b + k * a * b := rfl

/-- The lift: slopes multiply, `1 + k (a ∘ₖ b) = (1 + k a)(1 + k b)`. -/
theorem op_lift {R : Type*} [CommSemiring R] (k a b : R) :
    1 + k * op k a b = (1 + k * a) * (1 + k * b) := by
  unfold op; ring

/-! ## 1. Picks: the operation on finite sets -/

/-- `α ⊕ β ⊕ (K × α × β)`: one of `α` alone, one of `β` alone, or a pair with one of `k` tags. -/
abbrev Picks (K α β : Type*) := α ⊕ β ⊕ (K × α × β)

variable {K α β : Type*} [Fintype K] [Fintype α] [Fintype β]

/-- **The size of the picks is the operation:** `|Picks K α β| = a ∘ₖ b`. -/
theorem card_picks :
    Fintype.card (Picks K α β) =
      op (Fintype.card K) (Fintype.card α) (Fintype.card β) := by
  simp only [Fintype.card_sum, Fintype.card_prod, op]; ring

/-- With one tag, the picks are "at most one item of `α`, at most one of `β`, something picked":
the pairs of options other than `(none, none)`. -/
def picks_one_equiv :
    Picks Unit α β ≃ {p : Option α × Option β // p ≠ (none, none)} where
  toFun
    | .inl a => ⟨(some a, none), by simp⟩
    | .inr (.inl b) => ⟨(none, some b), by simp⟩
    | .inr (.inr (_, a, b)) => ⟨(some a, some b), by simp⟩
  invFun
    | ⟨(some a, none), _⟩ => .inl a
    | ⟨(none, some b), _⟩ => .inr (.inl b)
    | ⟨(some a, some b), _⟩ => .inr (.inr ((), a, b))
    | ⟨(none, none), h⟩ => absurd rfl h
  left_inv x := by rcases x with a | b | ⟨_, a, b⟩ <;> rfl
  right_inv p := by
    rcases p with ⟨⟨_ | a, _ | b⟩, h⟩
    · exact absurd rfl h
    all_goals rfl

/-- **The lift on sets:** one empty pick plus `k` copies of the picks is the product of the two
pointed, tagged sets: `1 + K × (A ∘ₖ B) ≃ (1 + K × A) × (1 + K × B)`. -/
def liftEquiv : Option (K × Picks K α β) ≃ Option (K × α) × Option (K × β) where
  toFun
    | none => (none, none)
    | some (c, .inl a) => (some (c, a), none)
    | some (c, .inr (.inl b)) => (none, some (c, b))
    | some (c, .inr (.inr (c', a, b))) => (some (c, a), some (c', b))
  invFun
    | (none, none) => none
    | (some (c, a), none) => some (c, .inl a)
    | (none, some (c, b)) => some (c, .inr (.inl b))
    | (some (c, a), some (c', b)) => some (c, .inr (.inr (c', a, b)))
  left_inv x := by rcases x with _ | ⟨c, a | b | ⟨c', a, b⟩⟩ <;> rfl
  right_inv p := by rcases p with ⟨_ | ⟨c, a⟩, _ | ⟨c', b⟩⟩ <;> rfl

/-- The lift as a count, read off the bijection; with `op_lift` it is
`1 + k (a ∘ₖ b) = (1 + k a)(1 + k b)`. -/
theorem card_lift :
    Fintype.card (Option (K × Picks K α β)) = Fintype.card (Option (K × α) × Option (K × β)) :=
  Fintype.card_congr liftEquiv

/-- **The Cartesian product is the cross term:** dial 1 minus dial 0 (disjoint union). -/
theorem card_prod_eq_dial_gap :
    Fintype.card (α × β) =
      op 1 (Fintype.card α) (Fintype.card β) - op 0 (Fintype.card α) (Fintype.card β) := by
  simp only [op, Fintype.card_prod, one_mul, zero_mul, add_zero, Nat.add_sub_cancel_left]

/-! ## 2. Units: dial k is dial 1 on copied sets -/

/-- `K × Picks K α β ≃ Picks 1 (K × α) (K × β)`: tagging each pick by a copy is the same as
copying both sets `k` times and picking at dial 1. -/
def unitsEquiv : K × Picks K α β ≃ Picks Unit (K × α) (K × β) where
  toFun
    | (c, .inl a) => .inl (c, a)
    | (c, .inr (.inl b)) => .inr (.inl (c, b))
    | (c, .inr (.inr (c', a, b))) => .inr (.inr ((), (c, a), (c', b)))
  invFun
    | .inl (c, a) => (c, .inl a)
    | .inr (.inl (c, b)) => (c, .inr (.inl b))
    | .inr (.inr (_, (c, a), (c', b))) => (c, .inr (.inr (c', a, b)))
  left_inv x := by rcases x with ⟨c, a | b | ⟨c', a, b⟩⟩ <;> rfl
  right_inv y := by rcases y with ⟨c, a⟩ | ⟨c, b⟩ | ⟨_, ⟨c, a⟩, ⟨c', b⟩⟩ <;> rfl

/-- **Units, as a count:** `k · (a ∘ₖ b) = (k·a) ∘₁ (k·b)`. -/
theorem card_units :
    Fintype.card K * op (Fintype.card K) (Fintype.card α) (Fintype.card β) =
      op 1 (Fintype.card K * Fintype.card α) (Fintype.card K * Fintype.card β) := by
  unfold op; ring

/-! ## 3. Power sets: the lift from dial 0 to dial 1 -/

/-- Subsets of a disjoint union are pairs of subsets. -/
def powEquiv : (α ⊕ β → Prop) ≃ (α → Prop) × (β → Prop) :=
  Equiv.sumArrowEquivProdArrow α β Prop

/-- **Nonempty subsets combine by `∘₁`:** with `s(n) = 2ⁿ − 1`, `s(a + b) = s(a) ∘₁ s(b)`. -/
theorem card_nonempty_subsets (a b : ℕ) :
    2 ^ (a + b) - 1 = op 1 (2 ^ a - 1) (2 ^ b - 1) := by
  have ha : 1 ≤ 2 ^ a := Nat.one_le_two_pow
  have hb : 1 ≤ 2 ^ b := Nat.one_le_two_pow
  have h := op_lift (1 : ℕ) (2 ^ a - 1) (2 ^ b - 1)
  simp only [one_mul] at h
  rw [Nat.add_sub_of_le ha, Nat.add_sub_of_le hb, ← pow_add] at h
  omega

/-- The power set count of a disjoint union, from the bijection. -/
theorem card_pow_sum :
    Fintype.card (Finset (α ⊕ β)) = Fintype.card (Finset α) * Fintype.card (Finset β) := by
  simp [Fintype.card_finset, Fintype.card_sum, pow_add]

/-- `n` single items, composed by `∘₁`, give `2ⁿ − 1`: the nonempty corners of the `n`-cube. -/
theorem ones_compose (n : ℕ) :
    (List.replicate n (1 : ℕ)).foldr (op 1) 0 = 2 ^ n - 1 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [List.replicate_succ, List.foldr_cons, ih, op]
    have : 1 ≤ 2 ^ n := Nat.one_le_two_pow
    rw [pow_succ]; omega

/-! ## 4. Unions inside a universe: the negative dial -/

section Universe

variable {σ τ : Type*} [DecidableEq σ] [DecidableEq τ]
variable (U : Finset σ) (V : Finset τ) (A : Finset σ) (B : Finset τ)

theorem cyl_inter (hA : A ⊆ U) (hB : B ⊆ V) : (A ×ˢ V) ∩ (U ×ˢ B) = A ×ˢ B := by
  rw [product_inter_product, inter_eq_left.mpr hA, inter_eq_right.mpr hB]

/-- **Intersection is the cross term:** `|A×V ∩ U×B| · N = |A×V| · |U×B|`. -/
theorem card_inter_cyl (hA : A ⊆ U) (hB : B ⊆ V) :
    (#((A ×ˢ V) ∩ (U ×ˢ B)) : ℚ) * (#U * #V) = #(A ×ˢ V) * #(U ×ˢ B) := by
  rw [cyl_inter U V A B hA hB]; simp only [card_product]; push_cast; ring

/-- **Union is the operation at the dial `−1/N`**, `N = |U × V|`, for the independent cylinder sets
`A × V` and `U × B`. -/
theorem card_union_cyl (hA : A ⊆ U) (hB : B ⊆ V) (hN : (#U : ℚ) * #V ≠ 0) :
    (#((A ×ˢ V) ∪ (U ×ˢ B)) : ℚ) =
      op (-1 / ((#U : ℚ) * #V)) (#(A ×ˢ V) : ℚ) (#(U ×ˢ B) : ℚ) := by
  have h := card_union_add_card_inter (A ×ˢ V) (U ×ˢ B)
  rw [cyl_inter U V A B hA hB] at h
  have h' : (#((A ×ˢ V) ∪ (U ×ˢ B)) : ℚ) + #(A ×ˢ B) = #(A ×ˢ V) + #(U ×ˢ B) := by
    exact_mod_cast h
  simp only [card_product, Nat.cast_mul] at h' ⊢
  have h1 : ((#U : ℚ) * #V) * ((#U : ℚ) * #V)⁻¹ = 1 := mul_inv_cancel₀ hN
  have key : (-1 / ((#U : ℚ) * #V)) * (#A * #V) * (#U * #B) = -((#A : ℚ) * #B) := by
    linear_combination (-((#A : ℚ) * #B)) * h1
  rw [op, key]; linarith

/-- **Symmetric difference is the operation at the dial `−2/N`.** -/
theorem card_symmDiff_cyl (hA : A ⊆ U) (hB : B ⊆ V) (hN : (#U : ℚ) * #V ≠ 0) :
    (#(symmDiff (A ×ˢ V) (U ×ˢ B)) : ℚ) =
      op (-2 / ((#U : ℚ) * #V)) (#(A ×ˢ V) : ℚ) (#(U ×ˢ B) : ℚ) := by
  have hs : symmDiff (A ×ˢ V) (U ×ˢ B) = ((A ×ˢ V) ∪ (U ×ˢ B)) \ ((A ×ˢ V) ∩ (U ×ˢ B)) :=
    symmDiff_eq_sup_sdiff_inf _ _
  have hsub : (A ×ˢ V) ∩ (U ×ˢ B) ⊆ (A ×ˢ V) ∪ (U ×ˢ B) := inter_subset_union
  have h := card_union_add_card_inter (A ×ˢ V) (U ×ˢ B)
  have hc : (#(symmDiff (A ×ˢ V) (U ×ˢ B)) : ℚ) =
      #((A ×ˢ V) ∪ (U ×ˢ B)) - #((A ×ˢ V) ∩ (U ×ˢ B)) := by
    rw [hs, card_sdiff_of_subset hsub, Nat.cast_sub (card_le_card hsub)]
  have h' : (#((A ×ˢ V) ∪ (U ×ˢ B)) : ℚ) + #((A ×ˢ V) ∩ (U ×ˢ B)) =
      #(A ×ˢ V) + #(U ×ˢ B) := by
    exact_mod_cast h
  rw [cyl_inter U V A B hA hB] at hc h'
  simp only [card_product, Nat.cast_mul] at hc h' ⊢
  have h1 : ((#U : ℚ) * #V) * ((#U : ℚ) * #V)⁻¹ = 1 := mul_inv_cancel₀ hN
  have key : (-2 / ((#U : ℚ) * #V)) * (#A * #V) * (#U * #B) = -2 * ((#A : ℚ) * #B) := by
    linear_combination (-2 * ((#A : ℚ) * #B)) * h1
  rw [hc, op, key]; linarith

/-- **The slope is the complement's share:** `1 + k·x = |complement| / N` at `k = −1/N`, and the
complement of a union of cylinders is the product of the complements. -/
theorem compl_cyl :
    (U ×ˢ V) \ ((A ×ˢ V) ∪ (U ×ˢ B)) = (U \ A) ×ˢ (V \ B) := by
  ext ⟨x, y⟩; simp only [mem_sdiff, mem_union, mem_product]; tauto

theorem slope_is_share (hN : (#U : ℚ) * #V ≠ 0) (hA : A ⊆ U) :
    1 + (-1 / ((#U : ℚ) * #V)) * (#(A ×ˢ V) : ℚ) = #((U \ A) ×ˢ V) / ((#U : ℚ) * #V) := by
  simp only [card_product, card_sdiff_of_subset hA, Nat.cast_mul]
  rw [Nat.cast_sub (card_le_card hA)]
  have h1 : ((#U : ℚ) * #V) * ((#U : ℚ) * #V)⁻¹ = 1 := mul_inv_cancel₀ hN
  linear_combination (-1 : ℚ) * h1

/-- **The wall is the universe:** at the dial `−1/N` the wall `−1/k = N` absorbs everything. -/
theorem wall_is_universe (N y : ℚ) (hN : N ≠ 0) : op (-1 / N) N y = N := by
  unfold op; field_simp; ring

end Universe

/-- **A miss, kept: the size of a union is not a function of the sizes.** Two pairs of subsets of a
two-point set with the same sizes, `1` and `1`, whose unions have sizes `1` and `2`. -/
theorem union_not_of_sizes :
    ∃ A B A' B' : Finset (Fin 2), #A = #A' ∧ #B = #B' ∧ #(A ∪ B) ≠ #(A' ∪ B') :=
  ⟨{0}, {0}, {0}, {1}, by decide⟩

/-! ## 5. Infinite sizes: the dial disappears -/

open Cardinal in
/-- **For infinite sizes every whole-number dial gives the larger size:** `a ∘ₖ b = max a b`. -/
theorem op_infinite (k : ℕ) {a b : Cardinal} (ha : ℵ₀ ≤ a) :
    op (k : Cardinal) a b = max a b := by
  unfold op
  rcases Nat.eq_zero_or_pos k with rfl | hk
  · simp only [Nat.cast_zero, zero_mul, add_zero]; exact Cardinal.add_eq_max ha
  rcases eq_or_ne b 0 with rfl | hb
  · simp only [mul_zero, add_zero]; exact (max_eq_left (zero_le ..)).symm
  have hk0 : (k : Cardinal) ≠ 0 := by exact_mod_cast hk.ne'
  have hka : (k : Cardinal) * a = a := by
    have hkl : (k : Cardinal) < ℵ₀ := by
      first
        | exact Cardinal.natCast_lt_aleph0
        | exact Cardinal.natCast_lt_aleph0 k
        | simp
    rw [mul_comm]; exact Cardinal.mul_eq_left ha (le_trans hkl.le ha) hk0
  have hmax : ℵ₀ ≤ max a b := le_trans ha (le_max_left _ _)
  rw [hka, Cardinal.mul_eq_max_of_aleph0_le_left ha hb, Cardinal.add_eq_max ha,
    Cardinal.add_eq_max hmax, max_self]

/-! ## 6. Tie to the tensor product -/

/-- **The joint of two slope spaces:** `dim ((F × V) ⊗ (F × W)) = 1 + (v ∘₁ w)`. -/
theorem finrank_slope_joint (F V W : Type*) [Field F] [AddCommGroup V] [Module F V]
    [AddCommGroup W] [Module F W] [FiniteDimensional F V] [FiniteDimensional F W] :
    Module.finrank F (TensorProduct F (F × V) (F × W)) =
      1 + op 1 (Module.finrank F V) (Module.finrank F W) := by
  rw [Module.finrank_tensorProduct, Module.finrank_prod, Module.finrank_prod,
    Module.finrank_self, op]
  ring

/-! ## 7. Freely overlapping sets: the dial reads the overlap -/

section Overlap

variable {σ : Type*} [DecidableEq σ]

/-- The overlap dial of two finite sets: `k = −|A ∩ B| / (|A|·|B|)`. -/
def overlapDial (A B : Finset σ) : ℚ := -(#(A ∩ B) : ℚ) / ((#A : ℚ) * #B)

/-- **Every union is the operation at the overlap dial:** `|A ∪ B| = |A| ∘ₖ |B|` with
`k = −|A ∩ B| / (|A|·|B|)`. The dial is not fixed by the sizes; it measures how much the sets
share. -/
theorem card_union_overlap (A B : Finset σ) (hA : A.Nonempty) (hB : B.Nonempty) :
    (#(A ∪ B) : ℚ) = op (overlapDial A B) (#A : ℚ) (#B : ℚ) := by
  have h := card_union_add_card_inter A B
  have h' : (#(A ∪ B) : ℚ) + #(A ∩ B) = #A + #B := by exact_mod_cast h
  have ha : (#A : ℚ) ≠ 0 := by exact_mod_cast hA.card_pos.ne'
  have hb : (#B : ℚ) ≠ 0 := by exact_mod_cast hB.card_pos.ne'
  have hab : (#A : ℚ) * #B ≠ 0 := mul_ne_zero ha hb
  have key : overlapDial A B * #A * #B = -(#(A ∩ B) : ℚ) := by
    calc overlapDial A B * #A * #B
        = (-(#(A ∩ B) : ℚ) / ((#A : ℚ) * #B)) * ((#A : ℚ) * #B) := by
          unfold overlapDial; ring
      _ = -(#(A ∩ B) : ℚ) := div_mul_cancel₀ _ hab
  rw [op, key]; linarith

/-- **Disjoint sets sit at dial 0:** plain adding. -/
theorem overlapDial_disjoint (A B : Finset σ) (h : Disjoint A B) : overlapDial A B = 0 := by
  simp [overlapDial, disjoint_iff_inter_eq_empty.mp h]

/-- **Nested sets sit at dial `−1/|B|`:** the bigger set is the wall, and it absorbs the smaller
(`wall_is_universe`). -/
theorem overlapDial_nested (A B : Finset σ) (hA : A.Nonempty) (h : A ⊆ B) :
    overlapDial A B = -1 / (#B : ℚ) := by
  have ha : (#A : ℚ) ≠ 0 := by exact_mod_cast hA.card_pos.ne'
  have hb : (#B : ℚ) ≠ 0 := by exact_mod_cast (hA.mono h).card_pos.ne'
  rw [overlapDial, inter_eq_left.mpr h, div_eq_div_iff (mul_ne_zero ha hb) hb]
  ring

/-- **The window the overlap can sit in** (Fréchet's bounds): inside a universe `U`,
`|A| + |B| − |U| ≤ |A ∩ B| ≤ min |A| |B|`. So the dial runs from `−1/max(|A|, |B|)` (nested) up
to `−max(0, |A| + |B| − |U|) / (|A|·|B|)` (as far apart as the universe allows). -/
theorem overlap_window (U A B : Finset σ) (hA : A ⊆ U) (hB : B ⊆ U) :
    #A + #B ≤ #U + #(A ∩ B) ∧ #(A ∩ B) ≤ min #A #B := by
  constructor
  · have h := card_union_add_card_inter A B
    have hu : #(A ∪ B) ≤ #U := card_le_card (union_subset hA hB)
    omega
  · exact le_min (card_le_card inter_subset_left) (card_le_card inter_subset_right)

/-- Chaining three sizes at one dial: `a + b + c + k(ab + bc + ca) + k²abc`. -/
theorem op_chain3 (k a b c : ℚ) :
    op k (op k a b) c = a + b + c + k * (a * b + b * c + c * a) + k ^ 2 * (a * b * c) := by
  unfold op; ring

/-- **A miss, kept: one dial cannot chain three freely overlapping sets.** In a universe of four,
`{0,1}`, `{0,2}`, `{0,3}` overlap pairwise in one point, so every pair sits at dial `−1/4`, yet the
union has 4 points while chaining at `−1/4` gives `7/2`. Chaining at one dial matches
inclusion–exclusion only when the triple overlap is `k²abc`, as for independent sets. -/
theorem three_way_miss :
    #(({0, 1} : Finset (Fin 4)) ∪ {0, 2} ∪ {0, 3}) = 4 ∧
    overlapDial ({0, 1} : Finset (Fin 4)) {0, 2} = -1 / 4 ∧
    overlapDial ({0, 1} : Finset (Fin 4)) {0, 3} = -1 / 4 ∧
    overlapDial ({0, 2} : Finset (Fin 4)) {0, 3} = -1 / 4 ∧
    op (-1 / 4 : ℚ) (op (-1 / 4) 2 2) 2 = 7 / 2 := by
  have c2a : #({0, 1} : Finset (Fin 4)) = 2 := by decide
  have c2b : #({0, 2} : Finset (Fin 4)) = 2 := by decide
  have c2c : #({0, 3} : Finset (Fin 4)) = 2 := by decide
  have i1 : #(({0, 1} : Finset (Fin 4)) ∩ {0, 2}) = 1 := by decide
  have i2 : #(({0, 1} : Finset (Fin 4)) ∩ {0, 3}) = 1 := by decide
  have i3 : #(({0, 2} : Finset (Fin 4)) ∩ {0, 3}) = 1 := by decide
  refine ⟨by decide, ?_, ?_, ?_, ?_⟩
  · rw [overlapDial, i1, c2a, c2b]; norm_num
  · rw [overlapDial, i2, c2a, c2c]; norm_num
  · rw [overlapDial, i3, c2b, c2c]; norm_num
  · unfold op; norm_num

end Overlap

/-! ## 8. Infinite sets: measuring brings the dial back -/

section Measure

open MeasureTheory

/-- **Measured, not counted, the dial comes back.** In a finite measure space of total size `N`,
two independent sets (`μ(A ∩ B) · N = μ A · μ B`) have union of size `μ A ∘ₖ μ B` at `k = −1/N`,
the same dial as finite cylinders (`card_union_cyl`), however infinite the sets are. In a
probability space `N = 1` and the dial is `−1`. -/
theorem measure_union_indep {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω) [IsFiniteMeasure μ]
    {A B : Set Ω} (hB : MeasurableSet B) (hN : (μ Set.univ).toReal ≠ 0)
    (hind : μ (A ∩ B) * μ Set.univ = μ A * μ B) :
    (μ (A ∪ B)).toReal =
      op (-1 / (μ Set.univ).toReal) (μ A).toReal (μ B).toReal := by
  have h := measure_union_add_inter A hB (μ := μ)
  have h2 := congrArg ENNReal.toReal h
  rw [ENNReal.toReal_add (measure_ne_top _ _) (measure_ne_top _ _),
    ENNReal.toReal_add (measure_ne_top _ _) (measure_ne_top _ _)] at h2
  have h3 := congrArg ENNReal.toReal hind
  rw [ENNReal.toReal_mul, ENNReal.toReal_mul] at h3
  have key : (-1 / (μ Set.univ).toReal) * (μ A).toReal * (μ B).toReal = -(μ (A ∩ B)).toReal := by
    rw [show (-1 / (μ Set.univ).toReal) * (μ A).toReal * (μ B).toReal =
        -((μ A).toReal * (μ B).toReal) / (μ Set.univ).toReal by ring, ← h3, neg_div,
      mul_div_assoc, div_self hN, mul_one]
  rw [op, key]; linarith

end Measure

end SetsFromOperation
