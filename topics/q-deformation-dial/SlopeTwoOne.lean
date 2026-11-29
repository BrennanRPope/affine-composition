import Mathlib

/-!
# Words that start with 2, 1: the word patterns behind the slope proof (DRAFT)

README section 8 proves the q → 1 slope of Bradley's q-MZVs for every word that starts with 2, 1.
Section 7 covers words that don't start with 2, 1. Bradley's q-duality (last entry 1 or 2) and his
generalized q-duality, Ohno's relation (last entry e ≥ 3, by induction on e), move every other word onto
covered words. This file checks the word patterns that make that work. The analysis (section 7) and
Bradley's identities are cited, not formalized here.

A word is a list in x = `false` and y = `true`. The entry s is the block x^(s-1) y.
-/

namespace SlopeTwoOne

/-- A word in x = `false` and y = `true`. -/
abbrev Word := List Bool

/-- The word of a list of entries: s becomes x^(s-1) y. -/
def toWord : List ℕ → Word
  | [] => []
  | s :: r => List.replicate (s - 1) false ++ true :: toWord r

/-- Duality: reverse the word and swap x and y. -/
def dual (w : Word) : Word := (w.map not).reverse

theorem dual_append (u v : Word) : dual (u ++ v) = dual v ++ dual u := by
  simp [dual]

/-- Duality is an involution. -/
theorem dual_dual (w : Word) : dual (dual w) = w := by
  induction w with
  | nil => rfl
  | cons a w ih =>
    have h : a :: w = [a] ++ w := rfl
    rw [h, dual_append, dual_append, ih]
    cases a <;> rfl

/-- The word starts with the entries 2, 1, that is with x y y. -/
abbrev Starts21 (w : Word) : Prop := [false, true, true] <+: w

/-- Section 7's shapes: the word starts with x x (first entry at least 3) or with x y x
(first entry 2, second entry at least 2). -/
def Good (w : Word) : Prop :=
  (∃ r, w = false :: false :: r) ∨ (∃ r, w = false :: true :: false :: r)

theorem good_not_starts21 {w : Word} (h : Good w) : ¬ Starts21 w := by
  rcases h with ⟨r, rfl⟩ | ⟨r, rfl⟩ <;> rintro ⟨t, ht⟩ <;> simp at ht

/-- Last entry 1: the word ends in y y, and its dual starts with x x. -/
theorem dual_ends_one (u : Word) : dual (u ++ [true, true]) = false :: false :: dual u := by
  rw [dual_append]; rfl

/-- Last entry 2 after another entry: the word ends in y x y, and its dual starts with x y x. -/
theorem dual_ends_two (u : Word) :
    dual (u ++ [true, false, true]) = false :: true :: false :: dual u := by
  rw [dual_append]; rfl

/-- Theorem 8.1's step: a word ending in 1 or 2 has a dual of section 7's shape. -/
theorem dual_good_of_ends (u : Word) :
    Good (dual (u ++ [true, true])) ∧ Good (dual (u ++ [true, false, true])) :=
  ⟨Or.inl ⟨dual u, dual_ends_one u⟩, Or.inr ⟨dual u, dual_ends_two u⟩⟩

/-- Raising one entry by 1: insert an x directly before one of the y's. -/
inductive Raise1 : Word → Word → Prop
  | mk (u v : Word) : Raise1 (u ++ true :: v) (u ++ false :: true :: v)

/-- Raising entries by any amounts. Ohno's relation sums over these. -/
abbrev Raise : Word → Word → Prop := Relation.ReflTransGen Raise1

/-- Raising one entry keeps section 7's shapes. -/
theorem raise1_good {w w' : Word} (h : Raise1 w w') (hw : Good w) : Good w' := by
  rcases h with ⟨u, v⟩
  rcases u with _ | ⟨a, _ | ⟨b, _ | ⟨c, u⟩⟩⟩
  · rcases hw with ⟨r, hr⟩ | ⟨r, hr⟩ <;> simp at hr
  · rcases hw with ⟨r, hr⟩ | ⟨r, hr⟩
    · simp at hr
    · simp at hr
      left; exact ⟨true :: v, by simp [hr.1]⟩
  · rcases hw with ⟨r, hr⟩ | ⟨r, hr⟩
    · simp at hr
      left; exact ⟨false :: true :: v, by simp [hr.1, hr.2.1]⟩
    · simp at hr
  · rcases hw with ⟨r, hr⟩ | ⟨r, hr⟩
    · simp at hr
      left; exact ⟨c :: (u ++ false :: true :: v), by simp [hr.1, hr.2.1]⟩
    · simp at hr
      right; exact ⟨u ++ false :: true :: v, by simp [hr.1, hr.2.1, hr.2.2.1]⟩

/-- Raising entries by any amounts keeps section 7's shapes. -/
theorem raise_good {w w' : Word} (h : Raise w w') (hw : Good w) : Good w' := by
  induction h with
  | refl => exact hw
  | tail _ h1 ih => exact raise1_good h1 ih

/-- The right side of the induction step: if the last entry of p is 2 (after another entry), every
word in Ohno's sum for the dual of p has section 7's shape, so none starts with 2, 1. -/
theorem ohno_right_side_covered (u : Word) {w : Word}
    (h : Raise (dual (u ++ [true, false, true])) w) : Good w ∧ ¬ Starts21 w :=
  ⟨raise_good h (dual_good_of_ends u).2, good_not_starts21 (raise_good h (dual_good_of_ends u).2)⟩

/-- A list of naturals sums to 0 exactly when every entry is 0. -/
theorem sum_eq_zero_iff' (l : List ℕ) : l.sum = 0 ↔ ∀ x ∈ l, x = 0 := by
  induction l with
  | nil => simp
  | cons a l ih => simp [ih]

/-- The left side of the induction step. Write the amounts Ohno's sum adds as c' ++ [k], with k for the
last entry. The last entry grows by k ≤ m, and k = m exactly when every other amount is 0, which is the
word being solved for. Every other word has a smaller last entry. -/
theorem ohno_left_side_last (c' : List ℕ) (k m : ℕ) (h : (c' ++ [k]).sum = m) :
    k ≤ m ∧ (k = m ↔ ∀ x ∈ c', x = 0) := by
  simp only [List.sum_append, List.sum_singleton] at h
  refine ⟨by omega, ?_⟩
  rw [← sum_eq_zero_iff']
  constructor <;> intro h' <;> omega

/-! Examples from section 8, checked by evaluation. -/

example : dual (toWord [2, 1]) = toWord [3] := rfl
example : dual (toWord [2, 1, 2]) = toWord [2, 3] := rfl
example : dual (toWord [2, 1, 1, 2]) = toWord [2, 4] := rfl
-- (2,1,4) and (2,1,1,3) are dual, and both start with 2, 1: duality alone can't reach them.
example : dual (toWord [2, 1, 4]) = toWord [2, 1, 1, 3] := rfl
-- For w = (2,1,3): p = (2,1,2) and its dual is (2,3), which has section 7's shape.
example : dual (toWord [2, 1, 2]) = false :: true :: false :: false :: true :: [] := rfl

end SlopeTwoOne
