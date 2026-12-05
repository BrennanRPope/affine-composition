/-
  4.4.29.32.1.3 One joint zero: does axiom 2 give axiom 7?
  ========================================================

  Companion: topics/4__gravity/4_4__time-study/4_4_29__the-hunt/4_4_29_32__why-complex/4_4_29_32_1__deriving-six-and-seven/
  4_4_29_32_1_3__one-joint-zero/README.md and its checks.py. Core Lean 4.37.0-rc1 only (no mathlib), no `sorry`.

  Axiom 7 says two cells combine as a product. Its floor (3.3.3.3.1) is that the joint is built from a cell's entries
  and numbers by the operation itself. Round 6 (4.4.29.32.1.2) drew axiom 6 from axiom 2's own zero. Here the same
  move is tried on the joint: the pair has one zero, and moving either cell's zero by a value moves the joint's zero by
  that value's placement in the joint.

  A. `joint_from_zero`: then the joint is the two placements acting on one joint zero, J a b = ρA a (ρB b (J e e)).
     It holds on any sets with right identities.
  B. `numbers_joint`, `numbers_joint_adds`: for cells whose values are numbers, the joint is (a·b) times one fixed
     record, so it adds in each cell, with nothing assumed about how it is built.
  C. Miss kept: `pair_not_one_zero`, `pair_two_zeros`: the side-by-side pair keeps two zeros, one for each cell, and
     fails the one-zero reading; `product_one_zero`: the product passes it.
  D. Miss kept, for complex cells: `triple_keeps_reals`, `triple_mult`, `triple_witness`: the placement z ↦ z³/|z|²
     (written N(z)·ρ(z) = z³ to stay on Gaussian integers) multiplies, keeps every real number and size, triples each
     turn, and doesn't add. So for cells of two entries the one-zero reading leaves exactly one piece: the placement of a
     cell's turns must add, which is the old floor on a smaller stage.
  E. Round 2: `place_zero`, `meet_zero`, `grouping_idem`, `grouping_keeps_is_op`: when the record is a value of the
     same kind as a cell's and the same placement serves both slots, grouping (meeting a with b, then c, equals meeting
     a with b-then-c) makes the placement idempotent, and keeping information then makes it the value itself, so the
     joint is the operation. `triple_not_idem`, `conj_not_idem`: the tripling placement and conjugation both fail
     grouping.
  F. Round 3: `bilinear_factors`: every reading of two two-entry cells that adds and scales in each cell is a fixed mix
     of the four products, so the four-product record keeps all such readings can tell. `shared_is_mix`,
     `conj_is_mix`, `shared_loses`, `conj_loses`, `four_keeps_witnesses`: the one-turn products a·b and a·b̄ are mixes
     that lose information, and the four don't lose any pair those two lose. Correction (Dec 5): `four_flip`,
     `adding_flip`: the four can't tell both cells from both flipped, and no reading that scales in each cell can, so
     a meeting's record can't keep the pair; it keeps everything any such reading can tell.
-/
namespace OneJointZero

/-! ## A. One joint zero -/
section General
variable {A B V : Type} (opA : A → A → A) (opB : B → B → B) (eA : A) (eB : B)

/-- If moving either cell's zero moves the joint's one zero by that value's placement, the joint is the two
placements acting on the joint zero `J eA eB`. -/
theorem joint_from_zero (opA_e : ∀ a, opA a eA = a) (opB_e : ∀ b, opB b eB = b)
    (ρA : A → V → V) (ρB : B → V → V) (J : A → B → V)
    (hA : ∀ c a b, J (opA c a) b = ρA c (J a b))
    (hB : ∀ d a b, J a (opB d b) = ρB d (J a b)) :
    ∀ a b, J a b = ρA a (ρB b (J eA eB)) := by
  intro a b
  have h1 := hA a eA b
  rw [opA_e] at h1
  have h2 := hB b eA eB
  rw [opB_e] at h2
  rw [h1, h2]
end General

/-! ## B. Cells of numbers -/
/-- A number scaling a two-entry joint record. -/
def sm (c : Int) (v : Int × Int) : Int × Int := (c * v.1, c * v.2)
def va (v w : Int × Int) : Int × Int := (v.1 + w.1, v.2 + w.2)

theorem numbers_joint (J : Int → Int → Int × Int)
    (hA : ∀ c a b, J (c * a) b = sm c (J a b)) (hB : ∀ d a b, J a (d * b) = sm d (J a b)) :
    ∀ a b, J a b = sm (a * b) (J 1 1) := by
  intro a b
  rw [joint_from_zero (· * ·) (· * ·) 1 1 Int.mul_one Int.mul_one sm sm J hA hB a b]
  simp only [sm, Prod.mk.injEq]
  constructor <;> grind

/-- So the joint of two number cells adds in each cell, with nothing assumed about how it is built. -/
theorem numbers_joint_adds (J : Int → Int → Int × Int)
    (hA : ∀ c a b, J (c * a) b = sm c (J a b)) (hB : ∀ d a b, J a (d * b) = sm d (J a b)) (a a' b b' : Int) :
    J (a + a') b = va (J a b) (J a' b) ∧ J a (b + b') = va (J a b) (J a b') := by
  rw [numbers_joint J hA hB (a + a'), numbers_joint J hA hB a, numbers_joint J hA hB a',
    numbers_joint J hA hB a (b + b'), numbers_joint J hA hB a b']
  simp only [sm, va, Prod.mk.injEq]
  refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩⟩ <;> grind

/-! ## C. The side-by-side pair keeps two zeros -/
def pairJ (a b : Int) : Int × Int := (a, b)
def prodJ (a b : Int) : Int × Int := (a * b, 0)

theorem pair_not_one_zero : ¬ ∀ c a b, pairJ (c * a) b = sm c (pairJ a b) := by
  intro h
  have := h 2 1 1
  simp only [pairJ, sm, Prod.mk.injEq] at this
  omega

/-- The pair passes when each cell keeps its own zero in the joint: A's move scales A's entry only. -/
theorem pair_two_zeros (c d a b : Int) :
    pairJ (c * a) (d * b) = (c * (pairJ a b).1, d * (pairJ a b).2) := rfl

theorem product_one_zero (c d a b : Int) :
    prodJ (c * a) b = sm c (prodJ a b) ∧ prodJ a (d * b) = sm d (prodJ a b) := by
  simp only [prodJ, sm, Prod.mk.injEq]
  refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩⟩ <;> grind

/-! ## D. Complex cells: a placement that triples each turn -/
def gm (x y : Int × Int) : Int × Int := (x.1 * y.1 - x.2 * y.2, x.1 * y.2 + x.2 * y.1)
def nrm (z : Int × Int) : Int := z.1 * z.1 + z.2 * z.2
def cube (z : Int × Int) : Int × Int := gm z (gm z z)

theorem cube_mul (z w : Int × Int) : cube (gm z w) = gm (cube z) (cube w) := by
  simp only [cube, gm, Prod.mk.injEq]
  constructor <;> grind

theorem nrm_mul (z w : Int × Int) : nrm (gm z w) = nrm z * nrm w := by
  simp only [nrm, gm]
  grind

/-- ρ(t) = t for every real t: N(t)·t = t³. -/
theorem triple_keeps_reals (t : Int) : cube (t, 0) = sm (nrm (t, 0)) (t, 0) := by
  simp only [cube, gm, nrm, sm, Prod.mk.injEq]
  constructor <;> grind

/-- ρ multiplies: if N(z)·ρ(z) = z³ and N(w)·ρ(w) = w³ then N(zw)·(ρ(z)ρ(w)) = (zw)³. -/
theorem triple_mult (z w rz rw : Int × Int) (hz : cube z = sm (nrm z) rz) (hw : cube w = sm (nrm w) rw) :
    cube (gm z w) = sm (nrm (gm z w)) (gm rz rw) := by
  rw [cube_mul, hz, hw, nrm_mul]
  simp only [sm, gm, Prod.mk.injEq]
  constructor <;> grind

/-- ρ(1) = 1, ρ(i) = −i, ρ(1+i) = −1+i, and −1+i ≠ 1 + (−i): the placement doesn't add. -/
theorem triple_witness :
    cube (1, 0) = sm (nrm (1, 0)) (1, 0) ∧ cube (0, 1) = sm (nrm (0, 1)) (0, -1) ∧
    cube (1, 1) = sm (nrm (1, 1)) (-1, 1) ∧ ((-1, 1) : Int × Int) ≠ va (1, 0) (0, -1) := by decide

/-! ## E. Round 2: meetings group and keep information

The tick idea ("the pair's tick is its cells' ticks") is circular: the pair's clock can only be read through the
placement. What closes the gap instead is grouping. Here the record of a meeting is a value of the same kind as a
cell's, so it can meet a third cell, and the same placement ρ serves both slots. -/
section Grouping
variable {X : Type} (op : X → X → X) (e : X)

/-- Placing the zero gives the zero. -/
theorem place_zero (op_e : ∀ a, op a e = a) (ρ : X → X) (J : X → X → X) (hJe : J e e = e)
    (hA : ∀ c a b, J (op c a) b = op (ρ c) (J a b)) : ρ e = e := by
  have h := hA e e e
  rw [op_e, hJe, op_e] at h
  exact h.symm

/-- Meeting an untouched cell records the placement. -/
theorem meet_zero (op_e : ∀ a, op a e = a) (ρ : X → X) (J : X → X → X) (hJe : J e e = e)
    (hA : ∀ c a b, J (op c a) b = op (ρ c) (J a b)) (a : X) : J a e = ρ a := by
  have h := hA a e e
  rw [op_e, hJe, op_e] at h
  exact h

/-- **Grouping makes the placement idempotent.** If meeting (a with b) then c equals meeting a with (b then c),
placing twice is placing once. -/
theorem grouping_idem (op_e : ∀ a, op a e = a) (ρ : X → X) (J : X → X → X) (hJe : J e e = e)
    (hA : ∀ c a b, J (op c a) b = op (ρ c) (J a b))
    (assoc : ∀ a b c, J (J a b) c = J a (J b c)) (a : X) : ρ (ρ a) = ρ a := by
  have h := assoc a e e
  rw [hJe, meet_zero op e op_e ρ J hJe hA a, meet_zero op e op_e ρ J hJe hA (ρ a)] at h
  exact h

/-- **Grouping and keeping information make the placement the value itself**, and the joint the operation. -/
theorem grouping_keeps_is_op (op_e : ∀ a, op a e = a) (ρ : X → X) (J : X → X → X) (hJe : J e e = e)
    (hA : ∀ c a b, J (op c a) b = op (ρ c) (J a b)) (hB : ∀ d a b, J a (op d b) = op (ρ d) (J a b))
    (assoc : ∀ a b c, J (J a b) c = J a (J b c)) (keeps : ∀ a b, ρ a = ρ b → a = b) :
    (∀ a, ρ a = a) ∧ ∀ a b, J a b = op a (op b e) := by
  have hρ : ∀ a, ρ a = a := fun a => keeps _ _ (grouping_idem op e op_e ρ J hJe hA assoc a)
  refine ⟨hρ, fun a b => ?_⟩
  rw [joint_from_zero op op e e op_e op_e (fun c v => op (ρ c) v) (fun d v => op (ρ d) v) J hA hB a b, hJe, hρ, hρ]

/-- The tripling placement isn't idempotent: ρ(1+i) = −1+i but ρ(−1+i) = 1+i. -/
theorem triple_not_idem :
    cube (1, 1) = sm (nrm (1, 1)) (-1, 1) ∧ cube (-1, 1) = sm (nrm (-1, 1)) (1, 1) ∧
    ((1, 1) : Int × Int) ≠ (-1, 1) := by decide

def conj (z : Int × Int) : Int × Int := (z.1, -z.2)
/-- Nor is conjugation: placing twice gives i back, placing once gives −i. -/
theorem conj_not_idem : conj (conj (0, 1)) ≠ conj (0, 1) := by decide
end Grouping

/-! ## F. Round 3: records with more parts

Put every record in one set, with the cells' values as one-cell records; rounds 1 and 2 then make the joining the set's
own operation, which adds in each cell. Which set? For two complex cells, `four` is the record of the four real
products. Every reading of a pair that adds and scales in each cell is a fixed mix of the four (`bilinear_factors`),
so the four keep all such a reading can tell. The shared-turn product a·b and the conjugate product a·b̄ are such mixes
(`shared_is_mix`, `conj_is_mix`), and both lose information (`shared_loses`, `conj_loses`) where the four don't
(`four_keeps_witnesses`). -/
section Records
def four (a b : Int × Int) : Int × Int × Int × Int := (a.1 * b.1, a.1 * b.2, a.2 * b.1, a.2 * b.2)

/-- Any reading of a pair of two-entry cells that adds and scales in each cell is a fixed mix of the four products. -/
theorem bilinear_factors (J : Int × Int → Int × Int → Int)
    (addL : ∀ a a' b, J (a.1 + a'.1, a.2 + a'.2) b = J a b + J a' b)
    (addR : ∀ a b b', J a (b.1 + b'.1, b.2 + b'.2) = J a b + J a b')
    (sclL : ∀ t a b, J (t * a.1, t * a.2) b = t * J a b)
    (sclR : ∀ t a b, J a (t * b.1, t * b.2) = t * J a b) (a b : Int × Int) :
    J a b = (four a b).1 * J (1, 0) (1, 0) + (four a b).2.1 * J (1, 0) (0, 1)
      + (four a b).2.2.1 * J (0, 1) (1, 0) + (four a b).2.2.2 * J (0, 1) (0, 1) := by
  have ha : a = (a.1 * 1 + a.2 * 0, a.1 * 0 + a.2 * 1) := by
    simp only [Int.mul_one, Int.mul_zero, Int.add_zero, Int.zero_add]
  have hb : b = (b.1 * 1 + b.2 * 0, b.1 * 0 + b.2 * 1) := by
    simp only [Int.mul_one, Int.mul_zero, Int.add_zero, Int.zero_add]
  have splitL : ∀ y, J a y = a.1 * J (1, 0) y + a.2 * J (0, 1) y := by
    intro y
    rw [ha, addL (a.1 * 1, a.1 * 0) (a.2 * 0, a.2 * 1) y, sclL a.1 (1, 0) y, sclL a.2 (0, 1) y]
    simp only [Int.mul_one, Int.mul_zero, Int.add_zero, Int.zero_add]
  have splitR : ∀ x, J x b = b.1 * J x (1, 0) + b.2 * J x (0, 1) := by
    intro x
    rw [hb, addR x (b.1 * 1, b.1 * 0) (b.2 * 0, b.2 * 1), sclR b.1 x (1, 0), sclR b.2 x (0, 1)]
    simp only [Int.mul_one, Int.mul_zero, Int.add_zero, Int.zero_add]
  rw [splitL, splitR, splitR]
  simp only [four]
  grind

/-- The shared-turn product (both cells using one quarter turn) is a mix of the four. -/
theorem shared_is_mix (a b : Int × Int) :
    gm a b = ((four a b).1 - (four a b).2.2.2, (four a b).2.1 + (four a b).2.2.1) := by
  simp only [gm, four]

/-- So is the conjugate product a·b̄. -/
theorem conj_is_mix (a b : Int × Int) :
    gm a (conj b) = ((four a b).1 + (four a b).2.2.2, (four a b).2.2.1 - (four a b).2.1) := by
  simp only [gm, conj, four, Prod.mk.injEq]
  constructor <;> grind

/-- The shared-turn product can't tell (i, −i) from (1, 1). -/
theorem shared_loses : gm (0, 1) (0, -1) = gm (1, 0) (1, 0) := by decide
/-- The conjugate product can't tell (i, i) from (1, 1). -/
theorem conj_loses : gm (0, 1) (conj (0, 1)) = gm (1, 0) (conj (1, 0)) := by decide
/-- The four products tell all three pairs apart. -/
theorem four_keeps_witnesses :
    four (0, 1) (0, -1) ≠ four (1, 0) (1, 0) ∧ four (0, 1) (0, 1) ≠ four (1, 0) (1, 0) := by decide

/-- Correction (Dec 5): the four products don't keep the pair. Flipping both cells' signs gives the same record. -/
theorem four_flip (a b : Int × Int) : four (-a.1, -a.2) (-b.1, -b.2) = four a b := by
  simp only [four, Prod.mk.injEq]; refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

/-- And no reading that scales in each cell can do better: every one gives both flipped cells the same value. -/
theorem adding_flip (J : Int × Int → Int × Int → Int)
    (sclL : ∀ t a b, J (t * a.1, t * a.2) b = t * J a b)
    (sclR : ∀ t a b, J a (t * b.1, t * b.2) = t * J a b) (a b : Int × Int) :
    J (-a.1, -a.2) (-b.1, -b.2) = J a b := by
  have h1 := sclL (-1) a (-b.1, -b.2)
  have h2 := sclR (-1) a b
  simp only [Int.neg_one_mul] at h1 h2
  rw [h1, h2]; grind
end Records
end OneJointZero
