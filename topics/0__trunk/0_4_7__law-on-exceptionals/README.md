# The law on the exceptional Lie algebras: F4, E6, E7, E8 (Nov 30, 2026)

**Tree [0.4.7-O](../../../docs/TREE.md)** · open · 0 Trunk: the law › 0.4 The landscape of fused laws · follows [0.4.4](../0_4_4__law-at-levels/README.md), [0.4.5](../0_4_5__law-across-lie-families/README.md) and the [Lie map, 0.4.6](../0_4_6__lie-map/README.md) · also at [7.1.3](../../7__pure-math/7_1_3__groups-lie/README.md) · names: [collisions](../../../docs/NAMING-COLLISIONS.md)

Brennan, Nov 30: "I want to understand where my law ... is missing ... if we just compare all of the known Lie algebras",
then "let's start a couple threads on the pieces that we know we haven't touched." This page takes the exceptionals;
SU(3) is [0.4.5.1](../0_4_5__law-across-lie-families/0_4_5_1__su3/README.md), and the map of all of them is [0.4.6](../0_4_6__lie-map/README.md).

Checks: [`checks.py`](checks.py) → [`checks_output.txt`](checks_output.txt), **29 of 29 pass** (whole script under a
second; numpy). Figures: [`figures.py`](figures.py) (Pillow).

## The result first

**The law reaches three of the four rows of the magic square, up to and including E7, and stops short of E8.** On 3 × 3
Hermitian octonion matrices (the Albert algebra), the symmetries of the law's wall are E6, the ones that also fix the
identity are F4, and the law's own moves (shift, multiply) plus its undo a ↦ −a/(1 + k·a) generate E7. The law itself
stops grouping at this level, even for real matrices, and its miss is exactly an F4 turn. One rung down, on 2 × 2
values, the same three moves give the conformal group of 4-dimensional spacetime, so(4,2).

![fig1](figures/1-magic-square-map.png)

All the Lie algebras on the map are known math (Freudenthal, Tits, Koecher). What is ours is the route: every cell in the
green rows is computed from the law's own pieces (its wall, its multiplications, its undo), not looked up.

## The journey

### 1. Why not just drop the law into E8?

The literature check ([0.4.5](../0_4_5__law-across-lie-families/README.md)) found that "1 + k·a" turned into a group
element is the Cayley transform, and Cayley fails for every exceptional group. So we didn't try that again. The
exceptionals are not groups of ordinary matrices you can put a dial on. They are symmetries of something: G2 of the
octonions, F4 and E6 of the **Albert algebra**, the 27-dimensional space of 3 × 3 Hermitian matrices with octonion
entries. So the plan was to put the law on those spaces and see what its symmetries are.

The checks build the octonions by doubling (A1), the four algebras h3(R), h3(C), h3(H), h3(O) (6, 9, 15, 27 dimensions),
and Jordan's product a·b = (ab + ba)/2, the only product that keeps the matrices Hermitian (A2). The size of a matrix is
Freudenthal's cubic norm N, which is the determinant for real matrices (A3).

### 2. First miss: the law stops grouping, already at R

Put the law on these matrices: a ∘ b = a + b + k·a·b. It is commutative and 0 is its identity (B1). But it does not group:
a ∘ (b ∘ c) ≠ (a ∘ b) ∘ c, and that is true for plain real symmetric 3 × 3 matrices, not only octonion ones (B2). Jordan's
product isn't associative, so the law built on it isn't either.

![fig2](figures/2-where-the-law-groups.png)

The miss has an exact shape (B3, B4):

  a ∘ (b ∘ c) − (a ∘ b) ∘ c = k² [L_c, L_a] b,

where L_a is "multiply by a". The bracket [L_c, L_a] is a derivation of the algebra, which on h3(O) is an element of F4.
**So where the law fails, it fails by an F4 turn applied to b.** One rung down, on the octonions themselves, the same
miss is k² times the associator (pq)r − p(qr) (E2), the object G2 is built to keep (G2 has dimension 14, E1). Each rung
up the ladder, the law's miss lands in the next exceptional algebra.

Where it still groups: on powers of one value (B5) and on values in one frame, i.e. diagonal matrices (B6). Those are the
pieces where Jordan's product is ordinary multiplication.

### 3. The wall is three sheets

The wall is where 1 + k·a can't be undone: N(1 + k·a) = 0. It is a cubic in k (C1), and for every Albert value it has
three real roots, k = −1/λ for the three eigenvalues λ (C2, 200 random values). Same picture as the matrix level's
det(I + kA) = 0, with N in place of det.

![fig3](figures/3-wall-three-sheets.png)

A second miss: N(1 + k(a ∘ b)) is not N(1 + k·a)·N(1 + k·b) (C3), so the wall is not kept by the law's composition. What
does keep it is Jordan's quadratic map U_x y = 2x·(x·y) − x²·y: N(U_x y) = N(x)² N(y), and U_x moves the identity to x²
(C3). That is the boost the levels page found ([0.4.4](../0_4_4__law-at-levels/README.md), E5), still working at 3 × 3.

### 4. What keeps the wall: E6. What also fixes the identity: F4

Ask for every linear map that keeps the wall N = 0 (infinitesimally). Solving that on random points gives dimensions 8, 16,
35, 78 for R, C, H, O (D1): sl3(R), sl3(C), su*(6) and **E6**. The ones that also fix the identity have dimensions 3, 8,
21, 52 (D2): so(3), su(3), sp(3) and **F4**, and all 52 are derivations (D3), so F4 is exactly the set of symmetries of
the law itself on the Albert algebra.

Counting compact (turn) and noncompact (boost) directions with the trace form gives 3 + 5, 8 + 8, 21 + 14, 52 + 26 (D4).
Noncompact minus compact is 2, 0, −7, −26: the real form is E6(−26), the one whose name records that −26.

![fig4](figures/4-turns-and-boosts.png)

This is the 3 × 3 sequel of the 2 × 2 result (0.4.4): there the wall keepers were the Lorentz algebras so(1, 2) ... so(1, 9)
of 3-, 4-, 6- and 10-dimensional spacetime. Here they are E6 and its cousins.

The 26 boosts are the law's own multiplications. "Multiply by a" moves the wall by tr(a) (D5), so for traceless a it keeps
it, and E6 = F4 + {L_a : tr a = 0} (D6). Multiplications and their brackets give all 79 directions of E6 plus scale (D8).
As in 0.4.5, the law's straight lift 1 + k·L_a misses the symmetry; exp(k·L_a) keeps it (D7).

### 5. E7: the law's undo is the missing piece

The conformal algebra of a Jordan algebra has three parts: translations (x ↦ x + b), the structure maps (x ↦ m·x, the
E6 + scale above) and inversions (Kantor, Koecher, Tits). In the law's letters, y = mx + b already supplies the first
two. What about inversions?

The law has one built in: its undo. The inverse of a under the law is

  undo(a) = −a(1 + k·a)⁻¹ = −1/k + (1/k)(1 + k·a)⁻¹,

which is Jordan's inversion moved so its pole sits on the wall (G1). It is not affine; its derivative is −U_{(1+ka)⁻¹}, a
structure map, so it keeps the wall's shape (G2). Conjugating a translation by the undo gives a quadratic vector field,
and translations, the law's multiplications and these quadratic fields close into a Lie algebra of dimension 21, 35, 66,
133 for R, C, H, O (G3): sp6(R), su(3,3), so*(12) and **E7**. The bracket closes to rounding error on every kind of pair.

![fig5](figures/5-what-e7-adds.png)

On the line this is old: shifts, scalings and x ↦ −1/x make sl2, the Möbius maps. On 2 × 2 values (the levels page's
spacetimes) the same check gives 10, 15, 28, 66 (G4): so(3,2), **so(4,2) = su(2,2), the conformal group of our own 4-dimensional
spacetime**, so(6,2) and so(10,2). On the way it rebuilds the Lorentz algebras 3, 6, 15, 45 as the 2 × 2 wall keepers,
octonion case included, which 0.4.4 had only from the determinant formula. On the Albert algebra it gives E7(−25).

### 6. E8: no foothold

The fourth row (F4, E6, E7, E8 again) is reached here only by Tits' formula der(A) + A₀ ⊗ J₀ + der(J), which reproduces
all sixteen dimensions up to E8 = 248 once der(J) is taken from D2 (F1). That is a count, not the law. In the literature
E8 acts "quasi-conformally" on a 57-dimensional space built from two copies of the Albert algebra and two numbers (a
Freudenthal triple system); nothing on this page reaches it.

## Is anything here a lead?

- **Yes, a small one: the law's undo generates E7.** It is worth following because it says the law's own three moves
  (shift, multiply, undo) reach E7, and because the 2 × 2 version is the conformal
  group of the 10-dimensional spacetime the levels page found. It also ties the conformal group so(4,2) of our own spacetime, a hole on the [Lie map](../0_4_6__lie-map/README.md). Testable next: does the dial k mean anything there (moving
  the pole of the undo is a translation, so on its own probably not), and does the quasi-conformal step to E8 have a
  law-shaped generator. The structure itself is Koecher's; only the reading "the inversion is the law's undo" is ours.
- **A clean bound: the law stops grouping at the 3 × 3 level for every number system,** and its miss is an F4 (on O)
  derivation. Kept because it says exactly where the law ends.
- **Not a lead: the Cayley route to the exceptionals** stays closed (0.4.5); this page goes round it, not through it.

## Assumptions

- Every check is numeric on random examples (seed 46, k = 0.7), not a proof. Dimensions (D1, D2, G3) are ranks of
  numeric matrices with a relative tolerance of 10⁻⁸; closure (G3) is tested on one pair of each kind of field.
- D1 solves "N(x + εTx) = N(x) + o(ε)" (keeps the norm, not the norm up to scale); scale is added by hand in G3 and D8.
- Real-form names (E6(−26), su*(6)) come from the compact/noncompact count in D4 matched to the standard tables; names
  in rows 3 and 4 of figure 1 are complex types only.
- The Albert algebra is built with Jordan's product on octonion matrices; that this is the exceptional Jordan algebra,
  and that F4 = Aut, E6 = norm-keeping maps, E7 = conformal algebra, are the cited theorems, which the checks agree with.
- E8 and the fourth row are a count (F1), not a construction.

## Known vs new

| Claim | Status |
|---|---|
| Magic square, its dimensions, Tits' formula | Known: Freudenthal 1964, Tits 1966; Barton and Sudbery 2003; Baez, "The octonions", Bull. AMS 2002 |
| F4 = automorphisms and E6 = norm-keeping maps of the Albert algebra; three real eigenvalues | Known: Chevalley and Schafer 1950; Freudenthal 1951; Jacobson, *Structure and representations of Jordan algebras* 1968 |
| N(U_x y) = N(x)² N(y); structure group = F4 plus L_a | Known: Jacobson 1968; McCrimmon, *A taste of Jordan algebras* 2004 |
| Conformal algebra = translations + structure + inversions; E7(−25) on the Albert algebra, so(n,2) on 2 × 2 values (so(4,2) for 2 × 2 complex = Minkowski space) | Known: Kantor 1964, Koecher 1967, Tits 1962; Faraut and Korányi 1994; Günaydin, Koepsell and Nicolai 2001 (also E8 quasi-conformal) |
| Law's inverse = quasi-inverse | Known: Jacobson 1945 (circle operation), McCrimmon (Jordan quasi-inverse) |
| The law's associativity miss is k² × an inner derivation (F4 on O); on O it is k² × the associator | Identity known (trivial); reading as the law's bound new framing |
| The law's undo is the inversion that, with shift and multiply, generates E7 | New framing of Koecher's construction; not found stated this way |

## Name clashes

- **Frame** here is a Jordan frame (three orthogonal idempotents, the diagonal), not a reference frame in physics.
- **U_x** is Jordan's quadratic map (called P(a) on 0.4.4), not a unitary.
- **Conformal** means the Kantor–Koecher–Tits conformal algebra of the Jordan algebra, which for 2 × 2 Hermitian values
  is the usual conformal group of spacetime.
