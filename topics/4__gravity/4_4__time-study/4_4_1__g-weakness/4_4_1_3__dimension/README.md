# Can spacetime's dimension near Planck fix the strong coupling?

**Tree [4.4.1.3-O](../../../../../docs/TREE.md)** · open · 4 Gravity, spacetime, time › 4.4 The time study

**Not a derivation of G and not a unification.** This page tests one more door for the lead in
[`../4_4_1_1__fix-coupling`](../4_4_1_1__fix-coupling): the size of G traces to the strong coupling at the Planck scale,
α_s(M_Pl) ≈ 0.019, so deriving G's size means finding what fixes that number.

## Result first

This door does not open on its own merits. Spacetime's dimension near Planck can pin a coupling, but the sign
works against the strong force:

- A dimension other than 4 adds a term to every force's running that has the same form as gravity's term (c = d − 4
  plays the role of −2f). The operation's steps still compose by a ∘₁ b, and the lift is still the one-equation exponential.
- The sign rule is the same as before. A force is pinned only if c has the same sign as its b (fixed point α* = 2πc/b).
- **What quantum gravity finds is a falling dimension (toward 2).** That has gravity's sign, so it can pin
  hypercharge but never the strong force. Full d = 2 would pin hypercharge at α ≈ 3.1, 100 times too strong. With
  the smooth illustrative fall in picture dd1, hypercharge lands at 0.30, about 10 times too strong.
- **Extra dimensions (d > 4) have the right sign** for the strong force, but one whole extra dimension pins it at
  α = 0.90, about 47 times too strong.
- **What would work:** spacetime at d = 4.021 near Planck, a push of +2.1% per e-fold on the strong coupling. No
  known mechanism gives that fraction of a dimension.

## Pictures

- `figures/dd1_falling_dimension.png`: a. the illustrative fall from 4 to 2. b. hypercharge run down from starts
  between 0.001 and 10: every start lands at one Planck value (pinned). c. the strong coupling run down from starts
  across a factor of 10: they keep their spread (free).
- `figures/dd2_needed_push.png`: the push c = d − 4 each force needs to sit at its measured Planck value, against what
  a falling dimension and an extra dimension give.

## Checks (6 of 6 pass, `checks.py`, output in `checks_output.txt`)

| # | What it checks | Value |
|---|---|---|
| D1 | a dimension other than 4 adds gravity's linear term; relative steps compose by a ∘₁ b (symbolic) | α* = 2πc/b |
| D2 | push needed to sit at the measured Planck value | U(1) −0.0196, SU(2) +0.0102, SU(3) +0.0212 |
| D3 | the same push as a dimension | U(1) 3.980, SU(2) 4.010, SU(3) 4.021 |
| D4 | full d = 2 | hypercharge α* = 3.06 vs 0.030 measured |
| D5 | smooth fall 4 → 2 above Planck, run down from many starts | hypercharge all land at 0.30 (spread ×1.002); strong ×10 stays ×10.9 |
| D6 | extra dimensions n = 1, 2, 6, 7 | strong α* = 0.90, 1.80, 5.39, 6.28 |

D5 runs downward on purpose. A pinned force is one whose fixed point attracts toward lower energies, so every
starting value above Planck lands on the same Planck value. Running up from today's value would only leave the fixed
point, which says nothing.

## Already known physics vs new here

- **Already known:** one-loop running and the b coefficients; that a coupling's dimension shifts by d − 4 away from four
  dimensions; that several quantum gravity approaches find the dimension seen at short distances falls toward 2
  (causal dynamical triangulations, asymptotic safety, Hořava gravity; reviewed by Carlip). These are from the
  standard literature and were not re-read this round. The fall profile used in D5 is a choice made for the picture,
  not a result from any of them.
- **New here:** reading every linear push (gravity's term, a dimension shift) as the same one-equation lift, and reading
  which force settles as the same sign rule found in the sign test.

## Does it open a lead?

No, not on its own merits. It closes the dimension door and makes the target sharper: to derive G's size through
this route, something in the axioms would have to supply a push of about +2.1% per e-fold on antiscreening couplings
near Planck. Nothing known does that. The size of G stays traced to α_s(M_Pl) ≈ 0.019, not derived.

## Rerun

```
python3 checks.py > checks_output.txt
python3 figures.py
sha256sum -c SHA256SUMS
```
