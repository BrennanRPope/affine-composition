# The CMB test of the operation-based dark-energy rolls

**Tree [4.4.2.10-S](../../../../../docs/TREE.md)** · solid · 4 Gravity, spacetime, time › 4.4 The time study

![cm1](figures/cm1_cmb_test.png)

**Result.** Once Planck's CMB data are added to supernovae and DESI BAO, the horizon-sized dial fails: with the operation's c = 1 it fits worse than a cosmological constant by 112 in chi-squared, and letting c float (best 0.69) still leaves it worse by 35. The rolling dial survives. Its edge over a cosmological constant shrinks from 4.8 to 1.3, which is not significant, and its best slope falls from 0.818 to 0.55.

## Does it open a lead?

The horizon-sized dial: no. That lead is closed. Sizing the dial by the horizon makes it bigger in the past, when the horizon was smaller, so it carries about 15 times a cosmological constant's share of the universe at z = 10 (panel B). That shortens the distance to the CMB (R = 1.717 against Planck's 1.750 ± 0.005). Published work reaches the same verdict: the original holographic dark energy is excluded by CMB + DESI DR2 + supernovae (arXiv:2509.02945).

The rolling dial: it stays alive, but only as "not ruled out". Today's data no longer prefer it clearly over a constant.

## Numbers (panel A)

| model | extra number | chi-squared vs Λ (SN + BAO + CMB) |
|---|---|---|
| cosmological constant | none | 0 (total 1417.30) |
| rolling dial, slope free | slope 0.55 | −1.3 |
| rolling dial, slope 0.818 | none | +0.8 |
| horizon dial, c free | c 0.69 | +35.0 |
| horizon dial, c = 1 | none | +112.1 |

## Method

- CMB: Planck 2018 distance priors R, l_A and ω_b with their correlations (Chen, Huang and Wang 2019, arXiv:1808.05724; n_s marginalised). z* from Hu and Sugiyama; radiation from z_eq.
- Supernovae and BAO exactly as in `dial-potential/quintessence.py`: Pantheon+ with M and H0 marginalised; DESI DR2 with one free c/(H0 r_d).
- Holographic dark energy is solved with radiation included: dlnΩ/dlna = (1 − Ω)(1 + 2√Ω/c) + Ω_r.
- The rolling field is held frozen above z = 3; it thaws from z = 10 and barely moves before z = 3.
- Our formulas give Planck's own ΛCDM l_A 0.1% high. Recalibrating for that changes the gaps by under 0.5 (`robust.py`).

## Files

`fits.py` → `fits.json`; `robust.py` → `robust.json`; `checks.py` 9/9 pass (`checks_output.txt`, `results.json`); `figures.py` → `figures/cm1_cmb_test.png`.

This supersedes the horizon-sized-dial lead on the rolling-dial page.
