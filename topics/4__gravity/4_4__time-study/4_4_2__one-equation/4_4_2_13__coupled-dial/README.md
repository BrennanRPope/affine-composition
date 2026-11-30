# A dial that trades energy with dark matter

**Tree [4.4.2.13-S](../../../../../docs/TREE.md)** · solid · 4 Gravity, spacetime, time › 4.4 The time study

![cd1](figures/cd1_coupled_dial.png)

**Result.** The data prefer no trading. The best coupling is 0, with limits of 0.012 (1σ) and 0.046 (2σ) from supernovae, DESI BAO and the CMB. Trading and rolling compete: as the coupling grows the best slope falls, and by coupling 0.03 the dial no longer rolls at all.

## Does it open a lead?

No, not on this test. Coupled dark energy (Amendola 2000) is known. Here it neither improves the fit nor teams up with the roll. Not tested: the fifth force that trading would add between dark-matter clumps. Growth data would tighten the limit further.

## Checks (5/5)

- K1: with no trading the code gives back the rolling dial of the CMB test (slope 0.545).
- K2: the best coupling is 0; limits 0.012 (1σ), 0.046 (2σ).
- K3: the best slope falls 0.55 → 0.45 → 0.28 → 0 as the coupling goes 0 → 0.03.
- K4: trading with no roll does no better than rolling alone.
- K5: even at coupling 0.02, dark-matter particles lose under 1% of their mass since the CMB (0.59%).

## Method

ρ_c' + 3Hρ_c = −β ρ_c φ' and φ'' + 3Hφ' + V'(φ) = β ρ_c, with V = V0 e^(−λφ). Baryons and radiation are uncoupled. The equations are integrated from a = 10⁻⁷, shooting V0 and the dark-matter normalisation to hit H0 and Ω_c today. The data are as in `../4_4_2_10__cmb-test` (Planck distance priors, Pantheon+, DESI DR2). The distance priors assume standard early physics, which is fine at these small couplings.

Files: `model.py`, `fits.py` → `fits.json`, `checks.py` (`checks_output.txt`, `results.json`), `figures.py` → `figures/cd1_coupled_dial.png`.
