# Could clumping matter drive the rolling dial?

**Tree [4.4.2.12-O](../../../../../docs/TREE.md)** · open · 4 Gravity, spacetime, time › 4.4 The time study

![cl1](figures/cl1_clumpiness.png)

**Result.** The timing lines up, but the size doesn't. The rolling dial gives up its energy late, on the same schedule as galaxy clusters forming: half done by z ≈ 0.35, against z ≈ 0.32 for clusters. A straight line in the clustered fraction tracks it to 3.5%. But the energy of motion in everything that has clumped is only 1.5 millionths of matter's rest energy, about 100,000 times less than the energy the dial has given up since z = 3. Clumping can't pay for the dial by energy.

## Does it open a lead?

Partly. The energy route is closed. The timing is suggestive but could be a coincidence: any thawing dial lets go once dark energy starts to dominate, and clusters also form late. Two routes stay open:

- **Clocks, not energy:** the timescape model (Wiltshire) says clumps and voids keep different time, which changes what we infer without needing any energy. It is known and disputed, and it is not this law.
- **Solving dark matter and dark energy together:** dark matter is what builds the clusters. A dial that trades energy with dark matter (coupled dark energy, Amendola 2000) would make the dial's timing follow cluster growth naturally. It is known, it is testable, and it was not tested here.

## Checks (6/6)

- T1: timing. Half the change happens at z ≈ 0.35 for the dial, 0.32 for clusters and 0.90 for galaxies.
- T2: as matter clumps, the dial's energy falls. Clusters track it better than galaxies (3.5% vs 8.7% miss).
- T3: standard clumping-made dark energy would grow as matter clumps (w below −1). The dial shrinks (w above −1), so plain backreaction runs the wrong way for this dial.
- S1–S2: clumping's energy is 1.5 × 10⁻⁶ of matter's rest energy. All of dark energy is 1.4 × 10⁶ times more, and the dial's change since z = 3 is 9.4 × 10⁴ times more.
- S3: the clock route is a literature pointer only.

## Method

Clumping is the Press–Schechter collapsed fraction with an Eisenstein–Hu (no-wiggle) spectrum, σ8 0.81, Ωm 0.31, h 0.68, and the ΛCDM growth factor. The energy of motion uses V_c² = GM/R₂₀₀ for each halo mass. The dial is `dial-potential/quintessence.py` at slope 0.545 (with the CMB) and 0.818.

Files: `model.py`, `checks.py` (`checks_output.txt`, `results.json`, `curves.npz`), `figures.py` → `figures/cl1_clumpiness.png`.
