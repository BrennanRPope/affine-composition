# summary of rounds 13 to 17, where spin and i meet

**Tree [3.2.21-O](../../../../docs/TREE.md)** · open · 3 Quantum › 3.2 Spin and i

**Result:** spin and i meet at one spot. Take two of the operation's flips that are as incompatible as possible: they anticommute, and any reading of one leaves the other at 50/50. Turned smoothly with complex steps, those two flips give full 3D spin, and the third axis can only be a flip with i. The operation supplies each flip and each smooth turn. It doesn't force the sign that glues two flips, but with matrix values its order matters, and the sign is exactly where that order matters most and averages out to k = 0 (round 18). An earlier version wrongly called the operation commutative; that's true only with one dial on plain numbers.

![map](sum1_map.png)

## The five rounds in one line each
| Round | Question | Answer | Checks |
|---|---|---|---|
| 13 [mm-map](../3_2_12__mm-map/) | Which of Masanes and Müller's five rules for quantum theory does the operation touch? | Local tomography is the operation at k = +1 (a restatement). Three rules lie outside it. | 4 of 4 |
| 14 [smooth-turns](../3_2_15__smooth-turns/) | Can the operation's flip be built from smooth turns? | Yes, once steps are complex: a qubit turn about one axis with spin's half angle. Only k = −2 stays reversible. | 7 of 7 |
| 15 [lean-proof](../3_2_10__lean-proof/) | Can the coin rule → k = 0 chain be machine-checked? | Yes. CoinRule.lean compiled in CI run 145 against the pinned Mathlib. | sympy 5 of 5 |
| 16 [spin-3d](../3_2_16__spin-3d/) | Do two flips glue into 3D spin? | Yes, if they anticommute; then the third axis needs i. Commuting flips give no 3D turns. | 7 of 7 |
| 17 [uncertainty-sign](../3_2_18__uncertainty-sign/) | Does maximal uncertainty give the sign? | Yes, at any dial. Real numbers allow two such flips; a third needs i. | 6 of 6 |

## Pictures
![smooth turns](../3_2_15__smooth-turns/st1_turns.png)
![3D spin](../3_2_16__spin-3d/s3_spin.png)
![uncertainty](../3_2_18__uncertainty-sign/us1_sign.png)

## What it adds up to
- The operation shows up with three different dials: k = 0 for entropy, k = +1 for counting, and k = −2 for flips. It reads as a shared grammar, not one physical dial.
- "Why i" turns into "why does a bit have three fully incompatible questions", which is the same as asking for full 3D spin.
- Open question: a reason, from the axioms, to want the largest twist, which would supply the anticommuting sign.

## Ours vs known
- Known: Masanes & Müller 2011; Hardy 2001; the Pauli algebra and the spin-½ double cover; Maassen–Uffink 1988; mutually unbiased bases (Wootters & Fields 1989); Faddeev 1956; Tsallis 1988.
- Ours: reading each of these through the operation. That means the k = +1 restatement, the complex XOR step and the k = −2 pin, the "one sign rule glues two axes" reading, and checking that the operation's dial doesn't move the uncertainty peak.

## Lead?
Modest. It's the clearest tie this thread has found between spin and i. The operation alone doesn't produce quantum theory: the gluing sign is still a choice, though round 18 gives it a reading in the operation's own terms.
