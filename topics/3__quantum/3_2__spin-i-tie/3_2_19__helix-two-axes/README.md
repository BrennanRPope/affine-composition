# Round 19: the time helix chain run on two axes

**Tree [3.2.19-O](../../../../docs/TREE.md)** · open · 3 Quantum › 3.2 Spin and i

**Result:** run on two axes, the helix law becomes the known rule for composing 3D rotations: g₁ ∘ g₂ = (g₁ + g₂ + g₁×g₂)/(1 − g₁·g₂), with g = tan(angle/2) along each axis (Rodrigues 1840). Its twist, the difference between the two orders, is the cross product. For small steps the twist peaks at 90°, where the flips anticommute. Bigger steps peak at a smaller angle, cos(angle) = tan²(step/2). The helix doesn't make the sign. The cross product comes from the spin product, and with commuting flips there's no twist at all.

![twist](ht1_twist.png)

## What the picture shows
- **Left:** for two steps of the same size, the twist against the angle between their axes. 3° steps peak at 90°; 80° steps peak at 45°.
- **Right:** on one axis the helix law adds angles, and order doesn't matter. On two axes a cross-product term appears, and that's the twist.

## Checks (6 of 6 pass, `checks.py`)
- H1: on plain numbers, at k = 0 and d = +1, the two-dial law is tangent addition, so the helix chain adds angles.
- H2: on two axes it is (g₁ + g₂ + g₁×g₂)/(1 − g₁·g₂), matching the composed spin steps exactly on 300 random pairs.
- H3: on a shared axis the cross term vanishes, and H1 comes back.
- H4: twist = 2(g₁×g₂)/(1 − g₁·g₂).
- H5: the twist peaks where cos(angle) = tan²(step/2): 90.0° for 3° steps, 86.4° for 29°, 72.5° for 57°, and 45.0° for 80°.
- H6: on two axes whose flips commute (two separate bits), the twist is zero for every pair of steps.

## Ours vs known
- Known: the composition rule (Rodrigues 1840; Gibbs's vector form), and that its cross term comes from the quaternion/Pauli product. The helix law itself is the Coleman–McGuinness two-dial law (bridges-study/helix-from-operation).
- Ours: running the helix chain on two axes and asking where its twist peaks.

## Lead?
Not a new lead. It's a clean consistency check: the helix law extends to full 3D rotations, which may help the bridges thread. The anticommuting sign still has to be put in through the spin product. The helix law doesn't make it.
