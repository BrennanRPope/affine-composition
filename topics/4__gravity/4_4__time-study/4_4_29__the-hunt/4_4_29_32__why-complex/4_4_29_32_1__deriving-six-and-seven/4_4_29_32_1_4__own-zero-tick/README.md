**Tree [4.4.29.32.1.4-O](../../../../../../../docs/TREE.md)** · open · 4 Gravity, spacetime, time › 4.4 The time study › [4.4.29 the hunt](../../../README.md) › [4.4.29.32 why complex](../../README.md) › [4.4.29.32.1 deriving axioms 6 and 7](../README.md)

# Own-zero tick: does axiom 2 give axiom 6's tick part?

> Brennan, Dec 4, 2026, 20:17 CT (quoted in the main chat): "I just reset my usage and only have 8 hours, so please do
> your best to advance all projects". Earlier (Dec 3, 20:53): "if we've identified something as central and not proven,
> I think we can just keep working on it until we run into an answer."

**Result. Partly. Read as one record with the frame's own zero, a frame's last two entries make a tick that sees only
the step between them, which the operation builds. Add the frame's own rest and the tick with no pull is the dual turn
1 + ε on the two-part value (step, now), on any set (Lean). A pull with a fixed centre breaks the own zero; a pull
toward neighbours keeps it and gives each wave a circular or hyperbolic turn, but nothing here makes a pull linear, so
axiom 6's tick flag stays, narrowed to the pull.**

![Three panels: two histories that differ by their zero, the dual turn as a shear, and a wave's tick in three planes](figures/own_zero_tick.png)

*Left: two histories whose zeros differ by 1.5 tick the same way, so the tick can't see where the zero sits. Middle:
with no pull, the tick shears (step, now) to (step, now + step), the dual turn 1 + ε. Right: one wave on a ring of
cells pulled toward their neighbours goes round (circular), drifts (no pull, dual) or runs off (a push, hyperbolic).*

## The question

[Axiom 6](../../../../../../../docs/AXIOMS.md) rests on axiom 2's own zero since round 6
([4.4.29.32.1.2](../4_4_29_32_1_2__no-shared-zero/README.md), C119), and its one flag is the tick part: a frame's tick,
which writes the next entry from the last two, counts as one of axiom 6's turns only if those two entries are read as
one two-part value. Round 3 of [4.4.29.32.1.3](../4_4_29_32_1_3__one-joint-zero/README.md) (C120) read every record
as a value with one zero. A frame's last two entries are a record. Does that close the tick part?

## The journey

1. **First try: read the two entries as a meeting record.** Round 3's record of two number cells is their product. For
   a history that fails at once: 1·6 = 2·3, so the product can't tell the entries apart (`meeting_loses`). A history is
   one frame's values at two times, not two cells meeting, so the record that keeps them is the pair itself.
2. **The pair's one zero is the frame's own.** Both entries are the same frame's values, so moving the frame's zero by c
   moves both by c, and the next entry by c: T(c ∘ now, c ∘ before) = c ∘ T(now, before). Putting c = now's undo
   (`tick_from_zero`) gives next = now ∘ h(step), with step = before's undo ∘ now. The tick sees only the step, and
   the step is the operation's own displacement. The proof works on any group: no smoothness, grainy or finite
   included. Brute force on the integers mod 3: of all 3⁹ = 19,683 ticks, exactly 27 pass (checks.py).
3. **The frame's own rest.** The step is a rate, and axiom 2's frame keeps its own zero of rate too: moving it by c
   moves every step by c. That is round 6's theorem again, one level up (`tick_from_rest`): h(step) = step ∘ w with one
   fixed w, so next = now ∘ step ∘ w. Mod 3, exactly 3 ticks of the 27 pass, one for each w; on the units mod 7 the
   step rules that pass are exactly the 6 multiplications.
4. **On dial 0 that's the steady clock.** next = 2·now − before + w (`dial0_tick`), the step axiom 5 had and
   [6.2.9.3.1.1](../../../../../../../topics/6__big-problems/6_2_9__granularity-dial/6_2_9_3__particles-on-dial/6_2_9_3_1__with-momentum/6_2_9_3_1_1__two-entries/README.md)
   (C113) reached from steadiness. Written on the two-part value (step, now), shift the step by w and the tick is
   multiplication by the dual value 1 + ε: (step, now)·(1, 1) = (step, now + step) (`dual_tick`). So the last two
   entries are one two-part value, built by the operation, and the tick is one of axiom 6's turns on it.
5. **Miss: a spring with a centre.** A cell pulled toward a fixed place, next = 2·now − before − w·now, knows where
   zero sits, so moving the zero doesn't move it (`spring_moves_zero`). Own zero rules out every centred pull. That
   seems to kill the circular and hyperbolic planes, which need a pull.
6. **They come back through neighbours.** A pull toward a cell's neighbours sees only differences, so it keeps the
   frame's own zero (`ring3_zero`). On a ring of 12 cells each wave then ticks by a turn of size 1 (determinant 1):
   circular for a pull, hyperbolic for a push, dual for none (checks.py). That is C115's rule picking the plane, now
   with the pull coming from the neighbours.
7. **Miss: own zero doesn't make a pull linear.** A cubic pull toward a neighbour keeps the own zero and isn't linear
   (`cubic2_zero`, `cubic2_not_linear`). Round 6's own size (scaling) kills the cubic, but not the pull
   d₁³/(d₁² + d₂²), which keeps both the own zero and the own size and still isn't linear (checks.py). So a wave's
   tick is a turn only if the pull is linear in the neighbour differences, and nothing here forces that.

## What it means

The tick part of axiom 6 now splits in two. With no pull it's derived: own zero for a frame's record and its rest
makes the last two entries one two-part value, built from the displacement, and the tick is the dual turn on it. This
also answers the Reality Check lead that the axioms don't build displacements or histories: the own zero builds the
displacement as the one thing a tick may read. With a pull it isn't: own zero forces the pull to come from
neighbours, which is where the circular and hyperbolic planes come from, but not that the pull is linear. The flag
could be narrowed from "the last two entries are one two-part value" to "a pull is linear in the neighbour
differences"; that change to [AXIOMS.md](../../../../../../../docs/AXIOMS.md) waits for Brennan.

## Assumptions

- Sections A–B: any set with an operation that groups, has a right identity e and undoes (an inverse on both sides);
  for B only a right identity.
- Section C: dial 0 over the integers.
- Section D: integers in Lean; the size-free pull d₁³/(d₁² + d₂²), the ring of 12 and the brute-force counts are
  checked numerically only.
- Modelling readings: a frame's history entries share the frame's zero (axiom 2 on a record, as in C120); the frame's
  zero of rate is its own too (axiom 2 on the step); a tick reads only the last two entries (C113).

## Known vs new

- Known: maps commuting with every shift are shifts (Cayley; the centralizer of the regular action); Verlet's step and
  the lattice wave equation (a discretised Laplacian, waves of determinant-1 transfer matrices, elliptic or hyperbolic
  by trace); translation invariance forcing interactions to depend on differences (Noether's setting, standard).
- Ours (reframing): reading axiom 2's own zero on a frame's record and rate, the Lean proof that it makes the no-pull
  tick the dual turn on (step, now), and the bound that it can't make a pull linear.

## Checks

`python3 tools/run_checks.py` runs [checks.py](checks.py); saved output in [checks_output.txt](checks_output.txt).
Figure: [figure.py](figure.py). Lean:
[Lean_4_4_29_32_1_4__OwnZeroTick.lean](../../../../../../../lean-library/FusedAlgebra/Topics/Lean_4_4_29_32_1_4__OwnZeroTick.lean).

## Sources

- L. Verlet, "Computer experiments on classical fluids", Phys. Rev. 159 (1967) 98.
- 4.4.29.32.1.2 (C119), 4.4.29.32.1.3 (C120), 6.2.9.3.1.1 (C113) and 0.4.4.1 (C115) in this repo.
