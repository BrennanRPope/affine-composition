**Tree [6.2.9.3.1.1-O](../../../../../../docs/TREE.md)** · open · 6 Big open problems › 6.2 Navier–Stokes › 6.2.9 The granularity dial › [6.2.9.3 particles on the dial](../../README.md) › [6.2.9.3.1 with momentum](../README.md) · also at 4.4 (the hunt)

# Two entries from no time direction: does axiom 5 follow?

> Brennan, Dec 3, 2026, 20:38 UTC: "Let's keep hammering away at the law from a purely mathematical approach. No
> picture". At 20:53: "if we've identified something as central and not proven, I think we can just keep working on it
> until we run into an answer." At 21:23: "the guideline is both central and low."

**Result. Mostly yes. If a frame's update has no time direction (a run read backwards obeys the same rule, as C35 makes
time directionless), then reading only the last entry can't hold a sync pull at all, and reading the last two entries
can, but only with the memory dial at μ = 1, no loss (Verlet). All of this is in Lean. So "no time direction" gives
axiom 5's form with x = 2 as the smallest window, and fixes μ = 1.** Two things stay open: why the window isn't three or
more, and the cost: with no loss the frames ring forever and never settle, while particles on the grain moved only
with a small loss (6.2.9.3.1). Axiom 5's flag stays.

## The question

[Axiom 5](../../../../../../docs/AXIOMS.md) says each point's next entry is written from its last x entries, with
x = 2 and a memory dial μ = e^(−γΔt) used so far, chosen because results needed it. The axioms already say time has no
direction (C35: a dial that pushes back gives time no direction, proved in Lean). Does that pick x and μ?

## What was found

1. **One entry can't hold a pull** (`one_entry_undoes`, `one_entry_no_pull`). A one-entry rule a ↦ g(a) with no time
   direction must undo itself: g(g(a)) = a. A linear sync pull a ↦ a − c·a then needs (1 − c)² = 1, so c = 0 (no
   pull) or c = 2 (a flip). Neighbours that tend to agree (axiom 3) pull for real, so one entry is out.
2. **Two entries can, and only without loss** (`two_entry_undoes`, `verlet_undoes`, `undoing_forces_no_loss`). A
   two-entry rule with no time direction satisfies G(a, G(a, b)) = b, where a is the last entry and b the one before.
   The momentum rule a + μ·(a − b) + F(a) does this for every pull F when μ = 1, and for no other μ once F isn't zero.
   checks.py runs a ring of 20 frames 500 steps forward and back: μ = 1 returns to the start, μ = 0.95 doesn't.
3. **The price: no settling** (checks.py C). With μ = 1 the spread of the frames' angles keeps its size over 4000
   steps. Agreement shows up as ringing about the shared value, not as settling into it.

## What it means

Axiom 5's "read the last x entries" is no longer a free patch: "no time direction" forces x ≥ 2 and, at x = 2, μ = 1.
What remains is a reading, not a choice of numbers: **the update reads as few past entries as it can.** With that, x = 2
exactly. Two tensions are now in plain view. Lossy runs (μ < 1), which helped particles move off the grain (6.2.9.3.1)
and anneal kept turns (C78), carry a time direction, so they are forced fits by this test. And axiom 7's derivation
reads axiom 3 as settling to exact agreement (AXIOMS.md, axiom 7), which a lossless update never does; with no time
direction, "tend to agree" has to mean "pulled toward", not "settles at". On Brennan's yes (Dec 3, 22:05, "Yes,
reword them"), axiom 5's note on [AXIOMS.md](../../../../../../docs/AXIOMS.md) now rests on "fewest entries"; its flag stands.

## Assumptions

- The update reads a fixed window of past entries and is the same at every step (deterministic, as the log is).
- No time direction is read as: every run, read backwards, obeys the same rule (C35's two-way rule is of this kind).
- Section A's pull is linear; section B's pull F is any function of the last entry; values in a commutative ring with
  no zero divisors where a step needs it.
- Checks: a ring of 20 frames with a linear pull, numerically only.

## Known vs new

- Known: time-reversible integrators and the Verlet (leapfrog) step are reversible; one-step reversible maps are
  involutions (standard; Hairer, Lubich and Wanner, *Geometric Numerical Integration*, 2006, ch. V).
- Ours (reframing): reading axiom 5 through C35's "no time direction", the Lean proofs that one entry can't hold a pull
  and that two force μ = 1, and the tension this puts on the lossy runs and on "settling".

## Checks

`python3 tools/run_checks.py` runs [checks.py](checks.py); saved output in [checks_output.txt](checks_output.txt).
Lean: [Lean_6_2_9_3_1_1__TwoEntries.lean](../../../../../../lean-library/FusedAlgebra/Topics/Lean_6_2_9_3_1_1__TwoEntries.lean).

## Sources

- E. Hairer, C. Lubich, G. Wanner, *Geometric Numerical Integration*, Springer 2006, chapter V (symmetric methods).
- L. Verlet, Phys. Rev. 159 (1967) 98, for the step.
- 6.2.9.3.1 (momentum on the clock net), 4.4.23 (C35, the two-way dial) in this repo.
