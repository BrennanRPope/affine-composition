**Tree [4.4.20.1-O](../../../../../docs/TREE.md)** · open · 4 Gravity, spacetime, time › 4.4 The time study › [4.4.20 the grown helix](../README.md)

# A leaning helix: is a particle's speed the tilt of its clock?

> Brennan, Dec 4, 2026, 03:46 UTC: "I wonder if the helix rotation is really the path a particle took and particles
> are rotating, but not always perpendicular to the flow of time." Told that a tilt could be speed, with a limit where
> the turn lies flat along time, at 03:48: "Have it checked".

## The result first

**Yes, if the whole helix leans and the lean is hyperbolic.** A particle whose clock helix leans away from the frame's
time direction drifts through space, and the lean is its speed. Only a hyperbolic lean (the kind with a² − b² = 1)
gives what we see: every speed below one limit, moving clocks running slow, and speeds that combine as
(u + v)/(1 + uv). A circular lean, the way axiom 6's turns turn, has no speed limit and makes moving clocks run fast,
so it can't be the lean. And the leaning clock's own turning, read from the frame, is a wave across space with
frequency and wavenumber on the mass shell: de Broglie's matter wave falls out. All of this is known physics
(relativity, de Broglie 1924); what is ours is reading it as the time helix leaning. Proved in Lean on rationals:
[`Lean_4_4_20_1__LeaningHelix.lean`](../../../../../lean-library/FusedAlgebra/Topics/Lean_4_4_20_1__LeaningHelix.lean).

## What was found

1. **The helix must lean, not just its circle.** If only the plane of the turn tilts while the helix still climbs
   along time, each coil wobbles in time and comes back to the same place: no drift. Motion needs the climb itself to
   lean, so the helix's axis is the particle's path. (A closed circle returns to its start; no Lean needed.)
2. **A circular lean has no speed limit and fast clocks** (`circ_speed_unbounded`, `circ_clock_fast`). Leaning the
   time direction by a circular turn, (a, b) with a² + b² = r², gives speed b / a past any bound (whole-number points
   (2n, n² − 1, n² + 1)), and the frame's time per tick of the moving clock is a / r < 1: moving clocks would run fast.
   Lying flat along time is infinite speed, not a limit.
3. **A hyperbolic lean has both** (`hyper_speed_below_one`, `hyper_clock_slow`, `hyper_compose`). With a² − b² = 1,
   the speed b / a stays below 1, a moving clock takes a ≥ 1 frame ticks per tick of its own (time dilation, a = γ),
   and two leans compose by multiplying and stay hyperbolic, which is relativity's velocity addition. The limit is
   approached, never reached: the hyperbola never lies flat along its asymptote.
4. **The leaning clock is a matter wave** (`tilted_phase`, `mass_shell`). A clock turning at rate w along its own
   time τ = a·t − b·x, read in the frame, turns at frequency w·a and, at one moment, varies across space with
   wavenumber w·b. These are energy and momentum (w·γ and w·γ·v), and (w·a)² − (w·b)² = w²: the mass shell.
   Brennan's earlier split between the angle (which can come back round) and the climb (which can't) is what makes
   this work: the angle is the wave, the climb is the clock.

## What it means

His picture holds with one correction (lean the helix, not only its circle) and one requirement (the lean must be
hyperbolic). That requirement is a real fork: the turns at a cell are circular (axiom 6, complex values), but the
lean between time and space must be hyperbolic. The axioms do have a time direction set apart from space (C81 lists
it among what the axioms give for Lovelock, a checked claim, not Lean), and the operation already has a speed wall
that is the same for every observer (4.4.20, H9: c ∘ v = c on the s rung). So the lean reading fits what is there, but
nothing here derives the hyperbolic lean from the operation; it is taken from relativity. A lead worth a little
more: whether the s rung's wall and the hyperbolic lean are the same thing in the operation's own terms, which would
make "speed is the clock's lean" a statement about the operation rather than about relativity.

## Assumptions

- A particle carries a clock that turns at a steady rate w along its own time (axiom 2's clock; the turn rate is
  taken, not derived).
- The lean between time and space is hyperbolic. This is relativity's, unproven here; the circular case is shown to
  fail.
- Units with the speed limit equal to 1.
- Everything is proved in Lean on rationals or whole numbers; "a closed circle returns to its start" (finding 1) is
  stated, not proved.

## Known vs new

- **Known:** speed as the tilt of a worldline, time dilation and velocity addition from hyperbolic rotations
  (Minkowski 1908); a particle's internal clock read in a moving frame as a matter wave (de Broglie 1924); the
  electron's path as a helix whose axis is its mean velocity (Schrödinger 1930's zitterbewegung; Hestenes 1990).
- **Reframing (ours):** reading these as the time helix of 4.4.20 leaning, with the angle as the wave and the climb as
  the clock, and the check that a circular lean (the turns of axiom 6) can't be the lean.
- **Unsure:** whether the operation itself picks the hyperbolic lean (the s rung's wall is a candidate).

## Sources

- H. Minkowski, "Raum und Zeit", Physikalische Zeitschrift 10 (1909) 104–111.
- L. de Broglie, *Recherches sur la théorie des quanta*, thesis, Paris (1924).
- E. Schrödinger, "Über die kräftefreie Bewegung in der relativistischen Quantenmechanik", Sitzungsber. Preuss. Akad.
  Wiss. (1930) 418–428.
- D. Hestenes, "The zitterbewegung interpretation of quantum mechanics", Foundations of Physics 20 (1990) 1213–1232.
