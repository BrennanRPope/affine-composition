**Tree [4.4.20.1-S](../../../../../docs/TREE.md)** · solid · 4 Gravity, spacetime, time › 4.4 The time study › [4.4.20 the grown helix](../README.md)

# A leaning helix: is a particle's speed the tilt of its clock?

> Brennan, Dec 4, 2026, 03:46 UTC: "I wonder if the helix rotation is really the path a particle took and particles
> are rotating, but not always perpendicular to the flow of time." Told that a tilt could be speed, with a limit where
> the turn lies flat along time, at 03:48: "Have it checked". On the open question this left, at 04:52: "Check the
> wall".

## The result first

**Yes, if the whole helix leans and the lean is hyperbolic.** A particle whose clock helix leans away from the frame's
time direction drifts through space, and the lean is its speed. Only a hyperbolic lean (the kind with a² − b² = 1)
gives what we see: every speed below one limit, moving clocks running slow, and speeds that combine as
(u + v)/(1 + uv). A circular lean, the way axiom 6's turns turn, has no speed limit and makes moving clocks run fast,
so it can't be the lean. And the leaning clock's own turning, read from the frame, is a wave across space with
frequency and wavenumber on the mass shell: de Broglie's matter wave falls out. All of this is known physics
(relativity, de Broglie 1924); what is ours is reading it as the time helix leaning. Proved in Lean on rationals:
[`Lean_4_4_20_1__LeaningHelix.lean`](../../../../../lean-library/FusedAlgebra/Topics/Lean_4_4_20_1__LeaningHelix.lean).

**And the operation's own wall is that lean's light speed** (finding 5). Read the operation's lift as the Doppler
factor squared, as [4.1.1](../../../4_1_1__relativity/README.md) did on Nov 25: then composing is
velocity addition, the lean is hyperbolic, and the wall is exactly where the speed reaches light and the moving clock
stops. On the real line the operation can only lean hyperbolically; a circle can't be kept. Two catches: the wall is
light going one way only (the other way sits at infinity, which the operation never reaches either), and across the
wall speeds pass light. A core result since Dec 4, 05:01 (Brennan: "Add to core"), claim C114.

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

5. **The wall is the lean's light speed** (section D, `Wall`). Take an element of the circle operation with lift
   s = 1 + d. Reading s as the Doppler factor squared, the speed is v = (s − 1)/(s + 1), and composing elements
   multiplies lifts, which is velocity addition (`Relativity.dop_vel`, 4.1.1). Then:
   - v = −1, light, exactly at the wall s = 0 (`light_iff_wall`); below light exactly when s > 0
     (`below_light_iff`); past light when s < 0 (`past_wall`).
   - The lean is hyperbolic: a² = (s + 1)²/(4s), b² = (s − 1)²/(4s), a² − b² = 1 (`lean_hyperbola`), with a = γ.
   - Near the wall the moving clock's rate, 1/a, goes to zero (`clock_stops_near_wall`): the lean lies flat along the
     light cone and the clock stops, exactly at the wall and nowhere before it.
   - The undo s ↦ 1/s reverses the speed (`undo_flips`), so the other light speed is at s = ∞. Neither edge is
     reached by composing elements: the wall is absorbing (light plus anything is light), and no finite product of
     nonzero lifts is zero or infinite.
   - The operation can't make a circular lean on the real line (`forced_hyperbola`): a lean that stretches one
     light-cone axis by s and shrinks the other by 1/s keeps no circle, only the hyperbola. So the circular turns of
     axiom 6 need the complex values of axiom 7; the real operation leans only hyperbolically.

   What this does not fix: the reading "lift = Doppler factor squared" is a choice of ruler. Any smooth way to turn
   the lift's multiplication into a lean is this one up to units (speed as tanh of a multiple of ln s), and in every
   one the wall s = 0 is light, since ln s runs to −∞ there. The value of c stays a choice of units (H9).

## What it means

His picture holds with one correction (lean the helix, not only its circle) and one requirement (the lean must be
hyperbolic). That requirement is a real fork: the turns at a cell are circular (axiom 6, complex values), but the
lean between time and space must be hyperbolic. The axioms do have a time direction set apart from space (C81 lists
it among what the axioms give for Lovelock, a checked claim, not Lean), and the operation already has a speed wall
that is the same for every observer (4.4.20, H9: c ∘ v = c on the s rung). So the lean reading fits what is there, and
finding 5 closes the question it left: on the real line the operation's multiplication of lifts is a hyperbolic lean,
its wall is that lean's light speed, and a circular lean can't come from it. "Speed is the clock's lean" is then a
statement about the operation, with one ruler choice (lift = Doppler factor squared) that only sets units. Most of
this was already on main (4.1.1, Nov 25; 4.4.20 H9); what the check adds is the tie to the leaning clock, the clock
stopping exactly at the wall, the one-sidedness, and that no circle can be kept. The open fork is now elsewhere: the
turns at a cell are circular (complex, axiom 7) while the lean is hyperbolic (real), and nothing here says why a
particle needs both.

## Assumptions

- A particle carries a clock that turns at a steady rate w along its own time (axiom 2's clock; the turn rate is
  taken, not derived).
- The lean between time and space is hyperbolic. Findings 1 to 4 take this from relativity; finding 5 shows the
  operation's real multiplication gives it, once its lift is read as the Doppler factor squared (a ruler choice that
  sets units).
- Units with the speed limit equal to 1.
- Everything is proved in Lean on rationals or whole numbers; "a closed circle returns to its start" (finding 1) is
  stated, not proved.

## Known vs new

- **Known:** speed as the tilt of a worldline, time dilation and velocity addition from hyperbolic rotations
  (Minkowski 1908); a particle's internal clock read in a moving frame as a matter wave (de Broglie 1924); the
  electron's path as a helix whose axis is its mean velocity (Schrödinger 1930's zitterbewegung; Hestenes 1990).
- **Reframing (ours):** reading these as the time helix of 4.4.20 leaning, with the angle as the wave and the climb as
  the clock, and the check that a circular lean (the turns of axiom 6) can't be the lean.
- **Known:** the Doppler factor multiplies as speeds compose (Bondi's k-calculus, 1964), and a real squeeze keeps
  only hyperbolas (linear algebra). That velocity addition is the circle operation was shown here in 4.1.1.
- **Reframing (ours):** the operation's wall as the leaning clock's light speed, where the clock stops; the wall being
  one light speed only, with the other at infinity.

## Sources

- H. Minkowski, "Raum und Zeit", Physikalische Zeitschrift 10 (1909) 104–111.
- L. de Broglie, *Recherches sur la théorie des quanta*, thesis, Paris (1924).
- E. Schrödinger, "Über die kräftefreie Bewegung in der relativistischen Quantenmechanik", Sitzungsber. Preuss. Akad.
  Wiss. (1930) 418–428.
- H. Bondi, *Relativity and Common Sense*, Doubleday (1964), the k-calculus.
- D. Hestenes, "The zitterbewegung interpretation of quantum mechanics", Foundations of Physics 20 (1990) 1213–1232.
