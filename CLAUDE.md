# CLAUDE.md

A fresh session should read [README.md](README.md) and then [INDEX.md](INDEX.md) before doing anything else, then [IN-PROGRESS.md](docs/IN-PROGRESS.md).

Conventions:
- Brennan's rule: an outcome must be geometric, with a geometric underpinning we're sure of, before it counts.
- Be honest about what is already known math and what might be new.
- Lean is core Lean 4 only (no mathlib) unless a file says otherwise.
- One folder per topic under `topics/<group>/`, where the group is one of framework, shapes, physics, big-problems, branches or reviews (INDEX.md lists each group). Pages that aren't topics (glossaries, ledgers, plans) live in `docs/`. Keep scripts and their saved output together, and keep large generated data out of git (see docs/DATA.md).
- Keep INDEX.md up to date when a topic or page is added.
- When a new result could help mathematicians (a formal check, a sharp open question, a measurable number, a useful negative result), add it to the "What's here that could help mathematicians" catalog in README.md, with its status and an honest novelty label. Leave out pure re-derivations.
- Keep the "Promising leads" section of README.md current as work reports: one or two lines per lead (what it is, status, link), known math kept apart from our claims.
- Design principle (Brennan, Nov 25, 2026): build on existing published work first and follow the literature's names, notation and conventions; label anything beyond it as new. See CONTRIBUTING.md.
- More design principles (Brennan, Nov 26, 2026): (a) try every new not-in-print fact against the main goals, quantum gravity and the theory of everything first, then the Millennium problems, and record it in topics/reviews/new-facts-levers/; (b) for any problem, look at the dial map (topics/framework/dial-map/) first to find neighbouring work; (c) the neighbour search includes Mathlib's Lean proofs, as functions to depend on or borrow, not just the literature (topics/reviews/mathlib-map/); (d) always watch for new dials in the affine-composition vein.
- Every write-up has an "Assumptions" section (the hypotheses its theorems carry, any modeling assumptions, which claims are only checked numerically) and every claim is marked known (with sources) or new, either in a "Known vs new" section next to it or as a row in the running tally docs/KNOWN-VS-YOURS.md. `python3 tools/assumption_sections.py` lists the write-ups that still lack an Assumptions section.
- Before adding a name or symbol, check docs/NAMING-COLLISIONS.md and add a row for any new clash.
- CI (`.github/workflows/ci.yml`) rebuilds the Lean library, fails on any `sorry`, `axiom`, `opaque` or non-standard axiom, fails if ASSUMPTIONS.md is stale, and runs every `topics/**/checks*.py`. After changing the library, copy `lean-library/build/theorems.tsv` over `lean-library/theorems.tsv`, run `python3 tools/theorems_md.py` and `python3 tools/assumptions.py`, and commit the results. A check script whose expected results change needs its saved `*_output.txt` updated too.
