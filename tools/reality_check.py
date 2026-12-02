#!/usr/bin/env python3
"""Write docs/REALITY-CHECK.md and docs/reality-check.svg from Root Composition's answer sheet.

The targets live in the theory-neutral repo https://github.com/BrennanRPope/reality-check
(RealityCheck/Targets.lean). A copy of their ids, areas and wording is kept in docs/reality-check-targets.tsv
so this script runs offline; refresh it with --targets PATH/TO/reality-check/RealityCheck/Targets.lean.
Root Composition's answers live in lean-library/RootCompositionRealityCheck.lean.

    python3 tools/reality_check.py            # rewrite the page and the picture
    python3 tools/reality_check.py --check    # fail if either is stale or an id is missing
    python3 tools/reality_check.py --targets ../reality-check/RealityCheck/Targets.lean
"""
import argparse
import csv
import html
import io
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ANSWERS = ROOT / "lean-library" / "RootCompositionRealityCheck.lean"
CACHE = ROOT / "docs" / "reality-check-targets.tsv"
PAGE = ROOT / "docs" / "REALITY-CHECK.md"
SVG = ROOT / "docs" / "reality-check.svg"
REPO = "https://github.com/BrennanRPope/reality-check"

AREAS = [
    ("matter", "Matter and particles"), ("forces", "Forces"), ("gravity", "Gravity"),
    ("light", "Light, the speed limit and moving frames"), ("quantum", "Quantum behaviour"),
    ("time", "Time, heat and information"), ("conservation", "What is conserved"),
    ("cosmos", "The universe as a whole"), ("numbers", "The numbers nature picked"),
]
EVIDENCE = [  # key, words, fill colour
    ("proved", "proved in Lean", "#2e7d32"),
    ("checked", "checked, not in Lean", "#26a69a"),
    ("partly", "partly shown", "#f9a825"),
    ("borrowed", "borrowed", "#8e6cc0"),
    ("forcedFit", "forced fit", "#e57357"),
    ("notYet", "not yet", "#b0b0b0"),
    ("ruledOut", "ruled out as it stands", "#c62828"),
]
WORDS = {k: w for k, w, _ in EVIDENCE}
FILL = {k: c for k, _, c in EVIDENCE}

TARGET = re.compile(r'^\s*t "([A-Z][0-9]+)" \.(\w+) "((?:[^"\\]|\\.)*)"', re.M)
ANSWER = re.compile(r'\{ id := "([A-Z][0-9]+)", evidence := \.(\w+)(.*?)\}(?=,\s*(?:--[^\n]*\s*)*\{|\s*\])', re.S)
NOTE = re.compile(r'note := "((?:[^"\\]|\\.)*)"')
PROOFS = re.compile(r'proofs := \[([^\]]*)\]')
VALUE = re.compile(r'value := some (\d+)')


def read_targets_lean(path):
    rows = [(m[1], m[2], m[3]) for m in TARGET.finditer(Path(path).read_text())]
    if not rows:
        sys.exit(f"no targets found in {path}")
    return rows


def read_cache():
    with CACHE.open(newline="", encoding="utf-8") as f:
        return [(r["id"], r["area"], r["observed"]) for r in csv.DictReader(f, delimiter="\t")]


def write_cache(rows):
    out = io.StringIO()
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(["id", "area", "observed"])
    w.writerows(rows)
    CACHE.write_text(out.getvalue(), encoding="utf-8")


def read_answers():
    text = ANSWERS.read_text()
    out = {}
    for m in ANSWER.finditer(text):
        body = m[3]
        note = NOTE.search(body)
        proofs = PROOFS.search(body)
        value = VALUE.search(body)
        out[m[1]] = {
            "evidence": m[2],
            "note": note[1].replace('\\"', '"') if note else "",
            "proofs": [p.strip().strip("`") for p in proofs[1].split(",") if p.strip()] if proofs else [],
            "value": value[1] if value else "",
        }
    return out


def svg(targets, answers):
    cell, gap, left, top = 46, 6, 250, 46
    by_area = [(key, title, [t for t in targets if t[1] == key]) for key, title in AREAS]
    widest = max(len(ts) for _, _, ts in by_area)
    width = left + widest * (cell + gap) + 20
    height = top + len(by_area) * (cell + gap) + 70
    p = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" '
         'font-family="Helvetica, Arial, sans-serif">',
         f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
         f'<text x="20" y="28" font-size="18" font-weight="bold" fill="#222">Root Composition against Reality Check: '
         f'{sum(answers.get(t[0], {}).get("evidence") == "proved" for t in targets)} of {len(targets)} targets met</text>']
    for row, (key, title, ts) in enumerate(by_area):
        y = top + row * (cell + gap)
        p.append(f'<text x="20" y="{y + cell / 2 + 5}" font-size="14" fill="#222">{html.escape(title)}</text>')
        for col, (tid, _, observed) in enumerate(ts):
            x = left + col * (cell + gap)
            ev = answers.get(tid, {}).get("evidence", "notYet")
            p.append(f'<g><title>{tid} ({WORDS[ev]}): {html.escape(observed)}</title>'
                     f'<rect x="{x}" y="{y}" width="{cell}" height="{cell}" rx="6" fill="{FILL[ev]}"/>'
                     f'<text x="{x + cell / 2}" y="{y + cell / 2 + 5}" font-size="13" text-anchor="middle" '
                     f'fill="#111">{tid}</text></g>')
    y = top + len(by_area) * (cell + gap) + 24
    x = 20
    for k, words, colour in EVIDENCE:
        p.append(f'<rect x="{x}" y="{y - 12}" width="14" height="14" rx="3" fill="{colour}"/>'
                 f'<text x="{x + 20}" y="{y}" font-size="13" fill="#222">{words}</text>')
        x += 30 + 7.2 * len(words)
    p.append(f'<text x="20" y="{y + 28}" font-size="12" fill="#555">Only a target proved in Lean counts as met. '
             f'Targets: {REPO}</text>')
    p.append("</svg>")
    return "\n".join(p) + "\n"


def page(targets, answers):
    n = len(targets)
    tally = {k: sum(answers[t[0]]["evidence"] == k for t in targets) for k, _, _ in EVIDENCE}
    met = tally["proved"]
    lines = [
        "# Reality Check: where Root Composition stands",
        "",
        f"Reality Check is a list of {n} things we know about reality, from particles to the whole universe, kept "
        f"in its own public repo so any theory of everything can be run against it: [{REPO.split('//')[1]}]({REPO}) "
        f"(Brennan, Dec 2, 2026: \"anything we know about reality that we're trying to match to this theory of "
        f"everything\"). This page is Root Composition's answer sheet. **{met} of {n} targets are met**: a target "
        "counts only when it is proved in Lean from the theory's own starting points, so the check fails on purpose "
        "until the theory is finished.",
        "",
        "![Root Composition against Reality Check: one square per target, coloured by how far the theory gets]"
        "(reality-check.svg)",
        "",
        "| How far | Targets |",
        "|---|---|",
    ]
    lines += [f"| {words} | {tally[k]} |" for k, words, _ in EVIDENCE if tally[k]]
    lines += [
        "",
        "## Run it",
        "",
        "On GitHub: the **Actions** tab, then **Reality Check**, then **Run workflow**. It builds the library, "
        "fetches the targets from the Reality Check repo, prints every target as MET or OPEN and fails while any "
        "is open. That red mark is the to-do list, not a broken build; normal CI never runs it.",
        "",
        "Locally, with the library built (`bash lean-library/build.sh`) and the Reality Check repo checked out "
        "next to this one, the steps are the ones in `.github/workflows/reality-check.yml`.",
        "",
        "## The best next target",
        "",
        "**M1, something that lasts and moves.** Masses (M3), identical particles (M7), exclusion (M6), spin on a "
        "particle (M5), antiparticles' masses (M8), decay rates (M2) and sizes (M11) all need a lasting object "
        "first. Today kept turns last on a cold net but never move, and move on a warm net but never last "
        "(C75, C99, C100).",
        "",
        "## Every target",
        "",
        f"The wording of each target is the Reality Check repo's ([TARGETS.md]({REPO}/blob/main/TARGETS.md)); the "
        "answers are in `lean-library/RootCompositionRealityCheck.lean`, and this page is written from it by "
        "`tools/reality_check.py`. Claim ids (C..) point to [CLAIMS.md](CLAIMS.md).",
    ]
    for key, title in AREAS:
        ts = [t for t in targets if t[1] == key]
        if not ts:
            continue
        lines += ["", f"### {title}", "", "| Id | What reality shows | Root Composition | Where it stands |",
                  "|---|---|---|---|"]
        for tid, _, observed in ts:
            a = answers[tid]
            note = a["note"]
            if a["proofs"]:
                note += " Lean: " + ", ".join(f"`{p}`" for p in a["proofs"]) + "."
            lines.append(f"| {tid} | {observed.replace('|', '/')} | {WORDS[a['evidence']]} | {note.replace('|', '/')} |")
    lines += [
        "",
        "## The five quick wins, honestly (Dec 2, 2026)",
        "",
        "Brennan asked to start on the targets that were already checked by script and only needed Lean (\"Quick "
        "wins first\"). There were five: light bending (G3), Mercury (G4), clocks slowing lower down (G5), complex "
        "amplitudes (Q4) and Bell's limit beaten up to 2√2 (Q5). Reading each one back to what it rests on, none "
        "could be made to count by a Lean proof alone, and that is the result of the round:",
        "",
        "- **G3 and G4, light bending and Mercury: borrowed.** Both numbers come out with nothing tuned (C69), but "
        "they rest on one working assumption, that syncing frames charges nothing for relabelling points, and kept "
        "fair at every order that assumption gives Einstein's equation (C80), so at this order the theory agrees "
        "because it is general relativity. And the measured values are themselves fitted: light bending is "
        "reported as the PPN parameter γ and Mercury's 43″ is a residual from ephemerides fitted in the PPN "
        "framework. By the testing rule (CONTRIBUTING.md) the comparison is borrowed, so proving the number in Lean "
        "would not make it count.",
        "- **G5, clocks slow lower down: borrowed.** The price of energy at a place is its clock rate, proved in "
        "Lean (C70). But that every mass slows clocks the same way is put in by hand, the borrowed piece in "
        "docs/AXIOMS.md section 4, and that is the slowing itself.",
        "- **Q4, complex amplitudes: forced fit.** Axioms 1 to 3 with flagged axioms 6 and 7 pick complex values "
        "(C82). But axioms 6 and 7 are the two readings that were found to make complex values fall out, so getting "
        "complex values from them is a fit to this very target.",
        "- **Q5, Bell's limit beaten up to 2√2: partly, and the Lean part is new.** This round proved in Lean that "
        "the half-turn reading rule caps the CHSH sum at 2√2 (8 − S² is a sum of squares, Tsirelson's bound), "
        "reaches it exactly at the usual settings, and sends no signal "
        "(`Entanglement.half_turn_never_more`, `half_turn_reaches`, `half_turn_no_signal`, beside the old "
        "`chshFixed_pm` for Bell's 2). What stands between Q5 and met is upstream: the half-turn rule comes from "
        "flagged axioms 6 and 7 (C98) and the append-only log (C25, a hypothesis). If both were derived, or if "
        "flagged axioms were taken as the theory's own starting points and C25 were proved, Q5 would count.",
        "",
        "So the score stays at zero, and the shortest road off it is Q5's two upstream pieces, not more Lean on the "
        "numbers.",
        "",
        "## Assumptions",
        "",
        "- An answer is labelled by the claims it cites in docs/claims.csv; where a claim rests on flagged axioms "
        "or a working assumption, the note says so.",
        "- Proved means a named Lean theorem exists in the library. The run checks the names, not that each "
        "theorem means what the note says; that is for a reader to judge.",
        "- The target list is not finished. Ids are permanent in the Reality Check repo.",
        "",
        "## Known vs new",
        "",
        "The targets are known physics, with sources in the Reality Check repo. Most proved answers here are "
        "reframings of known mathematics (velocity addition, the Thomas twist, quaternion turns). Checking a "
        "theory against a public, machine-run list of observations is a known idea in spirit; this list and its "
        "Lean form are new.",
        "",
    ]
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--targets", help="refresh the cached target list from this Targets.lean")
    args = ap.parse_args()
    if args.targets:
        write_cache(read_targets_lean(args.targets))
        print(f"wrote {CACHE.relative_to(ROOT)}")
    targets = read_cache()
    answers = read_answers()
    ids = {t[0] for t in targets}
    errors = [f"no answer for {i}" for i in sorted(ids - answers.keys())]
    errors += [f"answer for unknown target {i}" for i in sorted(answers.keys() - ids)]
    errors += [f"{i}: unknown evidence {a['evidence']}" for i, a in answers.items() if a["evidence"] not in WORDS]
    if errors:
        sys.exit("\n".join(errors))
    want = {PAGE: page(targets, answers), SVG: svg(targets, answers)}
    if args.check:
        stale = [p for p, text in want.items() if not p.exists() or p.read_text(encoding="utf-8") != text]
        if stale:
            sys.exit("stale: " + ", ".join(str(p.relative_to(ROOT)) for p in stale)
                     + " (run python3 tools/reality_check.py)")
        print("Reality Check page and picture are current.")
        return
    for p, text in want.items():
        p.write_text(text, encoding="utf-8")
        print(f"wrote {p.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
