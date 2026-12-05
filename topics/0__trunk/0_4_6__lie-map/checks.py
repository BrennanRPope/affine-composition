"""Checks that the Lie map's data (lie_map.tsv) matches the pages it cites. Standard library only, under a second.
L1 every row has a known status; L2 every cited token is really in the cited file (whitespace collapsed);
L3 every row marked tied, bounded, pattern or brushed cites something, and untouched rows cite nothing;
L4 untouched rows: their search pattern finds nothing in any topic page (outside this page and 0.4.5's own literature table);
L5 every cited topic file sits in a page registered in docs/TREE.tsv; L6 the tally in README.md matches the data.
Run through the runner: python3 tools/run_checks.py (or python3 checks.py from this folder)."""
import csv, re, sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
STATUSES = {"T": "tied", "N": "bounded (law fails, kept)", "Tp": "tied by pattern", "Np": "bounded by pattern",
            "B": "brushed", "U": "untouched"}
rows = list(csv.DictReader(open(HERE / "lie_map.tsv", encoding="utf-8"), delimiter="\t"))
fails = 0


def say(ok, name, msg, detail=""):
    global fails
    fails += not ok
    print(f"{'PASS' if ok else 'FAIL'} {name} {msg}" + (f"  | {detail}" if detail else ""))


norm = lambda s: re.sub(r"\s+", " ", s)
cache = {}
def text(p):
    if p not in cache:
        f = ROOT / p
        cache[p] = norm(f.read_text(encoding="utf-8")) if f.exists() else None
    return cache[p]

bad = [r["id"] for r in rows if r["status"] not in STATUSES]
say(not bad, "L1", f"all {len(rows)} rows carry a known status", ", ".join(bad))

missing, cited = [], set()
for r in rows:
    for ev in filter(None, r["evidence"].split(" ;; ")):
        p, tok = ev.split("::", 1)
        cited.add(p)
        t = text(p)
        if t is None or norm(tok) not in t:
            missing.append(f"{r['id']}: {p} lacks {tok!r}")
say(not missing, "L2", f"every cited token is in its file ({sum(len(r['evidence'].split(' ;; ')) for r in rows if r['evidence'])} citations, {len(cited)} files)", "; ".join(missing))

odd = [r["id"] for r in rows if (r["status"] == "U") == bool(r["evidence"])]
say(not odd, "L3", "reached rows cite evidence, untouched rows cite none", ", ".join(odd))

pages = [f for f in (ROOT / "topics").rglob("*.md")
         if "0_4_6__lie-map" not in str(f) and not str(f).endswith("0_4_5__operation-across-lie-families/README.md")]
corpus = {f: f.read_text(encoding="utf-8", errors="ignore") for f in pages}
hits = []
for r in rows:
    if r["absent"] and (r["status"] == "U" or r["id"] == "D4"):
        pat = re.compile(r["absent"])
        # quick filter: the exceptional patterns need their name on the line, so skip files without it
        key = {"F4": ("F4", "F₄"), "E6": ("E6",), "E7": ("E7", "E₇")}.get(r["id"])
        for f, t in corpus.items():
            if key and not any(k in t for k in key):
                continue
            if pat.search(t):
                hits.append(f"{r['id']} in {f.relative_to(ROOT)}")
say(not hits, "L4", f"untouched rows: nothing in {len(pages)} topic pages mentions them (D4's triality too)", "; ".join(hits))

reg = [row["path"] for row in csv.DictReader(open(ROOT / "docs" / "TREE.tsv", encoding="utf-8"), delimiter="\t")]
orphan = [p for p in cited if p.startswith("topics/") and not any(p.startswith(q + "/") for q in reg)]
say(not orphan, "L5", "every cited topic file belongs to a registered tree page", ", ".join(orphan))

tally = Counter(r["status"] for r in rows)
line = "Tally: " + ", ".join(f"{k} {tally[k]}" for k in STATUSES)
readme = (HERE / "README.md").read_text(encoding="utf-8")
say(line in readme, "L6", "README's tally matches the data", line)
print(f"{6 - fails} of 6 pass")
sys.exit(1 if fails else 0)
