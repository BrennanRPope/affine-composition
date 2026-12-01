# Re-sorts candidates.csv into the tables in README.md (between the two "candidates table" markers).
# To add a candidate: append a row to candidates.csv (next id, whose = your name, clue letters y/n/? or g for clue 8),
# then run: python3 render.py
import csv, re
rows = list(csv.DictReader(open("candidates.csv", encoding="utf-8")))
CL = ["c1_coiled", "c2_extra_axis", "c3_pull", "c4_erase_costs", "c5_no_loop", "c6_written_once", "c7_origin_of_gravity",
      "c8_inverse_square", "c9_crowd_gravity"]
MARK = {"y": "✓", "g": "✓+", "n": "·", "?": "?", "s": "smallest", "a": "every scale"}
for r in rows:
    r["met"] = sum(r[c] in "yg" for c in CL)
rows.sort(key=lambda r: (-int(r["fit"]), -r["met"], r["id"]))
out = ["| # | Noun | Whose | Fit | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | Clues met | One way? | Size | How probability comes out | How information comes out | Why this fit |",
       "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
for i, r in enumerate(rows, 1):
    who = "**Brennan**" if r["whose"] == "Brennan" else r["whose"]
    out.append("| " + " | ".join([str(i), f"**{r['noun']}** ({r['id']})", who, r["fit"]] + [MARK[r[c]] for c in CL]
                                 + [f"{r['met']} of 9", MARK[r["o1_one_way"]], MARK.get(r["o2_scale"], "?"),
                                    r["how_probability_comes_out"], r["how_information_comes_out"], r["why_this_fit"]]) + " |")
most = sorted(rows, key=lambda r: (-r["met"], -int(r["fit"]), r["id"]))[:10]
out += ["", "**Most clues met** (whatever the fit): " + "; ".join(f"{r['noun']} ({r['met']})" for r in most) + "."]
corr = [r["noun"] for r in rows if r["c8_inverse_square"] == "g"]
out += ["", "**Could give GR's corrections up close as well as 1/r² (clue 8, ✓+):** " + "; ".join(corr) + "."]
md = open("README.md", encoding="utf-8").read()
md = re.sub(r"(<!-- candidates table start -->).*?(<!-- candidates table end -->)", lambda m: m.group(1) + "\n" + "\n".join(out) + "\n" + m.group(2), md, flags=re.S)
open("README.md", "w", encoding="utf-8").write(md)
print(len(rows), "candidates rendered;", sum(r["whose"] == "Brennan" for r in rows), "Brennan's")
