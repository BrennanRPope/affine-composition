"""A quark and an antiquark let go 6 apart: energy as they relax (adds "qqbar_let_go" to scan_results.json)."""
import json, binding as B
from grain import Grid
G = Grid("001", 16); cores = [((0, 1), B.cell(G, -3.0, 0.0)[1]), ((0, -1), B.cell(G, 3.0, 0.0)[1])]
psi, ph = G.ansatz(cores); ser = [(0, G.energy(psi, ph))]; prev = 0
for s in (50, 100, 200, 400, 800, 1600, 3000):
    psi, ph = B.relax_pinned(G, psi, ph, [], s - prev); prev = s; ser.append((s, G.energy(psi, ph)))
S = json.load(open("scan_results.json")); S["qqbar_let_go"] = ser
S.pop("qqbar", None); S["note"] = "qqbar held apart was dropped: the hold let the windings slip off and cancel (Dec 2)"
json.dump(S, open("scan_results.json", "w"), indent=1); print(ser)
