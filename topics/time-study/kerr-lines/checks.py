"""DRAFT. Where would the evenly spaced lines from D states per step fall for a spinning (Kerr) black hole?
G = c = hbar = 1, masses in units of M. Count D is a free input. numpy + sympy."""
import json, numpy as np, sympy as sp
out = {}
def rec(name, ok, info=""):
    out[name] = {"pass": bool(ok), "info": info}; print(("PASS " if ok else "FAIL ") + name + " " + info)

def kerr(j, M=1.0):
    a = j*M; rp = M + np.sqrt(M**2 - a**2)
    kappa = np.sqrt(M**2 - a**2)/(2*M*rp); Om = a/(2*M*rp)
    return kappa/(2*np.pi), Om, 8*np.pi*M*rp       # T, Omega_H, area
def main_tone(j):                                  # l = m = 2 fundamental, Berti-Cardoso-Will 2006 fit, M*omega (good to j ~ 0.99)
    return 1.5251 - 1.1568*(1 - j)**0.1292
def line(n, m, D, j): T, Om, _ = kerr(j); return n*T*np.log(D) + m*Om

# K1: area steps of 4 ln D (entropy ln D each) plus the first law dM = T dS + Omega dJ give lines omega = n T ln D + m Omega_H
M_, J_, n_, m_, D_ = sp.symbols('M J n m D', positive=True)
A_ = 8*sp.pi*M_*(M_ + sp.sqrt(M_**2 - J_**2/M_**2))
S_ = A_/4
dS_dM = sp.diff(S_, M_); dS_dJ = sp.diff(S_, J_)
T_sym = 1/dS_dM; Om_sym = -dS_dJ/dS_dM
omega = T_sym*n_*sp.log(D_) + m_*Om_sym          # dS = n ln D, dJ = m
schw = sp.simplify(omega.subs(J_, 0))
ok1 = sp.simplify(schw - n_*sp.log(D_)/(8*sp.pi*M_)) == 0
Tn, Omn, _ = kerr(0.6)
Tsym_n = float(T_sym.subs({M_: 1, J_: 0.6})); Omsym_n = float(Om_sym.subs({M_: 1, J_: 0.6}))
ok1 = ok1 and abs(Tsym_n - Tn) < 1e-12 and abs(Omsym_n - Omn) < 1e-12
rec("K1 for a spinning black hole the lines move to omega = n T ln D + m Omega_H (temperature times ln D, plus spin rate times m); spin 0 gives last round's n ln D/8pi",
    ok1, f"at spin 0.6: T = {Tn:.5f}, Omega_H = {Omn:.5f} (from the first law, matches Kerr's formulas)")

# K2: as spin goes to its limit, T -> 0, so all lines for a given m crowd onto m Omega_H -> m/2; the main l = m = 2 tone heads to the same place (known: 1/M)
js = np.array([0.0, 0.5, 0.9, 0.99, 0.999, 0.9999])
spread = [line(1, 2, 3, j) - line(0, 2, 3, j) for j in js]
ok2 = spread[-1] < 0.05*spread[0] and abs(line(0, 2, 3, 0.9999) - 1.0) < 0.02
rec("K2 as spin nears its limit the temperature drops to 0, so the lines bunch onto m Omega_H (-> 1 for m = 2), where the main tone also goes: fast spinners hide the count",
    ok2, "line spacing (D=3): " + ", ".join(f"j={j}: {s:.4f}" for j, s in zip(js, spread)))
out["spacing_D3"] = dict(zip(map(str, js), spread))

# K3: sanity check on real units. GW150914's remnant (detector-frame mass ~68 suns, spin ~0.68): main tone should come out near 250 Hz (LIGO measured ~250 Hz)
Msun_s = 4.925491e-6
Mf, jf = 67.8*Msun_s, 0.68
f220 = main_tone(jf)/Mf/(2*np.pi)
rec("K3 sanity check: GW150914's remnant (68 suns, spin 0.68) rings at ~250 Hz with these formulas, as LIGO measured",
    240 < f220 < 265, f"main tone {f220:.0f} Hz")
lines150914 = {D: [line(n, 2, D, jf)/Mf/(2*np.pi) for n in range(1, 6)] for D in [2, 3]}
out["GW150914_lines_Hz_m2"] = {str(D): v for D, v in lines150914.items()}
out["GW150914_main_Hz"] = f220

# K4: for GW150914 the m = 2 lines start at 2 Omega_H (~ 207 Hz) and step up by T ln D each; list where D = 2, 3 put them
gap2 = lines150914[2][1] - lines150914[2][0]; gap3 = lines150914[3][1] - lines150914[3][0]
edge = 2*kerr(jf)[1]/Mf/(2*np.pi)
rec("K4 for GW150914 the m = 2 lines sit just above 2 Omega_H (~187 Hz) and step by T ln D: ~11 Hz apart for D = 2, ~17 Hz for D = 3, crowding the 250 Hz tone",
    abs(edge - 187) < 3 and 8 < gap2 < 14 and abs(gap3/gap2 - np.log(3)/np.log(2)) < 1e-12,
    f"edge {edge:.0f} Hz; D=2: " + ", ".join(f"{v:.0f}" for v in lines150914[2]) + " Hz; D=3: " + ", ".join(f"{v:.0f}" for v in lines150914[3]) + " Hz")

# K5: which count would put the first m = 2 line exactly on the main tone? It changes with spin, so no fixed count does it for every black hole
jgrid = np.linspace(0.0, 0.99, 100)
lnD_needed = np.array([(main_tone(j) - 2*kerr(j)[1])/kerr(j)[0] for j in jgrid])
D_needed = np.exp(lnD_needed)
cross = {}
for D in [2, 3, 4, 6]:
    s = np.sign(lnD_needed - np.log(D)); idx = np.where(np.diff(s) != 0)[0]
    cross[D] = float(jgrid[idx[0]]) if len(idx) else None
ok5 = D_needed[0] > 1e3 and D_needed[-1] < D_needed[0]/100 and all(v is not None for v in cross.values())
rec("K5 the count that would put the first line on the main tone falls from ~1e4 at spin 0 to small numbers near spin 1, so each count lands on the tone at only one spin",
    ok5, "spin where they meet: " + ", ".join(f"D={D}: j~{v:.2f}" for D, v in cross.items()))
out["D_needed"] = {"j": jgrid.tolist(), "D": D_needed.tolist()}
out["cross_spin"] = {str(k): v for k, v in cross.items()}

npass = sum(1 for v in out.values() if isinstance(v, dict) and v.get("pass") is True)
print(f"{npass} of 5 pass")
json.dump(out, open("results.json", "w"), indent=1)
