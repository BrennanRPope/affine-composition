"""DRAFT. Does anything in the theory force the number of states per step, D? Not tuned to any value.
Structures tried: the -1/k point, k = 0 additivity, the d = +1 circle (and on a lattice), i in each step, the d-flip, Klein/torus topology.
Count coordinates: at k = 1, x = D - 1 composes counts (../4_4_14__states H1). numpy only."""
import json, math, numpy as np
out = {}
def rec(name, ok, info=""):
    out[name] = {"pass": bool(ok), "info": info}; print(("PASS " if ok else "FAIL ") + name + " " + info)
law = lambda a, b, k: a + b + k*a*b

# M1: the -1/k point absorbs everything; in count coordinates it is x = -1, i.e. D = 0. It gives no positive count.
ok1 = all(law(x, -1, 1) == -1 for x in range(0, 50))
rec("M1 the -1/k point swallows every input; in count terms it is D = 0, the end of information, so it fixes no positive count",
    ok1, "x o (-1) = -1 for every x; D = x + 1 = 0")

# M2: k = 0 additivity: entropy ln D adds for every D, so additivity is silent on D
ok2 = all(abs(math.log(1 + law(a - 1, b - 1, 1)) - math.log(a) - math.log(b)) < 1e-12 for a in range(2, 51) for b in range(2, 51))
rec("M2 entropy adds for every count from 2 to 50, so the k = 0 point allows all of them", ok2)

# M3: the d = +1 circle closes for any number of steps; only a lattice cuts it to a menu (2D and 3D both give 1, 2, 3, 4, 6)
closes = all(abs(((1 + 1j*math.tan(math.pi/N))/(1 - 1j*math.tan(math.pi/N)))**N - 1) < 1e-9 for N in range(2, 51))
lat2 = [N for N in range(1, 51) if abs(2*math.cos(2*math.pi/N) - round(2*math.cos(2*math.pi/N))) < 1e-12]
lat3 = [N for N in range(1, 51) if abs(1 + 2*math.cos(2*math.pi/N) - round(1 + 2*math.cos(2*math.pi/N))) < 1e-12]
rec("M3 the circle closes for every number of steps from 2 to 50; a lattice in 2D or 3D cuts it to the menu 1, 2, 3, 4, 6, never one number",
    closes and lat2 == lat3 == [1, 2, 3, 4, 6], f"menu {lat2}")

# M4: i in each step repeats after 4; the d-flip (i turns d into -d) repeats after 2. Two structures, two different answers.
order_i = next(n for n in range(1, 10) if abs(1j**n - 1) < 1e-12)
flip = lambda d: -d
order_flip = next(n for n in range(1, 10) if (lambda d: [d := flip(d) for _ in range(n)][-1])(1) == 1)
rec("M4 i in each step comes back after 4 steps, the d-flip after 2: two of the theory's own structures give two different counts",
    order_i == 4 and order_flip == 2, f"orbit of i: {order_i}; orbit of the d-flip: {order_flip}")

# M5: Klein/torus topology counts ground states only once a symmetry group Z_N is chosen: torus N^2, Klein bottle N*gcd(2, N)
# (|H1(M; Z_N)|, H1(torus) = Z^2, H1(Klein) = Z + Z_2). The count follows the chosen N, so topology alone doesn't fix it.
table = {N: (N*N, N*math.gcd(2, N)) for N in range(2, 7)}
rec("M5 on a torus or Klein bottle the number of ground states is N^2 or N*gcd(2, N) for a chosen group Z_N: it follows the choice, so topology alone fixes nothing",
    table[2] == (4, 4) and table[3] == (9, 3) and len(set(v[1] for v in table.values())) > 2,
    "N: (torus, Klein) " + ", ".join(f"{N}: {v}" for N, v in table.items()))
out["topology_table"] = {str(N): v for N, v in table.items()}

# M6: even the candidates that do give a number all fit the published LIGO-Virgo range (alpha 2.3 to 36.1), so the data can't choose either
cands = {"d-flip": 2, "lattice 3": 3, "i": 4, "lattice 6": 6}
alphas = {n: 4*math.log(D) for n, D in cands.items()}
rec("M6 the counts these structures could give (2, 3, 4, 6) map to area steps 2.8, 4.4, 5.5, 7.2, all inside today's LIGO-Virgo range",
    all(2.3 <= a <= 36.1 for a in alphas.values()), ", ".join(f"{n}: {a:.2f}" for n, a in alphas.items()))
out["candidates"] = {n: [D, alphas[n]] for n, D in cands.items()}
print(f"{sum(1 for v in out.values() if isinstance(v, dict) and v.get('pass') is True)} of 6 pass")
json.dump(out, open("results.json", "w"), indent=1)
