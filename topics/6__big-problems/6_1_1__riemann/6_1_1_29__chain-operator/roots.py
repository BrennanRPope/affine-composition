"""Find zeros of det(1 - L_s) near rho_n/2 and compare with zeta's zeros (n = 1..10)."""
import json, mpmath as mp
from mayer import matrix
mp.mp.dps = 40
def D(s, N): return mp.det(mp.eye(N) - matrix(s, N))
out = []
for n in range(1, 11):
    rho = mp.zetazero(n); target = rho / 2
    row = {"n": n, "gamma": float(mp.im(rho))}
    for N in ((40, 52) if n in (1, 5, 10) else (40,)):
        r = mp.findroot(lambda s: D(s, N), target + mp.mpc(0.01, 0.01), tol=1e-25)
        row[f"N{N}_re"] = float(mp.re(r)); row[f"N{N}_err"] = float(abs(r - target))
    print(row, flush=True); out.append(row)
json.dump(out, open("roots.json", "w"), indent=1)
