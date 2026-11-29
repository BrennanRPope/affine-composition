"""DRAFT: the one equation set in mathematical type, with A described (Nov 28, 2026)."""
import matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
matplotlib.rcParams["mathtext.fontset"] = "cm"
fig = plt.figure(figsize=(11, 7.2)); fig.patch.set_facecolor("white")
T = lambda y, s, fs, **kw: fig.text(0.5, y, s, ha="center", va="center", fontsize=fs, **kw)
T(0.90, r"$1 + k\,A \;=\; \exp\!\left(-\,\frac{k\,E\,t}{\hbar}\right), \qquad k = e^{i\theta}$", 30)
T(0.77, "What A is", 15, weight="bold", color="#1565c0")
T(0.69, r"$A$ is the running total of everything that has happened up to time $t$, combined by the law:", 15)
T(0.60, r"$A = a_1 \;{\circ_k}\; a_2 \;{\circ_k}\; \cdots \;{\circ_k}\; a_n, \qquad a \;{\circ_k}\; b = a + b + k\,a\,b, \qquad A = 0$ at the start", 19)
T(0.51, r"Each tick of time $\Delta t$ adds one step $a = \frac{1}{k}\left(e^{-k E \Delta t/\hbar} - 1\right)$, so $n$ ticks make $t = n\,\Delta t$.", 15)
T(0.43, r"The law adds steps in $A$; on the left, $1 + kA$ (the lift) just multiplies: $(1+ka)(1+kb) = 1 + k\,(a \,{\circ_k}\, b)$.", 15)
T(0.32, "Where the jobs come from", 15, weight="bold", color="#c2185b")
T(0.24, r"$1 + k\,A = 0 \;\Longleftrightarrow\; A = -\frac{1}{k}$:  the one value an exponential never takes.", 17)
T(0.15, r"At $\theta = 90^\circ$ ($k = i$), $|A + 1/k| = 1/|k|$ for all $t$: $A$ winds round $-1/k$ (the time helix).", 15)
T(0.03, "DRAFT", 11, color="#888")
fig.savefig("figures/eq1_one_equation.png", dpi=150)

# checks behind the description of A (asserted before the page uses them)
import numpy as np
k = 1j
rng = np.random.default_rng(4)
for _ in range(200):
    d = rng.uniform(0, np.pi); eta = rng.uniform(0, 1)
    S = eta*np.exp(2j*d)                      # one partial wave: S = eta e^{2 i delta}, |S| <= 1
    T = (S - 1)/k                             # S = 1 + i T = 1 + k A, so A = T
    assert abs(abs(T + 1/k) - abs(S)) < 1e-12 # distance from -1/k is |S|: on the circle (radius 1/|k|) iff eta = 1, inside otherwise
assert abs((0 - 1)/k - (-1/k)) < 1e-15        # total absorption (S = 0) puts A exactly at -1/k
a, b = 0.3 - 0.2j, -0.1 + 0.4j
assert abs((1 + k*a)*(1 + k*b) - (1 + k*(a + b + k*a*b))) < 1e-15   # lifts multiply = A's combine by the law
print("A checks: S = 1 + iT gives A = T; elastic on the circle round -1/k, absorbing inside, total absorption at -1/k")
