"""DRAFT: pictures for EXPLAINER.md, one panel per step (Nov 28, 2026). Asserts each fact before drawing."""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
matplotlib.rcParams["mathtext.fontset"] = "cm"
k = 1j; law = lambda a, b, kk=1j: a + b + kk*a*b
circ = np.exp(1j*np.linspace(0, 2*np.pi, 300))

# facts used on the page
phi = 0.9                                   # phase turned so far, E t / hbar
S = np.exp(-1j*phi); A = (S - 1)/k
assert abs(abs(S) - 1) < 1e-15 and abs(abs(A + 1/k) - 1) < 1e-15          # S on the unit circle; A on the circle round -1/k
a = (np.exp(-1j*0.5) - 1)/k; b = (np.exp(-1j*0.7) - 1)/k
assert abs((1 + k*a)*(1 + k*b) - (1 + k*law(a, b))) < 1e-15               # lifts multiply = A's combine by the law
assert abs(law(a, b) - (np.exp(-1j*1.2) - 1)/k) < 1e-15                    # combining steps adds their phases
assert abs((0 - 1)/k + 1/k) < 1e-15                                       # S = 0 puts A at -1/k

fig, ax = plt.subplots(1, 4, figsize=(19, 5.3))
def frame(x, lim=1.45):
    x.set_aspect("equal"); x.set_xlim(-lim, lim); x.set_ylim(-lim, lim)
    x.axhline(0, color="#ccc", lw=0.8); x.axvline(0, color="#ccc", lw=0.8)

# 1. the known start: S = 1 + iT on the unit circle
x = ax[0]; frame(x)
x.plot(circ.real, circ.imag, color="#bbb")
x.annotate("", (S.real, S.imag), (0, 0), arrowprops=dict(arrowstyle="->", color="#2e7d32", lw=2.5))
x.annotate("", (S.real, S.imag), (1, 0), arrowprops=dict(arrowstyle="->", color="#c2185b", lw=2.5))
x.plot(1, 0, "ko"); x.text(1.05, 0.08, r"$1$: nothing happened", fontsize=10)
x.text(S.real - 0.05, S.imag - 0.22, r"$S = e^{-iEt/\hbar}$", fontsize=12, color="#2e7d32")
x.text(0.95, -0.42, r"$iT$: what happened", fontsize=11, color="#c2185b")
x.set_title("Step 1 · Known: $S = 1 + iT$\nthe phase of a mass at rest, $E = mc^2$", fontsize=11)

# 2. call the 'what happened' part A, and the i a dial k
x = ax[1]; frame(x, 2.3)
x.plot((circ*1 + 1j).real, (circ + 1j).imag, color="#bbb")
x.plot(A.real, A.imag, "o", color="#c2185b", ms=9); x.text(A.real + 0.1, A.imag - 0.25, r"$A = (S-1)/k$", fontsize=12, color="#c2185b")
x.plot(0, 0, "ko"); x.text(0.08, -0.25, r"start: $A = 0$", fontsize=10)
x.plot(0, 1, "*", color="#ef6c00", ms=16); x.text(0.1, 1.12, r"$-1/k$  (here $k = i$)", fontsize=11, color="#ef6c00")
x.plot([0, A.real], [1, A.imag], color="#ef6c00", ls="--"); x.text(-0.95, 0.85, r"radius $1/|k|$", fontsize=9, color="#ef6c00")
x.set_title("Step 2 · Write $S = 1 + kA$\n$A$ is the running total of what happened", fontsize=11)

# 3. two steps: lifts multiply, so A's combine by the law
x = ax[2]; frame(x)
x.plot(circ.real, circ.imag, color="#bbb")
for val, lab, col in [(1 + k*a, r"$1+ka$", "#1565c0"), (1 + k*b, r"$1+kb$", "#6a1b9a"), ((1 + k*a)*(1 + k*b), r"$(1+ka)(1+kb)$", "#c2185b")]:
    x.annotate("", (val.real, val.imag), (0, 0), arrowprops=dict(arrowstyle="->", color=col, lw=2.2))
    x.text(val.real*1.08 + 0.05, val.imag*1.12, lab, fontsize=10, color=col)
x.text(-1.4, 1.2, r"$(1+ka)(1+kb) = 1 + k\,(a \;{\circ_k}\; b)$", fontsize=11, color="#c2185b")
x.text(-1.4, -1.35, r"$a \;{\circ_k}\; b = a + b + k\,ab$  : the law", fontsize=11)
x.set_title("Step 3 · One step after another\nlifts multiply; inside $A$ that is the law", fontsize=11)

# 4. the dial k and the point -1/k
x = ax[3]; frame(x, 1.3)
phis = np.linspace(0, 3*2*np.pi, 400)
for th, col, lab in [(np.pi/2, "#c2185b", r"$\theta = 90^\circ$: real time, circles"),
                     (np.pi/3, "#7b1fa2", r"$\theta = 60^\circ$: spirals in"),
                     (np.pi/12, "#1565c0", r"$\theta = 15^\circ$: imaginary time, falls in")]:
    kk = np.exp(1j*th); L = np.exp(-kk*phis)
    assert np.all(np.abs(L) > 0)                                           # the lift never reaches 0 ...
    x.plot(L.real, L.imag, lw=1.6, color=col, label=lab)
x.plot(0, 0, "*", color="#ef6c00", ms=18); x.text(-0.9, 0.3, r"$1 + kA = 0$, i.e. $A = -1/k$", fontsize=10, color="#ef6c00")
x.plot(1, 0, "ko")
x.legend(fontsize=8.5, loc="lower left")
x.set_title(r"Step 4 · Turn the dial $k = e^{i\theta}$" + "\n" + r"$-1/k$ is the one value exp never takes", fontsize=11)
fig.suptitle(r"DRAFT · Building $1 + kA = \exp(-kEt/\hbar)$ from what physicists already know", fontsize=13)
fig.tight_layout(); fig.savefig("figures/ex1_explainer_steps.png", dpi=130)
print("explainer asserts pass")
