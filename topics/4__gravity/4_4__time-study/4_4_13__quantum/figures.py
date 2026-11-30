"""DRAFT quantum figures. Colour key: green = known, blue = check, magenta = his chain/reading, orange = drift or open."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
G, B, O, M = "#2e7d32", "#1f5fbf", "#e07b00", "#c2185b"; out = __file__.replace("figures.py", "figures/")
res = json.load(open(__file__.replace("figures.py", "results.json")))
law = lambda a, b: a + b + a*b; E, T, N = 2.0, 3.0, 12

# qu1: the chain's steps in the complex plane
fig, axs = plt.subplots(1, 2, figsize=(10, 4.6))
a = 0j; pts = [1 + 0j]
for _ in range(N): a = law(a, -1j*E*T/N); pts.append(1 + a)
pts = np.array(pts); th = np.linspace(0, 2*np.pi, 300)
ax = axs[0]; ax.plot(np.cos(th), np.sin(th), color="grey", lw=0.8)
ax.plot(pts.real, pts.imag, "o-", color=O, ms=4, label=f"plain law, {N} steps: spirals out")
x = 0.0; q = [1 + 0j]; f = lambda x: (1 + 1j*x)/(1 - 1j*x)
for _ in range(N): x = (x - np.tan(E*T/N/2))/(1 + x*np.tan(E*T/N/2)); q.append(f(x))
q = np.array(q); ax.plot(q.real, q.imag, "s", color=B, ms=5, label="d = +1 setting: exactly on the circle")
ax.plot(*[[np.exp(-1j*E*T).real], [np.exp(-1j*E*T).imag]], "*", color=G, ms=14, label="e^{-iET}")
ax.set_aspect("equal"); ax.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.08), ncol=1); ax.set_title("A. Phase built step by step (Q1, Q2)", fontsize=9)
Ns = np.array([10, 100, 1000, 10000]); dr = np.array([res["drift"][str(n)] for n in Ns])
axs[1].loglog(Ns, dr, "o", color=O, label="numeric drift off the circle"); axs[1].loglog(Ns, E*E*T*T/(2*Ns), color=G, label="E²T²/(2N)")
axs[1].set_xlabel("number of steps N"); axs[1].set_ylabel("|probability − 1|"); axs[1].legend(fontsize=8)
axs[1].set_title("B. The plain law's drift shrinks as 1/N (Q1)", fontsize=9)
fig.suptitle("qu1. The same chain with i in its steps turns like a quantum phase. On the d = +1 setting it keeps probability exactly 1.", fontsize=9)
fig.savefig(out + "qu1_phase_chain.png", dpi=130, bbox_inches="tight"); plt.close(fig)

# qu2: i as the switch
tau = np.linspace(0, 3, 300)
fig, ax = plt.subplots(figsize=(7.5, 3.8))
ax.plot(tau, np.cos(E*tau), color=M, lw=2, label="step −iE·dt: turning (quantum phase, real part)")
ax.plot(tau, np.exp(-E*tau), color=G, lw=2, label="step −E·dτ: decay (imaginary time)")
ax.set_xlabel("time"); ax.legend(fontsize=8); ax.axhline(0, color="grey", lw=0.6)
ax.set_title("qu2. One chain, two kinds of step. Putting i in the step switches decay into turning (Q3, Wick rotation).\n"
             "Two steps of the turning chain are the bridges-study helix (Q4).", fontsize=9)
fig.savefig(out + "qu2_switch.png", dpi=130, bbox_inches="tight"); plt.close(fig)

# qu3: one rate pattern, two outputs
fig, axs = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw=dict(width_ratios=[1.1, 1]))
ax = axs[0]; ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(0, 6)
def box(xy, txt, col, w=3.2):
    ax.add_patch(plt.Rectangle(xy, w, 1.2, fc="w", ec=col, lw=2)); ax.text(xy[0] + w/2, xy[1] + 0.6, txt, ha="center", va="center", fontsize=8.5)
box((0.2, 2.4), "rate pattern\n(the four-leaf)", M); box((6.3, 4.2), "the wave's twist\nB = i·E (../4_4_5__twist)", B); box((6.3, 0.6), "quantum phase gap\nE·∫ΔN dt (Q5)", B)
ax.annotate("", (6.3, 4.8), (3.4, 3.2), arrowprops=dict(arrowstyle="->")); ax.text(4.0, 4.4, "chain closes up\n+ speed c", fontsize=8)
ax.annotate("", (6.3, 1.2), (3.4, 2.6), arrowprops=dict(arrowstyle="->")); ax.text(4.0, 1.0, "chain composes\nwith i steps", fontsize=8)
ax.set_title("A. One input, two outputs, both through the same i", fontsize=9)
axs[1].plot(res["t_gap"], np.array(res["gap_t"])*1e6, color=B, lw=2)
axs[1].set_xlabel("time (wave periods)"); axs[1].set_ylabel("phase gap (millionths of a radian)")
axs[1].set_title("B. Two quantum clocks a short way apart in a passing wave (Q5)", fontsize=9)
fig.suptitle("qu3. The bridge as tested: one rate pattern drives both the wave's twist and a quantum phase. Quantum in a gravity wave, not quantum gravity.", fontsize=9)
fig.savefig(out + "qu3_one_input.png", dpi=130, bbox_inches="tight"); plt.close(fig)
print("3 figures")
