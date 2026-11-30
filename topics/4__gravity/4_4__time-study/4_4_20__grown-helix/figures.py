# Pictures for 4.4.20 (the grown helix and the log's write speed). numpy + matplotlib.
import math, random
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, GREEN, GREY, MAG = "#1f77b4", "#ff7f0e", "#2ca02c", "#888888", "#c2185b"

# ---------------------------------------------------------------- gh1: the helix on the law's cylinder
fig = plt.figure(figsize=(12, 5.6))
ax = fig.add_subplot(1, 2, 1, projection="3d")
th = np.linspace(0, 2*np.pi, 80); zz = np.linspace(-1.0, 4.2, 2)
TH, ZZ = np.meshgrid(th, zz)
ax.plot_surface(np.cos(TH), np.sin(TH), ZZ, color="#dddddd", alpha=0.25, linewidth=0)
omega, sigma = 2*np.pi/9, 0.13                       # one element: turn 40 degrees, climb 0.13 per step
n = np.arange(0, 28)
tt = np.linspace(0, 27, 600)
ax.plot(np.cos(omega*tt), np.sin(omega*tt), sigma*tt, color=BLUE, lw=2)
ax.scatter(np.cos(omega*n), np.sin(omega*n), sigma*n, color=BLUE, s=14)
ax.plot(np.cos(th), np.sin(th), -1.0, color=ORANGE, lw=2)
ax.scatter(np.cos(omega*n), np.sin(omega*n), -1.0, color=ORANGE, s=14)
ax.text(0, 0, 4.5, "far end: infinity", ha="center", fontsize=9)
ax.text(0.2, -1.2, -2.0, "snapshot: the circle\n(whole coils forgotten)", color=ORANGE, fontsize=9)
ax.text2D(-0.02, 0.55, "climb = ln|m|\n(up = away\nfrom the wall)", color=BLUE, fontsize=9, transform=ax.transAxes)
ax.set_zlim(-2.2, 4.6); ax.set_axis_off()
ax.set_title("A. One law element, repeated, in the polar view about the wall:\na helix of equal turn (arg m) per equal climb (ln|m|)", fontsize=10)
ax.view_init(elev=14, azim=-58)

ax2 = fig.add_subplot(1, 2, 2)
rr = np.exp(sigma*tt)
ax2.plot(rr*np.cos(omega*tt), rr*np.sin(omega*tt), color=BLUE, lw=2)
ax2.scatter(np.exp(sigma*n)*np.cos(omega*n), np.exp(sigma*n)*np.sin(omega*n), color=BLUE, s=12)
ax2.plot(0, 0, "o", color="k"); ax2.annotate("the wall, -1/k\n(the bottom of the axis,\ninfinitely many steps down)", (0, 0), (1.5, -6.5), fontsize=9,
                                           arrowprops=dict(arrowstyle="->", color="k"))
ax2.set_aspect("equal"); ax2.set_xlim(-9, 11); ax2.set_ylim(-11, 9)
ax2.set_title("B. The same steps in the plane: y = m x + b turns and scales\nabout the wall, so the helix seen from above is a spiral", fontsize=10)
ax2.set_xticks([]); ax2.set_yticks([])
fig.tight_layout(); fig.savefig("figures/gh1_helix_on_the_cylinder.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- gh2: turning has no room for an arrow; climbing has two
fig, axs = plt.subplots(1, 2, figsize=(12, 5.2))
ax = axs[0]
ax.plot(np.cos(th), np.sin(th), color=GREY)
q = 5
for j in range(q):
    a0, a1 = 2*np.pi*j/q, 2*np.pi*(j+1)/q
    if j < q-1:
        mid = (a0 + a1)/2
        ax.annotate("", (1.12*np.cos(a1-0.05), 1.12*np.sin(a1-0.05)), (1.12*np.cos(a0+0.05), 1.12*np.sin(a0+0.05)),
                    arrowprops=dict(arrowstyle="->", color=BLUE, lw=2, connectionstyle="arc3,rad=0.25"))
    ax.plot(np.cos(a0), np.sin(a0), "o", color="k")
ax.annotate("", (0.78*np.cos(-2*np.pi/q+0.05), 0.78*np.sin(-2*np.pi/q+0.05)), (0.78, 0.0),
            arrowprops=dict(arrowstyle="->", color=ORANGE, lw=2.4, connectionstyle="arc3,rad=-0.3"))
ax.text(0, 0.05, "4 forward fifths\n= 1 backward fifth\n(exactly, H3)", ha="center", fontsize=10)
ax.text(0, -1.42, "forward turns (blue) end where one backward turn (orange) ends", ha="center", fontsize=9)
ax.set_aspect("equal"); ax.set_axis_off()
ax.set_title("A. Turning: the circle closes, so forward and back\nare the same road. No arrow can live here.", fontsize=10)

ax = axs[1]
ax.axhspan(0, 2, color=BLUE, alpha=0.18); ax.axhspan(-2, 0, color=ORANGE, alpha=0.18)
ax.axhline(0, color=GREEN, lw=3)
ax.text(-3.0, 1.2, "S: steps that climb (|m| > 1)\nclosed under the law (H4)", color=BLUE, fontsize=10)
ax.text(-3.0, -1.5, "mirror: steps that fall (|m| < 1)", color=ORANGE, fontsize=10)
ax.text(0.15, 0.12, "pure turns |m| = 1: the only steps\nthat can be undone inside S", color=GREEN, fontsize=9)
ax.annotate("", (2.3, -1.6), (2.3, 1.6), arrowprops=dict(arrowstyle="<->", color="k", lw=1.6))
ax.text(2.42, -1.0, "undoing\nswaps them", fontsize=9)
xs = np.linspace(-np.pi, np.pi, 10)
ax.plot(xs, -0.35*xs, color=MAG, ls="--"); ax.text(-3.0, 0.75, "a rule that uses the angle: breaks (H3)", color=MAG, fontsize=9)
ax.set_xlim(-np.pi, np.pi); ax.set_ylim(-2, 2)
ax.set_xlabel("turn, arg m (wraps round: -pi and pi are the same place)"); ax.set_ylabel("climb, ln|m|")
ax.set_title("B. Climbing: room for an arrow, in exactly two ways.\nThe law keeps both; choosing one is the one extra bit.", fontsize=10)
fig.tight_layout(); fig.savefig("figures/gh2_where_an_arrow_can_live.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- gh3: the log that writes itself
P = 1000003; N = 161; T = 70
random.seed(7)
def run(r0, r1, steps, mass=0):
    rows = [r0[:], r1[:]]
    for _ in range(steps):
        a, b = rows[-2], rows[-1]
        nxt = []
        for i in range(N):
            v = b[(i-1) % N] * b[(i+1) % N] % P * pow(a[i], P-2, P) % P
            if mass: v = v * pow(b[i], P-1-mass, P) % P
            nxt.append(v)
        rows.append(nxt)
    return rows
def both_ways(mass):
    r0 = [random.randint(1, P-1) for _ in range(N)]; r1 = [random.randint(1, P-1) for _ in range(N)]
    base = run(r0, r1, 2*T, mass)                      # rows 0 .. 2T+1 of one log
    rp = base[T][:]; rp[N//2] = rp[N//2] * 2 % P       # the change goes in at row T
    fut = run(base[T-1], rp, T + 1, mass)              # rows T-1, T, ..., 2T+1, written on
    past = run(base[T+1], rp, T, mass)[::-1]           # rows 0, ..., T, T+1, read back by the same rule
    pert = past[:T+1] + fut[2:]
    img = np.zeros((len(base), N))
    for t in range(len(base)):
        for i in range(N):
            if base[t][i] != pert[t][i]:
                r = pert[t][i] * pow(base[t][i], P-2, P) % P
                img[t, i] = 1.0 if r == 2 else 0.25 + 0.75*((r * 2654435761) % 1000)/1000
    return img
fig, axs = plt.subplots(1, 2, figsize=(12, 5.6))
for ax, mass, ttl in ((axs[0], 0, "A. The law's write rule with its own undo. A change made\nnow (centre row) spreads one cell per tick, to the future\nand to the past: a light cone, with no arrow (H10, H11)"),
                      (axs[1], 1, "B. With a mass term the front still moves exactly one cell\nper tick, but the inside fills with mixed values: things\nnow also move slower than the write speed (H12)")):
    img = both_ways(mass)
    ax.imshow(img, origin="lower", cmap="magma" if mass else "Blues", aspect="auto", vmin=0, vmax=1, interpolation="nearest")
    ax.axhline(T, color=ORANGE, lw=0.8, ls=":")
    ax.set_xlabel("cell"); ax.set_ylabel("row of the log (tick)")
    ax.set_title(ttl, fontsize=9.5)
fig.tight_layout(); fig.savefig("figures/gh3_the_log_writes_itself.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- gh4: what the law fixes about c, and what it doesn't
fig, axs = plt.subplots(1, 2, figsize=(12, 4.8))
ax = axs[0]
v1 = np.linspace(-0.999, 0.999, 400)
for v2, col in ((0.0, GREY), (0.5, BLUE), (0.9, GREEN), (-0.7, ORANGE), (1.0, MAG)):
    ax.plot(v1, (v1 + v2)/(1 + v1*v2), color=col, lw=2.4 if v2 == 1.0 else 1.5, label=f"compose with v2 = {v2:g} c")
ax.axhline(1, color="k", lw=0.6, ls=":"); ax.axhline(-1, color="k", lw=0.6, ls=":")
ax.set_xlabel("v1 / c"); ax.set_ylabel("(v1 o v2) / c"); ax.legend(fontsize=8, loc="lower right")
ax.set_title("A. The s rung's law (0.4.4): nothing composes past c,\nand c composed with anything is c, for every observer (H9)", fontsize=10)
ax = axs[1]
steps = np.arange(0, 16)
v = [0.0]
for _ in steps[1:]: v.append((v[-1] + 0.5)/(1 + v[-1]*0.5))
ax.plot(steps, v, "o-", color=BLUE, label="speed after n steps of 0.5 c")
ax.plot(steps, np.tanh(steps*np.arctanh(0.5)), color=GREY, lw=0.8, ls="--", label="tanh(n x rapidity of 0.5 c)")
ax.axhline(1, color=MAG, lw=1.4); ax.text(9, 1.02, "c: the wall, infinitely many steps away", color=MAG, fontsize=9)
ax.set_ylim(0, 1.12); ax.set_xlabel("number of law steps"); ax.set_ylabel("speed / c"); ax.legend(fontsize=8, loc="lower right")
ax.set_title("B. c is a wall: steps add rapidity, never reach it.\nIts value is a unit choice (s rescales to its sign)", fontsize=10)
fig.tight_layout(); fig.savefig("figures/gh4_what_fixes_c.png", dpi=130); plt.close(fig)
print("figures written")
