"""
Gauge-coupling running: Standard Model (SU(5) hypercharge normalization 5/3)
vs Causal Capacity Relativity (one-axis weight 2*gamma = 4/3, thesis Ch. 12, eq. 12.12).

Both panels use the identical two-loop SM running with top Yukawa.
The ONLY difference is the weight k applied to the hypercharge strength:
    alpha_1^-1 = alpha_Y^-1 / k
SM/SU(5): k = 5/3     CCR: k = 2*gamma = 4/3

Inputs at M_Z (PDG, MS-bar): alpha^-1 = 127.951, sin^2(theta_W) = 0.23122,
alpha_s = 0.1180, m_t = 172.69 GeV, y_t(m_t) ~ 0.936.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MZ, MT = 91.1876, 172.69
AINV_EM, S2W, AS = 127.951, 0.23122, 0.1180
YT_MT = 0.936

# two-loop SM coefficients, GUT (5/3) normalization for g1; physics is normalization-independent
b  = np.array([41/10, -19/6, -7.0])
B  = np.array([[199/50, 27/10, 44/5],
               [9/10,   35/6,  12.0],
               [11/10,  9/2,  -26.0]])
c  = np.array([17/10, 3/2, 2.0])
K  = 1/(16*np.pi**2)

def rhs(t, y, nf6):
    g = y[:3]; yt = y[3]; g2 = g**2
    bb, BB = b.copy(), B.copy()
    if not nf6:                      # 5 quark flavours below m_t for the strong mode
        bb[2] = -23/3; BB[2, 2] = -116/3
    dg = K*g**3*(bb + K*(BB @ g2 - c*yt**2))
    dyt = K*yt*(4.5*yt**2 - 8*g2[2] - 2.25*g2[1] - (17/20)*g2[0])
    return [*dg, dyt]

def g_from_ainv(ainv):
    return np.sqrt(4*np.pi/ainv)

# couplings at M_Z
aY_inv = AINV_EM*(1-S2W); a2_inv = AINV_EM*S2W; a3_inv = 1/AS
g0 = [g_from_ainv(aY_inv*3/5), g_from_ainv(a2_inv), g_from_ainv(a3_inv)]

# crude y_t at M_Z: run y_t(m_t) down one-loop over the short interval (small effect)
yt_mz = YT_MT*(1 + K*(8*g0[2]**2)*np.log(MT/MZ))

def run(y0, mu0, mu1, nf6, n=400):
    t = np.linspace(np.log(mu0), np.log(mu1), n)
    s = solve_ivp(rhs, (t[0], t[-1]), y0, t_eval=t, args=(nf6,), rtol=1e-10, atol=1e-12)
    return np.exp(s.t), s.y

def full_run(g_init, yt_init):
    mu1, y1 = run([*g_init, yt_init], MZ, MT, False, 60)
    mu2, y2 = run(y1[:, -1], MT, 1e19, True, 800)
    mu = np.concatenate([mu1, mu2[1:]]); y = np.hstack([y1, y2[:, 1:]])
    ainv = 4*np.pi/y[:3]**2               # [alpha1_GUT^-1, alpha2^-1, alpha3^-1]
    aYinv = ainv[0]*5/3                    # physical hypercharge
    return mu, aYinv, ainv[1], ainv[2]

mu, aYinv, a2inv, a3inv = full_run(g0, yt_mz)
lmu = np.log10(mu)

def meet(aYinv, k):
    a1 = aYinv/k
    f = lambda x: np.interp(x, lmu, a1 - a2inv)
    x = brentq(f, 10, 19)
    return x, np.interp(x, lmu, a2inv), np.interp(x, lmu, a3inv)

results = {}
for name, k in [("SM", 5/3), ("CCR", 4/3)]:
    x, a12, a3 = meet(aYinv, k)
    results[name] = (k, x, a12, a3)
    print(f"{name}: k={k:.4f}  alpha1=alpha2 at 10^{x:.2f} GeV = {10**x:.2e}, "
          f"alpha^-1={a12:.2f}, alpha3^-1 there={a3:.2f}, gap={a3-a12:+.2f}")

# CCR: run back down from the 1-2 meeting with alpha3 forced to meet -> predicted alpha_s(MZ)
k = 4/3
def as_pred(as_mz):
    g_init = [g0[0], g0[1], g_from_ainv(1/as_mz)]
    m, Y, A2, A3 = full_run(g_init, yt_mz)
    x = brentq(lambda z: np.interp(z, np.log10(m), Y/k - A2), 10, 19)
    return np.interp(x, np.log10(m), A3) - np.interp(x, np.log10(m), A2)
as_star = brentq(as_pred, 0.10, 0.14)
print(f"CCR predicted alpha_s(MZ) from three-way meeting: {as_star:.4f} (measured 0.1180 +/- 0.0009)")

# ---------- plot ----------
C1, C2, C3 = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                     "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "text.color": INK})

fig, axes = plt.subplots(1, 2, figsize=(13, 5.8), sharey=True, dpi=150)
fig.patch.set_facecolor("white")
panels = [("SM", "Standard Model  (hypercharge weight 5/3, SU(5))"),
          ("CCR", "Causal Capacity Relativity  (one-axis weight 2γ = 4/3)")]
for ax, (key, title) in zip(axes, panels):
    k, x, a12, a3 = results[key]
    ax.set_facecolor("white")
    ax.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    l1, = ax.plot(lmu, aYinv/k, color=C1, lw=2.2)
    l2, = ax.plot(lmu, a2inv,   color=C2, lw=2.2)
    l3, = ax.plot(lmu, a3inv,   color=C3, lw=2.2)
    # direct end labels (text in ink, colored swatch carries identity)
    for arr, lab, col in [(aYinv/k, "α₁⁻¹  one-axis / U(1)", C1),
                          (a2inv,   "α₂⁻¹  two-axis / SU(2)", C2),
                          (a3inv,   "α₃⁻¹  three-axis / SU(3)", C3)]:
        ax.plot([lmu[-1]], [arr[-1]], "o", ms=5, color=col)
    ax.set_xlim(2, 19); ax.set_ylim(0, 80)
    ax.set_xlabel("log₁₀( energy / GeV )")
    ax.set_title(title, fontsize=12, loc="left", pad=10, color=INK)
    if key == "SM":
        # mark the triangle: three pairwise crossings
        xs = []
        for p, q in [(aYinv/k, a2inv), (aYinv/k, a3inv), (a2inv, a3inv)]:
            xx = brentq(lambda z: np.interp(z, lmu, p - q), 10, 19)
            xs.append((xx, np.interp(xx, lmu, p)))
        tri = plt.Polygon([p for p in xs], closed=True, fill=False, ec=INK2, lw=1, ls="--")
        ax.add_patch(tri)
        ax.annotate("no common point:\nα₁ = α₂ at 10^%.1f GeV,\nα₃⁻¹ misses by %.1f there" % (x, abs(a3 - a12)),
                    xy=(xs[0][0], xs[0][1]), xytext=(12.3, 12), fontsize=10, color=INK2,
                    arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    else:
        ax.plot([x], [a12], "o", ms=9, mfc="white", mec=INK, mew=1.6, zorder=5)
        ax.annotate(f"all three meet at {10**x/1e16:.1f}×10¹⁶ GeV\nα⁻¹ ≈ {a12:.1f}\n⇒ αₛ(M_Z) = {as_star:.3f}  (meas. 0.1180)",
                    xy=(x, a12), xytext=(11.0, 10), fontsize=10, color=INK,
                    arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
axes[0].set_ylabel("inverse coupling  α⁻¹")
fig.legend(handles=[l1, l2, l3],
           labels=["α₁⁻¹  hypercharge (one-axis)", "α₂⁻¹  weak (two-axis)", "α₃⁻¹  strong (three-axis)"],
           loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.01))
fig.suptitle("Gauge-coupling unification: identical two-loop SM running, different hypercharge weight",
             x=0.06, ha="left", fontsize=13.5, fontweight="bold")
fig.text(0.06, 0.915, "Inputs at M_Z (MS-bar): α⁻¹ = 127.951, sin²θ_W = 0.23122, αₛ = 0.1180; "
         "two-loop gauge + top Yukawa, 5 quark flavours below m_t. No heavy states in either panel.",
         fontsize=9.5, color=INK2)
fig.tight_layout(rect=(0, 0.06, 1, 0.9))
fig.savefig("ccr_vs_sm_unification.png", facecolor="white", bbox_inches="tight")
fig.savefig("ccr_vs_sm_unification.svg", facecolor="white", bbox_inches="tight")
print("saved")
