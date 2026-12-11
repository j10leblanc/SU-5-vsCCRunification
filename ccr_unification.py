"""
Gauge-coupling running: SU(5) hypercharge normalization (5/3) vs
Causal Capacity Relativity one-axis weight 2*gamma = 4/3 (CCR Thesis Draft 040, Ch. 12, eq. 12.12).

Method (follows Draft 040, sec. 12.5):
  * couplings matched at mu = m_t from the measured masses at two loops
    (Buttazzo et al., JHEP 12 (2013) 089, arXiv:1307.3536, fits at mu = M_t);
  * current inputs: m_t = 172.57 GeV, M_W = 80.3692 +/- 0.0133 GeV, alpha_s(M_Z) = 0.1180 +/- 0.0009;
  * two-loop gauge running with the top Yukawa, six flavours above m_t.
The thesis runs at three loops; the three-loop gauge terms move alpha_s(M_Z) by about +0.0002
(this script: 0.1191; thesis: 0.1193). Both panels use identical running; only the
hypercharge weight k differs:  alpha_1^-1 = alpha_Y^-1 / k.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MT, MW, AS = 172.57, 80.3692, 0.1180
D_MW, D_AS = 0.0133, 0.0009
K_CCR, K_SU5 = 4/3, 5/3


def match(mt=MT, mw=MW, a_s=AS):
    """MS-bar couplings at mu = M_t (Buttazzo et al. 2013, v2 fits). g1 is GUT-normalized."""
    gY = 0.35830 + 0.00011*(mt - 173.34) - 0.00020*(mw - 80.384)/0.014
    g2 = 0.64779 + 0.00004*(mt - 173.34) + 0.00011*(mw - 80.384)/0.014
    g3 = 1.1666 + 0.00314*(a_s - 0.1184)/0.0007 - 0.00046*(mt - 173.34)
    yt = 0.93690 + 0.00556*(mt - 173.34) - 0.00042*(a_s - 0.1184)/0.0007
    return np.array([np.sqrt(5/3)*gY, g2, g3, yt])


# two-loop SM coefficients (GUT normalization of g1; the physical g_Y running does not depend on k)
b = np.array([41/10, -19/6, -7.0])
B = np.array([[199/50, 27/10, 44/5],
              [9/10,   35/6,  12.0],
              [11/10,  9/2,  -26.0]])
c = np.array([17/10, 3/2, 2.0])
L16 = 1/(16*np.pi**2)


def rhs(t, y):
    g, yt = y[:3], y[3]
    g2 = g**2
    dg = L16*g**3*(b + L16*(B @ g2 - c*yt**2))
    dyt = L16*yt*(4.5*yt**2 - 8*g2[2] - 2.25*g2[1] - 0.85*g2[0])
    return [*dg, dyt]


def run(y0, mt=MT, mu_max=1e19, n=1500):
    t = np.linspace(np.log(mt), np.log(mu_max), n)
    s = solve_ivp(rhs, (t[0], t[-1]), y0, t_eval=t, rtol=1e-11, atol=1e-13)
    ainv = 4*np.pi/s.y[:3]**2
    return s.t/np.log(10), ainv[0]*5/3, ainv[1], ainv[2]   # log10(mu), alpha_Y^-1, alpha_2^-1, alpha_3^-1


def meet12(L, aY, a2, k):
    x = brentq(lambda z: np.interp(z, L, aY/k - a2), 10, 19)
    return x, np.interp(x, L, a2)


def gap3(a_s, k=K_CCR, mw=MW):
    L, aY, a2, a3 = run(match(mw=mw, a_s=a_s))
    x, v = meet12(L, aY, a2, k)
    return np.interp(x, L, a3) - v


def k_needed(a_s=AS, mw=MW):
    L, aY, a2, a3 = run(match(mw=mw, a_s=a_s))
    x = brentq(lambda z: np.interp(z, L, a2 - a3), 10, 19)
    return np.interp(x, L, aY)/np.interp(x, L, a2)


# ---------- numbers ----------
L, aY, a2, a3 = run(match())
res = {}
for name, k in [("SU5", K_SU5), ("CCR", K_CCR)]:
    x, v = meet12(L, aY, a2, k)
    res[name] = (k, x, v, np.interp(x, L, a3))
    print(f"{name}: k={k:.4f}  alpha1=alpha2 at {10**x:.2e} GeV, alpha^-1={v:.2f}, "
          f"alpha3^-1 - alpha2^-1 there = {res[name][3]-v:+.2f}")

as_pred = brentq(gap3, 0.10, 0.14)
as_hi = brentq(lambda a: gap3(a, mw=MW + D_MW), 0.10, 0.14)
as_lo = brentq(lambda a: gap3(a, mw=MW - D_MW), 0.10, 0.14)
as_err = abs(as_hi - as_lo)/2
sigma = (as_pred - AS)/np.hypot(D_AS, as_err)
print(f"CCR alpha_s(M_Z) = {as_pred:.4f} +/- {as_err:.4f} (from M_W); "
      f"measured {AS} +/- {D_AS}; difference {sigma:.2f} combined sigma")

kn = k_needed()
kn_as = abs(k_needed(AS + D_AS) - k_needed(AS - D_AS))/2
kn_mw = abs(k_needed(mw=MW + D_MW) - k_needed(mw=MW - D_MW))/2
kn_err = np.hypot(kn_as, kn_mw)
print(f"weight needed for a three-way meeting: {kn:.4f} +/- {kn_err:.4f}  (2*gamma = 1.3333, "
      f"{abs(kn/K_CCR-1)*100:.1f}% off)")

# ---------- plot ----------
C1, C2, C3 = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                     "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "text.color": INK})

fig, axes = plt.subplots(1, 2, figsize=(13, 5.8), sharey=True, dpi=150)
fig.patch.set_facecolor("white")
panels = [("SU5", "Standard Model, SU(5) hypercharge weight 5/3"),
          ("CCR", "Causal Capacity Relativity, one-axis weight 2γ = 4/3")]
for ax, (key, title) in zip(axes, panels):
    k, x, v, a3x = res[key]
    ax.set_facecolor("white")
    ax.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    l1, = ax.plot(L, aY/k, color=C1, lw=2.2)
    l2, = ax.plot(L, a2, color=C2, lw=2.2)
    l3, = ax.plot(L, a3, color=C3, lw=2.2)
    ax.set_xlim(2, 19)
    ax.set_ylim(0, 80)
    ax.set_xlabel("log₁₀( energy / GeV )")
    ax.set_title(title, fontsize=12, loc="left", pad=10, color=INK)
    if key == "SU5":
        ax.annotate(f"no common point:\nα₁ = α₂ at 10^{x:.1f} GeV,\nα₃⁻¹ misses by {abs(a3x - v):.1f} there",
                    xy=(x, v), xytext=(12.3, 12), fontsize=10, color=INK2,
                    arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    else:
        ax.plot([x], [v], "o", ms=9, mfc="white", mec=INK, mew=1.6, zorder=5)
        ax.annotate(f"all three meet at {10**x/1e16:.1f}×10¹⁶ GeV, α⁻¹ ≈ {v:.1f}\n"
                    f"⇒ αₛ(M_Z) = {as_pred:.4f} ± {as_err:.4f}\n"
                    f"measured 0.1180 ± 0.0009  ({sigma:.1f}σ)",
                    xy=(x, v), xytext=(8.6, 9), fontsize=10, color=INK,
                    arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
axes[0].set_ylabel("inverse coupling  α⁻¹")
fig.legend(handles=[l1, l2, l3],
           labels=["α₁⁻¹  hypercharge (one-axis)", "α₂⁻¹  weak (two-axis)", "α₃⁻¹  strong (three-axis)"],
           loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.01))
fig.suptitle("Gauge-coupling unification: identical Standard Model running, different hypercharge weight",
             x=0.06, ha="left", fontsize=13.5, fontweight="bold")
fig.text(0.06, 0.915, "Couplings matched at m_t = 172.57 GeV (Buttazzo et al. 2013), M_W = 80.3692 GeV, "
         "αₛ = 0.1180; two-loop running with top Yukawa. No heavy states in either panel.",
         fontsize=9.5, color=INK2)
fig.tight_layout(rect=(0, 0.06, 1, 0.9))
fig.savefig("ccr_vs_sm_unification.png", facecolor="white", bbox_inches="tight")
fig.savefig("ccr_vs_sm_unification.svg", facecolor="white", bbox_inches="tight")
print("saved ccr_vs_sm_unification.png / .svg")
