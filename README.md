# Gauge-coupling unification in Causal Capacity Relativity

![SM vs CCR coupling running](ccr_vs_sm_unification.png)

Both panels use **identical** Standard Model running. The only difference is the weight given to the hypercharge (one-axis) strength: **5/3** from the SU(5) embedding (left), **2γ = 4/3** from CCR (right). With 4/3, the three strengths meet at one point with no new particles. Reproduce the figure and every number below with `python3 ccr_unification.py`.

Section references are to *CCR Thesis Draft 039*.

---

## 0. Terms

| Term | Meaning |
|---|---|
| **α₁, α₂, α₃** | Strengths of the one-axis (hypercharge, U(1)), two-axis (weak, SU(2)), and three-axis (strong, SU(3)) modes. αᵢ = gᵢ²/4π. |
| **α⁻¹ (inverse coupling)** | 1/α. Under running it moves along a straight line in ln E at one loop, so unification plots use it. |
| **Running** | How a strength changes with the energy E at which it is resolved. |
| **M_Z** | Z-boson mass, 91.1876 GeV. The reference scale for the measured inputs. |
| **MS-bar** | The standard scheme for defining couplings at a scale. Every input below is in MS-bar. |
| **Normalization weight k** | Abelian modes have no commutator to fix the size of their generator, so α₁ = k·α_Y has an undetermined k. SU(5) sets k = 5/3. CCR sets k = 2γ = 4/3. |
| **γ** | The holographic factor: the weight with which latent capacity appears in the visible four. |
| **Screening / anti-screening** | A mode screens when its strength rises with E, and anti-screens when its strength falls with E. |

---

## 1. Inputs from the counting

**Three modes** (Ch. 4). The six latent degrees of freedom split 3 + 2 + 1 into three-axis, two-axis, and one-axis modes. There is no fourth block and no larger simple group.

**Holographic factor** (Ch. 5, eq. 5.1):

```math
\gamma = \frac{D_P}{D_\phi} = \frac{4}{6} = \frac{2}{3}
```

**One-axis weight** (§12.5, eq. 12.12). The one-axis mode writes a phase winding with two answers, −1 and +1, and each answer carries weight γ:

```math
k_{\text{CCR}} = 2\gamma = \frac{4}{3}, \qquad \alpha_1 \equiv 2\gamma\,\alpha_Y
```

The two-axis and three-axis modes are non-abelian. Their commutators fix their normalization, so no weight applies to them. The weight is a normalization, so it holds at every energy and does not change the measured angle at M_Z.

---

## 2. The running law

Each active carrier shifts a mode's inverse strength in proportion to ln E (§12.5, eqs. 12.8 and 12.10):

```math
\alpha_i^{-1}(E) = \alpha_i^{-1}(M_Z) + \frac{a_i}{2\pi}\,\ln\frac{E}{M_Z}
```

With this sign convention, a_i > 0 anti-screens and a_i < 0 screens.

### 2.1 Weight of one carrier (eq. 12.7)

A carrier's levels about a field line sit at the centres of their intervals, n + ½. At second order, the discrete tower differs from the continuum by σ² − ⟨δ²⟩. The unforced offset δ is spread evenly across the interval at the entropy maximum, so ⟨δ²⟩ = 1/12. That gives:

```math
w = (-1)^n\left[\left(\frac{2J_n}{\hbar}\right)^2 - \frac{1}{3}\right]
```

| Carrier | J | Exclusive units n | w |
|---|---|---|---|
| Link carried at c (projector keeps only J = ±ℏ) | ℏ | even | 4 − 1/3 = **11/3** |
| Exclusive unit (fermion) | ℏ/2 | odd | −(1 − 1/3) = **−2/3** |
| J = 0 state (scalar, massive-boson zero) | 0 | even | **−1/3** |

If the projector also kept J = 0 for links, a link would enter with 7/2 in place of 11/3.

### 2.2 Coefficients

A mode's coefficient is the sum of w over its active carriers, each multiplied by its coupling to that mode.

**Three-axis** (eq. 12.10). Links compose through any of 3 sectors, and each quark flavour enters once at −2/3:

```math
a_3 = 3\cdot\frac{11}{3} - \frac{2}{3}n_f = 11 - \frac{2}{3}n_f
\quad\Rightarrow\quad a_3 = \tfrac{23}{3}\ (n_f = 5),\quad a_3 = 7\ (n_f = 6)
```

**Two-axis** (§12.5). The two-axis links contribute 22/3. Three generations contribute −4: each generation has 4 doublets (3 colours of quark plus 1 lepton) at (½)(2/3), which is 4/3 per generation. The four J = 0 states (the three zeros of W± and Z, plus the scalar) form a two-axis pair of weight ½ at −1/3:

```math
a_2 = \frac{22}{3} - 4 - \frac{1}{6} = \frac{19}{6}
```

**One-axis, unweighted.** The coefficient is derived two ways below, and they agree.

The carriers are the same as for the two-axis mode, with the same weights from eq. 12.7:

- **Links contribute nothing.** The one-axis mode is abelian: a link has no commutator, so it does not carry the charge it couples to. For the same reason the photon does not couple to itself (§12.5).
- **Charged units** enter at w = −2/3, each weighted by the square of its one-axis label, (Y/2)².
- **The four J = 0 states** enter at w = −1/3, as a pair of weight ½. Each has (Y/2)² = 1/4.

The routes differ only in how they obtain the per-generation sum Σ(Y/2)².

#### Route A — CCR's own terms

Charge is a two-axis label plus a one-axis weight (Ch. 16):

```math
Q = T_3 + \frac{Y}{2} \quad\Rightarrow\quad \left(\frac{Y}{2}\right)^2 = Q^2 - 2\,T_3\,\frac{Y}{2} - T_3^2
```

Sum each term over the states of one generation. Every state counts as a unit and as its inverse, and every colour counts once.

1. **Σ Q².** This is the electromagnetic charge sum already counted in eq. 12.9: Σ N_c Q² = 8/3 per generation. The units and their inverses split the charge into two chiral halves, so the sum over states is 2 · 8/3 = 16/3.
2. **Cross term.** T₃ comes in ± pairs inside each two-axis doublet, and both members of a pair carry the same Y/2. States outside a doublet have T₃ = 0. So Σ T₃ (Y/2) = 0 per generation.
3. **Σ T₃².** This is the two-axis count. Each generation has 4 doublets (3 colours of quark plus 1 lepton). Each doublet has 2 states with T₃² = 1/4. So Σ T₃² = 4 · 2 · 1/4 = 2.

That gives:

```math
\sum\left(\frac{Y}{2}\right)^2 = \frac{16}{3} - 0 - 2 = \frac{10}{3}
```

So the one-axis charge sum is not a new input. It is the electromagnetic count (8/3) minus the two-axis count (2), as the identity Q = T₃ + Y/2 requires. A state with Q = T₃ = 0 (a neutral unit outside any doublet) has Y = 0 and adds nothing, so including or omitting it leaves the result unchanged.

#### Route B — standard charge sum

The same number comes directly from the hypercharge assignments of the effective theory, summed over Weyl states:

```math
\sum \left(\frac{Y}{2}\right)^2 = \underbrace{6\cdot\tfrac{1}{36}}_{Q_L} + \underbrace{3\cdot\tfrac{4}{9}}_{u_R} + \underbrace{3\cdot\tfrac{1}{9}}_{d_R} + \underbrace{2\cdot\tfrac{1}{4}}_{L} + \underbrace{1}_{e_R} = \frac{10}{3}
```

#### Assembling the coefficient

Both routes give 10/3 per generation. With three generations and the four J = 0 states:

```math
a_Y = -\Big[\,\underbrace{3\cdot\frac{2}{3}\cdot\frac{10}{3}}_{\text{charged units}} \;+\; \underbrace{4\cdot\frac{1}{2}\cdot\frac{1}{3}\cdot\frac{1}{4}}_{J=0\ \text{states}}\Big] \;+\; \underbrace{0}_{\text{links}} \;=\; -\Big[\frac{20}{3} + \frac{1}{6}\Big] = -\frac{41}{6}
```

Compare the two-axis coefficient 19/6 = 22/3 − 4 − 1/6. Its fermion term (−4) and J = 0 term (−1/6) come from the same carriers at the same weights. The one-axis mode lacks the 22/3 link term, so it screens where the two-axis mode anti-screens.

**One-axis, weighted.** Because α₁⁻¹ = α_Y⁻¹ / k:

```math
a_1 = \frac{a_Y}{k}: \qquad a_1^{\text{CCR}} = -\frac{41}{8}, \qquad a_1^{\text{SU(5)}} = -\frac{41}{10}
```

**What is taken from the effective theory:** the loop measure 1/(2π), the normalization in which αₛ is quoted, and the two-loop terms (§5).

---

## 3. Measured inputs at M_Z

| Quantity | Value |
|---|---|
| α⁻¹(M_Z), MS-bar | 127.951 |
| sin²θ_W(M_Z), MS-bar | 0.23122 |
| αₛ(M_Z) | 0.1180 ± 0.0009 |
| m_t | 172.69 GeV |

The electroweak inputs convert to mode strengths through e = g sin θ_W = g′ cos θ_W (eq. 12.6):

```math
\alpha_Y^{-1} = \alpha^{-1}\cos^2\theta_W = 98.366, \qquad
\alpha_2^{-1} = \alpha^{-1}\sin^2\theta_W = 29.585, \qquad
\alpha_3^{-1} = 8.475
```

```math
\alpha_1^{-1}(M_Z) = \frac{\alpha_Y^{-1}}{k}: \qquad 73.775\ \ (\text{CCR}), \qquad 59.020\ \ (\text{SU(5)})
```

---

## 4. Meeting point, one loop (closed form)

Set α₁⁻¹ = α₂⁻¹ and solve for the log-distance u = ln(E\*/M_Z)/2π:

```math
u = \frac{\alpha_1^{-1}(M_Z) - \alpha_2^{-1}(M_Z)}{a_2 - a_1}, \qquad
E^* = M_Z\,e^{2\pi u}, \qquad
\alpha_*^{-1} = \alpha_2^{-1}(M_Z) + a_2\,u
```

Requiring α₃ to pass through the same point gives a prediction of αₛ with E\* eliminated:

```math
\alpha_3^{-1}(M_Z) = \alpha_2^{-1}(M_Z) + (a_2 - a_3)\,\frac{\alpha_1^{-1}(M_Z) - \alpha_2^{-1}(M_Z)}{a_2 - a_1}
```

| | a₂ − a₁ | E\* | α\*⁻¹ | αₛ(M_Z), one loop |
|---|---|---|---|---|
| CCR, k = 4/3 | 199/24 | 3.2 × 10¹⁶ GeV | 46.5 | 0.110 |
| SU(5), k = 5/3 | 109/15 | 1.0 × 10¹³ GeV | 42.4 | 0.071 |

At one loop, CCR comes within 0.008 of the measured αₛ. The SU(5) normalization misses by 0.047. The two-loop terms close most of CCR's remaining distance.

---

## 5. Meeting point, two loops

The two-loop system is taken from the effective theory, as stated in §12.5. In GUT-normalized g₁ (the physical g_Y running does not depend on k):

```math
\frac{dg_i}{d\ln E} = \frac{g_i^3}{16\pi^2}\left[b_i + \frac{1}{16\pi^2}\Big(\sum_j B_{ij}\,g_j^2 - c_i\,y_t^2\Big)\right]
```

```math
b = \left(\tfrac{41}{10},\,-\tfrac{19}{6},\,-7\right), \quad
B = \begin{pmatrix} 199/50 & 27/10 & 44/5 \\ 9/10 & 35/6 & 12 \\ 11/10 & 9/2 & -26 \end{pmatrix}, \quad
c = \left(\tfrac{17}{10},\,\tfrac{3}{2},\,2\right)
```

Here b_i = −a_i in GUT normalization. Below m_t the strong mode runs with five flavours (b₃ = −23/3). The top Yukawa runs at one loop from y_t(m_t) = 0.936. The weight k is applied only when α₁⁻¹ is read off.

**Results:**

| | α₁ = α₂ at | α⁻¹ there | α₃⁻¹ − α₂⁻¹ there | αₛ(M_Z) from a three-way meeting |
|---|---|---|---|---|
| **CCR, k = 4/3** | **3.2 × 10¹⁶ GeV** | **46.2** | +0.15 | **0.120** |
| SU(5), k = 5/3 | 1.1 × 10¹³ GeV | 42.2 | −4.8 | no meeting |

Against the measured 0.1180 ± 0.0009, the CCR value is 0.002 high, about two standard deviations. Terms beyond two loops are not included.

**Inverse reading.** Fix αₛ at its measured value and ask what weight makes all three meet:

```math
k_{\text{needed}} = 1.342 \pm 0.004 \qquad\text{vs.}\qquad 2\gamma = 1.3333\ \ (0.6\%)
```

---

## 6. Angle at the meeting

With g₁ = g₂ at E\* and g₁² = k g′²:

```math
\sin^2\theta_W(E^*) = \frac{g'^2}{g^2 + g'^2} = \frac{1}{1 + k} = \frac{1}{1 + 2\gamma} = \frac{3}{7} \qquad (\text{SU(5)}: 3/8)
```

Running from low energy upward, the MS-bar angle falls from about 0.239 toward 2/9 near M_Z, then rises to 3/7 at the meeting.

---

## 7. What is counted and what is input

| Counted (CCR) | Measured input | Taken from the effective theory |
|---|---|---|
| Three modes (3 + 2 + 1) | α, sin²θ_W, αₛ at M_Z | Loop measure 1/(2π) |
| γ = 2/3, so k = 2γ = 4/3 | m_t, y_t | αₛ quoting normalization |
| Carrier weight w (11/3, −2/3, −1/3) | | Two-loop B_ij and Yukawa terms |
| a₃ = 11 − 2n_f/3, a₂ = 19/6, a_Y = −41/6 | | |
| Σ(Y/2)² = 2·(8/3) − 2 = 10/3, from Q = T₃ + Y/2 | | |

The meeting adds no states. No heavy bosons appear, so there are no heavy thresholds to tune and no proton decay carried by the meeting.

---

## 8. Falsifiers (§34.11)

- A measured αₛ(M_Z) that settles away from 0.120 by more than the precision of the running.
- Proton decay at a rate set by heavy bosons at the meeting scale.
