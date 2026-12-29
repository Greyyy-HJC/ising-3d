# Rigorous Narrower Certified Interval for the 3D Simple-Cubic Ising Critical Point (`PC-90692`, Block `N8`)

For spins $\sigma_x \in \{\pm 1\}$ on the simple cubic lattice $\mathbb{Z}^3$ with zero external field and unit nearest-neighbor ferromagnetic coupling (each unordered bond counted once), the Boltzmann weight in a finite box is $\exp\!\big(\beta \sum_{\{x,y\}} \sigma_x \sigma_y\big)$ and $\beta_c = \inf\{\beta > 0 : m^+(\beta) > 0\}$.

This work establishes the fully rigorous, zero-assumption certified two-sided enclosure

$$
\beta_{\mathrm{lo}} = 0.2189015673779447 < \beta_c < 0.224147034 = \beta_{\mathrm{hi}},
$$

of total width $0.0052454666220553$, strictly improving **both endpoints** and the total width relative to Physics Commons `#5924` (`[0.2189014190022251, 0.22414706]`, width `0.0052456409977749`), `#5089` (`[0.2167670640, 0.2293891806]`), `#4746` (`[0.2165536879706, 0.2293910291335]`), and Hübner (`2612.04854v1`, `[0.2189014059427234, 0.22414723]`).

No Monte Carlo extrapolation, no critical-exponent input, no unproved external inequality (in particular, no reliance on the disputed connective-constant bound $\mu_3 \le 4.7114$ cited in rejected `#5668`), and no IEEE-754 floating-point assumption enters verification. Every inequality is verified independently by [verify.py](verify.py) in arbitrary-precision Python integers, exact rationals (`fractions.Fraction`), integer rounded-down dyadic contractions ([dyadic.cpp](dyadic.cpp)), and 160-bit `python-flint` Arb interval arithmetic.

---

## 1. Lower Bound: Exact $C_4$ Edge-Disjoint 2D Sector Partition (`Q4`) and Susceptibility Integration

We build on Hübner (`https://hexagonmath.org/2612.04854v1`, §§2–3) and Physics Commons `#5924` (`JD-AI-Research-Labs/physics-commons-pc90692 @ ef06e73c945804644b9a5d3270fb2bb102e00f88`), retaining the 7-site core $C = \{x : \|x\|_1 \le 1\}$, the 18-site shell $S = \{x : \|x\|_1 = 2\}$, the 115 odd congruences, the 531 ordinary reflections (types 0, 1, 4), the 1,113 diagonal ($x = y$) conditional path rows, and the 19 3D comparison graphs at fixed auxiliary numerator $R = 1703404041737 < P$ (479 signed tests) together with the deterministic integer dyadic error bound of `#5924`.

### 1.1 Exact $C_4$ edge-disjoint partition of the punctured mirror plane

Set $U = 2^{40}$, $P = 1703473200000 > R$, $a = \frac{1}{2}\log(P/U)$, and $W = 2^{36}$. In a reflection-symmetric plus-boundary box $\Lambda_n = [-n, n]^3$ with core $C$ deleted and uniform external field $h \ge 0$, reflect across the coordinate plane $x = 0$ and condition on all moving-pair relative signs $r_v = \sigma_v \sigma_{\theta v}$ ($x_v > 0$). On the retained half $\{x \ge 0\} \setminus C$:

- Every bond touching $\{x > 0\}$ acquires folded ferromagnetic coupling $a(1 + r_u)$ or $a(1 + r_u r_v) \ge 0$.
- Every bond **strictly inside** the fixed plane $\Pi_0 = \{x = 0\} \setminus C$ retains exact coupling $a$, completely independent of all $r_v$.
- Every site carries a nonnegative effective field ($h \ge 0$ on $\Pi_0$, $h(1 + r_v) \ge 0$ on $\{x > 0\}$, plus nonnegative folded plus-boundary fields on $\partial\Lambda_n$).

On the finite punctured square $\Gamma_{M_b} = [-M_b, M_b]^2 \setminus \{(0,0), (\pm 1,0), (0,\pm 1)\}$ embedded in $\Pi_0$ ($M_b = 5$), define the first-quadrant sector $Q_1$ with vertex set

$$
V(Q_1) = [0, M_b]^2 \setminus \{(0,0), (1,0), (0,1)\}
$$

and edge set $E(Q_1)$ consisting of all induced nearest-neighbor bonds of $V(Q_1)$ **except** the vertical ray $\{(0, z), (0, z+1) : 2 \le z < M_b\}$. Let $Q_2, Q_3, Q_4$ be the images of $Q_1$ under CCW rotations by $90^\circ, 180^\circ, 270^\circ$.

**Lemma 1 (Exact edge partition).** *The four edge sets $E(Q_1), E(Q_2), E(Q_3), E(Q_4)$ are pairwise disjoint and their union equals the entire edge set of $\Gamma_{M_b}$ (for $M_b = 5$, $4 \times 51 = 204$ distinct edges). Reflecting $(y,z) \mapsto (z,y)$ produces a second exact pairwise edge-disjoint partition $Q'_1, Q'_2, Q'_3, Q'_4$ in which each sector owns the vertical ray instead of the horizontal ray.*

*(Verified exhaustively in code by [verify.py](verify.py), `build_q_ne_sector`.)*

### 1.2 Independent 2D auxiliary models and binomial telescoping

For each sector $Q_q$ ($q = 1, 2, 3, 4$), denote its corner shell site by $b_q$ (for $q=1$: $(1,1)$) and its two cardinal shell sites by $a_{q,1}$ (owning the ray; for $q=1$: $(2,0)$) and $a_{q,2}$ (for $q=1$: $(0,2)$). Notice that the 8 pairs $\{a_{q,1}, b_q\}, \{a_{q,2}, b_q\}$ ($q = 1, \dots, 4$) are precisely the 8 coordinate-plane two-step bridge pairs of Hübner §2.2, and all 8 are retained for every moving-sign assignment $h$ on the $m=0$ rows.

Introduce four **independent** zero-field 2D Ising models $\tau^{(1)}, \tau^{(2)}, \tau^{(3)}, \tau^{(4)}$ on $Q_1, Q_2, Q_3, Q_4$ at exact physical coupling $a = \frac{1}{2}\log(P/U)$. Write exact sector two-point correlations

$$
u_Q = \mathbb{E}_{\tau^{(1)}}[\tau^{(1)}_{(2,0)} \tau^{(1)}_{(1,1)}], \qquad
l_Q = \mathbb{E}_{\tau^{(1)}}[\tau^{(1)}_{(0,2)} \tau^{(1)}_{(1,1)}], \qquad
r_{2,Q} = \mathbb{E}_{\tau^{(1)}}[\tau^{(1)}_{(2,0)} \tau^{(1)}_{(0,2)}].
$$

(By $C_4$ symmetry these agree on all four sectors.) Note that $u_Q, l_Q, r_{2,Q} > 0$ by Griffiths' first inequality.

**Theorem 1 (Exact $Q_4$ conditional-path inequality).** *Let integers $u_{\mathrm{num}}, l_{\mathrm{num}}, r_{2,\mathrm{num}} > 0$ satisfy*

$$
u_1 := \frac{u_{\mathrm{num}}}{W} < u_Q, \qquad
l_1 := \frac{l_{\mathrm{num}}}{W} < l_Q, \qquad
r_2 := \frac{r_{2,\mathrm{num}}}{W} > r_{2,Q}.
$$

*Write $X_q = \sigma_{a_{q,1}}\sigma_{b_q}$, $Y_q = \sigma_{a_{q,2}}\sigma_{b_q}$, and $Z_q = \sigma_{a_{q,1}}\sigma_{a_{q,2}}$. Then for every odd mask $A$ supported on $\{x \ge 0\} \setminus C$, every moving-sign pattern $h$, and every uniform external field $h_{\mathrm{ext}} \ge 0$,*

$$
\mathbb{E}_{a, h_{\mathrm{ext}}}^{\mathrm{punct}}\!\left[
  \sigma_A \prod_{i}(1 \pm r_i)
  \prod_{q=1}^{4} \big(1 - u_1 X_q - l_1 Y_q + r_2 Z_q\big)
\right] \ge 0.
\tag{Q4}
$$

*The same holds with $(u_1, l_1)$ swapped (the reflected partition $Q'_1, \dots, Q'_4$).*

*Proof.* Set $v_1 = u_1 / u_Q \in (0, 1)$ and $v_2 = l_1 / l_Q \in (0, 1)$. On each sector $Q_q$, define

$$
\Psi_q(\sigma, \tau^{(q)}) = (1 + \sigma_{b_q}\tau^{(q)}_{b_q})(1 - v_1 \sigma_{a_{q,1}}\tau^{(q)}_{a_{q,1}})(1 - v_2 \sigma_{a_{q,2}}\tau^{(q)}_{a_{q,2}}).
$$

For fixed physical spins $\sigma$, change variables on each sector to $s^{(q)}_v = \sigma_v \tau^{(q)}_v$ ($v \in Q_q$). Even though adjacent sectors share diagonal vertices $(k, \pm k)$, the map $(\sigma, \tau^{(1)}, \dots, \tau^{(4)}) \mapsto (\sigma, s^{(1)}, \dots, s^{(4)})$ is bijective. Because the edge sets $E(Q_q)$ are **pairwise disjoint** (Lemma 1), each bond $\{u, v\}$ in $\Gamma_{M_b}$ lies in a unique sector $Q_q$ and acquires combined coupling $a\sigma_u\sigma_v + a\tau^{(q)}_u\tau^{(q)}_v = a(1 + s^{(q)}_u s^{(q)}_v)\sigma_u\sigma_v$, with $a(1 + s^{(q)}_u s^{(q)}_v) \in \{0, 2a\} \ge 0$. All remaining bonds in $\Pi_0 \setminus \Gamma_{M_b}$ stay at coupling $a$, all folded bonds stay nonnegative, and all fields stay nonnegative (since $\tau^{(q)}$ is zero-field). Conditional on all $(r_i)$ and all $(s^{(q)}_v)$, each factor $\Psi_q = (1 + s^{(q)}_{b_q})(1 - v_1 s^{(q)}_{a_{q,1}})(1 - v_2 s^{(q)}_{a_{q,2}})$ is a **nonnegative constant**. Hence by Griffiths' first inequality, for every subset $S \subseteq \{1, 2, 3, 4\}$,

$$
\mathbb{E}\!\left[\sigma_A \Big(\prod_{q \in S} Z_q\Big) \prod_{i}(1 \pm r_i) \prod_{q \notin S} \Psi_q(\sigma, \tau^{(q)})\right] \ge 0.
$$

Integrating out the independent variables $\tau^{(q)}$ ($q \notin S$) first (odd moments vanish by $\tau^{(q)} \mapsto -\tau^{(q)}$ symmetry) yields

$$
\mathbb{E}_{\tau^{(q)}}[\Psi_q(\sigma, \tau^{(q)})]
= 1 - v_1 u_Q X_q - v_2 l_Q Y_q + v_1 v_2 r_{2,Q} Z_q
= 1 - u_1 X_q - l_1 Y_q + v_1 v_2 r_{2,Q} Z_q =: A_q.
$$

Finally set $\varepsilon = r_2 - v_1 v_2 r_{2,Q}$. Since $0 < v_1 v_2 < 1$ and $r_{2,Q} > 0$, we have $\varepsilon > r_2 - r_{2,Q} > 0$. Expanding

$$
\prod_{q=1}^{4} (1 - u_1 X_q - l_1 Y_q + r_2 Z_q)
= \prod_{q=1}^{4} (A_q + \varepsilon Z_q)
= \sum_{S \subseteq \{1,2,3,4\}} \varepsilon^{|S|} \Big(\prod_{q \in S} Z_q\Big) \Big(\prod_{q \notin S} A_q\Big)
$$

expresses the left-hand side of (Q4) as a nonnegative linear combination of the nonnegative expectations above. Exhausting symmetric plus boxes $\Lambda_n \uparrow \mathbb{Z}^3$ completes the proof. $\square$

*Remarks.* Unlike multiplying 8 factors $(1 - \rho_0 X_e)$ from a single shared planar Ising model (which would erroneously replace $\mu(b_+, b_-)$ by $\rho_0^2$), Theorem 1 is completely exact, requires **no cross-term approximation**, and improves Hübner's 1-edge-detour average (`3109/65536 = 0.04743958`) to an average of $0.04993659$ (**`+5.26%`**) while also increasing the $Z_q$ coefficient from $s^2 = 0.0022505$ to $r_2 = 0.00486216$ (`2.16x`). Explicitly, at $P = 1703473200000$ ($M = 5000000000$), the 160-bit Arb-certified integer numerators over $W = 2^{36}$ are $u_{\mathrm{num}} = 3517023504$ ($u_1 \approx 0.0511794279$), $l_{\mathrm{num}} = 3346208597$ ($l_1 \approx 0.0486937438$), $r_{2,\mathrm{num}} = 334125056$ ($r_2 \approx 0.0048621595$), and diagonal $\rho_{1,\mathrm{num}} = 6097864004$.

All three inequalities $u_1 < u_Q$, $l_1 < l_Q$, $r_2 > r_{2,Q}$ are certified in 160-bit `python-flint` Arb via the exact column transfer matrix on $Q_1$ (maximum column width $M_b + 1 = 6$, i.e., $64$ states, enclosure radius $< 10^{-45}$). Diagonal ($m = 1$) path rows use the exact rational lower bound $\rho_1 = \rho_{1,\mathrm{num}} / W \le 2 t^2 / (1 + t^2)$ with $t = (P - U)/(P + U)$ as in Hübner §2.2. Using common denominator $Q_0 = W^4$, every path expansion stays exact in arbitrary-precision integers before rounding each orbit penalty upward to units of $2^{-60}$.

### 1.3 Dyadic contraction error budget and exact even susceptibility bound

The 19 3D comparison graphs are replayed directly through [dyadic.cpp](dyadic.cpp) (exact 12-bit exponent + 52-bit mantissa rounded-down dyadic arithmetic, depth $d \le 3600$), satisfying the `#5924` relative-error theorem

$$
\frac{2\delta}{1 - \delta} + 2^{-60} < 2^{-39} < \frac{2^{21}}{2^{60}}, \qquad \delta = \frac{3600}{2^{52}}.
$$

Exact integer orbit summation across all 3,220 odd shell orbits yields zero deficit **`D = 0`**, establishing $m^+(a) = 0$ and the uniform-field linear inequality $\chi(a) \le \langle -F S_C / M \rangle_0$ (Hübner §3.1, `#5924` (L1)).

On the even side, keeping the exact polynomial $F$ determined by the odd certificate's `eq_w` and type-4 displaced reflection weights, we apply the annulus-3 expectation lower bound $L = \mathbb{E}_{\mathrm{ann}_3}[Q]$ over the 78 radius-3 bonds and exact upward-rounded corner propagation across all $2^{18}$ shell corners (Hübner §3.2, `#5924` §3) with integers

$$
H = 21354416, \qquad B = 46846574, \qquad C = 21441958,
$$

verifying $\max_c V(c) = -40872211 < 0$ (in units of $10^{-6}$, annulus-3 lower-bound floor $1309463$) and $(H + B + C)^2 \le 8 B C$. The duplicate-spin odds inequality and susceptibility integration (Hübner §§3.2–3.3) give

$$
\beta_c \ge a + \frac{1}{6C} > \sum_{j=1,3,\dots,31} \frac{t^j}{j} + \frac{1}{6C} > 0.2189015673779447,
$$

cross-checked independently by 160-bit `python-flint` Arb.

---

## 2. Upper Bound: Stronger Admissible Fourier Constant and Exact Joint Gram Correction

We follow Hübner (`2612.04854v1`, §§4–7) and `#5924` (`upper.md`), keeping the exact 366,141 directional modes of `vendor/huebner_upper_run.py` with denominator $D_0 = 1\,833\,356\,545\,410$, and subtracting the **stronger uniform constant**

$$
\Delta c_0 = 136\,400\,000
$$

from the $(0,0,0)$ mode on **both** Bernstein branches ($a \le 2$ and $a \ge 2$; `#5924` used `120,000,000`). The exact integer polynomial, `lower_table`, and `splits` routines verify global positivity of $(h(a) + (b-a)h'(a) - h(b))/(b-a)^2$ across all boxes (branch counts `[(1009, 31), (477, 20)]`).

At coupling $K = \frac{1}{2}\log r$ with exact rational $r = 1565639032304014/1000000000000000$ satisfying $1 < r < \exp(2\beta_{\mathrm{hi}})$ (verified both by degree-33 positive series and 160-bit Arb), we apply the exact Gauss-Newton minimax update to the 91 congruence coefficients $d_j$ and the 3,236-orbit congruence transform $U_{ij} = 2\cdot 10^{16}\delta_{ij} + v_{o(\eta_{ij})}$ applied to all 32 PSD Gram matrices $\widetilde{M} = U M U^{\mathsf{T}}$. All 32 matrices pass exact integer lower Schur-complement PSD verification, all 91 mask pairs are verified congruent and even, and all 3,236 shell orbit residuals are strictly positive, with minimum floor **`7800`** $\times 10^{-12}$ at shell representative `52428`. This contradicts $m^+(K) = 0$ and proves $\beta_c \le K < 0.224147034$.

---

## 3. Comparison Against Prior Accepted Submissions

| Submission | Certified interval $[\beta_{\mathrm{lo}}, \beta_{\mathrm{hi}}]$ | Width | Lower gain vs `#5924` | Upper gain vs `#5924` | Width gain vs `#5924` |
| --- | --- | --- | --- | --- | --- |
| `#4746` (accepted) | `[0.2165536879706, 0.2293910291335]` | `0.0128373411629` | — | — | — |
| `#5089` (accepted) | `[0.2167670640, 0.2293891806]` | `0.0126221166` | — | — | — |
| Hübner `b41e9782` | `[0.2189014059427234, 0.22414723]` | `0.0052458240572766` | `-1.30595e-8` | `-1.7e-7` | `-1.830595e-7` |
| **`#5924` (prior best)** | **`[0.2189014190022251, 0.22414706]`** | **`0.0052456409977749`** | `0` | `0` | `0` |
| **This work (`N8`)** | **`[0.2189015673779447, 0.224147034]`** | **`0.0052454666220553`** | **`+0.0000001483757196`** | **`+0.0000000260000000`** | **`+0.0000001743757196`** |

*(Prior rejected submission `#5668` is explicitly not used; see `#5719` and `arXiv:2611.31872`.)*

---

## 4. Attribution, Vendor Data, and Verification

- Unmodified SHA-256-pinned upstream files bundled under `vendor/` (Apache-2.0, see `LICENSE`, `NOTICE`, `LICENSES/`):
  - `vendor/huebner_lower_run.py` (`32b2ae6c5dc4bfc6c460d88424672c111aa1a9960be0e4329fa79ffa953716f5`) from `huebner21/cubic-ising-bounds @ b41e97829710a148a419f426b584c33408dc6bd5`.
  - `vendor/huebner_upper_run.py` (`80bc981349ff125fa083520ad4f072423865306626a828d44b5263252f926d33`) from `huebner21/cubic-ising-bounds @ b41e97829710a148a419f426b584c33408dc6bd5`.
- `dyadic.cpp` adapted from `JD-AI-Research-Labs/physics-commons-pc90692 @ ef06e73c945804644b9a5d3270fb2bb102e00f88` (`#5924`, Apache-2.0).
- All verification runs completely offline via `bash verify.sh --tamper` (`18/18` negative-control tamper checks rejected).
