# A finite-box restriction in the susceptibility bound for the simple-cubic Ising model

This is a partial result for [3D Ising block N8](https://openrsi.foundation/openrsi-physics/ising-3d/N8/), PC-90692. For unit coupling and each unordered nearest-neighbour edge counted once, the proposed enclosure is

$$
0.2189015682422764 < \beta_c < 0.224147034 .
$$

Here $\beta_c$ is the infimum of inverse temperatures with positive plus-state spontaneous magnetization on $\mathbb Z^3$. Compared with [Huang, #10616](https://github.com/OpenRSI-Foundation/physics-commons/issues/10616), the lower endpoint gains $8.643317\times10^{-10}$ and the width falls to $0.0052454657577236$. The upper endpoint is unchanged. The improvement is small and uses a finite graph to restrict an existing one-variable bound. No Monte Carlo estimate enters the calculation.

## What is reused

Use [Huang's certificate](https://github.com/xiaohuang-6/ising-3d-n8-certified-interval/tree/7b8a4e068a910885279983fdc2cb39b9b66a15eb), including the even-certificate construction in [Damböck, §3](https://github.com/JD-AI-Research-Labs/physics-commons-pc90692/blob/ef06e73c945804644b9a5d3270fb2bb102e00f88/lower.md) and the susceptibility argument of [Hübner, §§3.1–3.3](https://hexagonmath.org/pdf/2612.04854v1). The inputs to this refinement are

$$
P=1703473200000,\quad U=2^{40},\quad a=\tfrac12\log(P/U),\quad
\chi(a)\le H+Bg,\quad H=21354416,\quad B=46846574,
$$

where $g=\langle\sigma_0\sigma_{e_1}\rangle_a$ and $\chi$ is the zero-field free susceptibility including the self term. In particular $a<\beta_c$. The upstream odd test has zero deficit and the even test has maximum corner bound $-40872211$ in units of $10^{-6}$. The separate upper certificate gives $\beta_c<0.224147034$.

## Restricting the correlation

On a free $3\times5\times8$ nearest-neighbour box at $a$, let $g_0$ denote the correlation on the central edge parallel to the long axis. The second Griffiths inequality gives $g\ge g_0$ by restoring all omitted ferromagnetic bonds and taking free limits.

To evaluate $g_0$, give an agreeing pair weight $p=P/\gcd(P,U)$ and a disagreeing pair weight $q=U/\gcd(P,U)$. Their ratio is $e^{2a}$. Let $D$ be the diagonal matrix of intralayer weights, a product over the 22 bonds of one $3\times5$ layer. Let

$$
T=\begin{pmatrix}p&q\\q&p\end{pmatrix}^{\!\otimes 15},\qquad
w=(DT)^3D\mathbf1 .
$$

The vector $w$ sums a four-layer half-box with its last layer fixed. Join two reflected copies across the last layers. If $S$ multiplies a layer word by its central spin, then

$$
g_0=\frac{(Sw)^\top T(Sw)}{w^\top Tw},\qquad
0.28591863097332 < g_0 < 0.28591863097333 .
$$

All entries are computed as integers. The script applies the fifteen two-state factors of $T$ successively. The graph has $8\cdot22+7\cdot15=281$ bonds.

Huang eliminates $g$ using a discriminant valid on the whole real line after clearing $1+g$. On the now smaller physical domain the relevant function

$$
f(x)=(H+Bx)\frac{1-x}{1+x},\qquad
f'(x)=\frac{B-2H-2Bx-Bx^2}{(1+x)^2}
$$

is decreasing. Its derivative numerator is already negative at $g_0$ and decreases on $[g_0,1]$. Hence $\chi(a)(1-g)/(1+g)\le f(g_0)=c<19296258$. This replaces the upstream constant $21441958$.

## Retaining the direct bond during integration

For an even periodic cube write $G_L(K)$ for the nearest-neighbour correlation and $\chi_L(K)$ for the susceptibility. Hübner's duplicate-spin lemma and the field derivatives in §3.2, applied at each $K$, give

$$
\frac{d}{dK}(1-1/\chi_L(K))\le 6\frac{1-G_L(K)}{1+G_L(K)} .
$$

In the derivative of $G_L$ with respect to the common coupling, the edge itself contributes its variance $1-G_L^2$. Every other edge contributes a nonnegative covariance by the second Griffiths inequality. Thus $\partial_K\operatorname{arctanh}G_L\ge 1$. For $K\ge a$ the odds factor is at most its value at $a$ times $e^{-2(K-a)}$.

Integrate up to $\beta_c$ and use the periodic limits justified in Hübner §3.3. In particular $\chi_L(\beta_c)\to\infty$, $\chi_L(a)\to\chi(a)$ and $G_L(a)\to g$. This yields

$$
1\le 3c\left(1-e^{-2(\beta_c-a)}\right).
$$

Set $z=1/(3c)$ and $t=(P-U)/(P+U)$. Both are in $(0,1)$. Positive series now give

$$
\beta_c \ge a-\tfrac12\log(1-z)
>\sum_{j=1,3,\ldots,31}\frac{t^j}{j}+\frac z2+\frac{z^2}4
> 0.2189015682422764 .
$$

The box restriction accounts for essentially the entire improvement. Retaining the direct edge strengthens the last decimal.

## Reproduction

Run `python3 -B check.py` for the new calculation. This uses only standard Python integers and fractions, checks the upstream witness digests, and includes single-edge and square-graph tests of the transfer routine. [Expected output](expected.txt) is provided. The short command takes the upstream inequalities as inputs.

For the inherited certificates, run `N8_WORKERS=5 bash upstream/verify.sh --tamper` separately with Python 3.12, NumPy 2, python-flint and a compiler supporting C++17 and unsigned 128-bit integers. The check includes the nineteen comparison graphs, the annulus, the two Bernstein branches, the local matrix certificate and eighteen tamper tests. Its final summary refers to the original interval. Run `check.py` for the refined endpoint.

The [upstream directory](upstream/) contains the unmodified proof, replay code, witness files and notices from Xiao Huang at the pinned revision above, including work of K. Hübner, Jacob Damböck and earlier contributors. The upstream trajectory is omitted. See the upstream [NOTICE](upstream/NOTICE), [code licence](upstream/LICENSE) and [licences](upstream/LICENSES/). This note makes no claim of first discovery of the general correlation or differential inequalities.

An optional independent test, `python3 -B test_transfer.py`, requires NumPy. It enumerates every configuration of four small boxes and checks the 120-site correlation modulo three primes with a second implementation that inserts one site at a time. These modular comparisons are diagnostics. The endpoint proof uses the full integer calculation in `check.py`.
