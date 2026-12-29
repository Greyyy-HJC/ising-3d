# A positive shell correction and a finite-cylinder constraint for the cubic Ising transition

Proposed partial result for [OpenRSI 3D Ising N8, PC-90692](https://openrsi.foundation/openrsi-physics/ising-3d/N8/). Take unit nearest-neighbour couplings on $\mathbb Z^3$, spins $\pm1$, zero field, and count each unordered bond once. Write $\beta_c$ for the onset of positive plus-state magnetization.

**Conditional on the two upstream computer-assisted arguments below**, the resulting interval is

$$
0.2189100917004669 < \beta_c < 0.22400772 .
$$

Its width is $0.0050976282995331$. The new contribution to the lower endpoint is $1.890793\times10^{-10}$ relative to [K. Hübner, Left to Solve #398130](https://github.com/lefttosolve2/open-math-agents/pull/398130). The upper endpoint is entirely [Hübner's #398135](https://github.com/lefttosolve2/open-math-agents/pull/398135). Both were open proposals when checked. The inherited lower verifier relies on the binary64 assumptions in [Appendix D](huebner21-7/README.md#appendix-d-computation-and-directed-error-bounds), including normal binary64 products and sums in NumPy matrix multiplication, round-to-nearest and gradual underflow. The new computations below use integers and rational bounds. Rerunning the two upstream programs does not establish their mathematical arguments or their hardware assumptions.

## 1. Retain the positive shell contribution

Use the notation of [#398130, §§1–4](huebner21-7/README.md) and write

$$
 \begin{gathered}
 P=1703502150000,\quad U=2^{40},\quad a=\tfrac12\log(P/U),\\
 M=11039829634,\quad B_0=19000000,\quad H=80836201128337/25000000 .
\end{gathered}
$$

Let $C$ consist of the sites of taxicab norm at most one, $S$ those of norm two, and $A$ those of norm three. Let $\nu$ be the zero-field punctured law with $C$ deleted. One can take the free limit since the full state at $a$ is unique by the upstream odd certificate. Free restoration gives this same full state. Write $Z(\eta)=2^{-7}\sum_{\sigma_C}e^{aH_C}$ for the restoration weight at shell word $\eta$, where $H_C$ sums the 36 removed bonds. The full shell law is $Z\,d\nu/\nu(Z)$.

The even certificate in #398130, §3 adds nonnegative multiples of $\sigma_F/Z$ to the observable. Collect its 281 shell entries in $Q=M^{-1}\sum_{(F,0,w)} w\sigma_F$ using the masks and weights of the upstream `EVEN` array. The cubic average preserves each full expectation. Keeping these terms when taking the expectation in §3 gives, for the susceptibility $\chi$ and nearest-neighbour correlation $g$ at $a$,

$$
\chi(a)+\frac{\nu(Q)}{\nu(Z)}\le H+B_0g.
$$

Indeed the terms from the even congruences have mean zero and the remaining source bounds $\chi(a)$ from above by §2. The positive correction is evaluated under the punctured law. This uses the annulus idea of [J. Damböck, #5924, §3](https://github.com/JD-AI-Research-Labs/physics-commons-pc90692/blob/ef06e73c945804644b9a5d3270fb2bb102e00f88/lower.md), here applied directly to the released-corner certificate.

### Lower numerator

By the second Griffiths inequality for each monomial, $\nu(Q)\ge L=\mathbb E_{S\cup A}^{\rm free}Q$. The induced graph has 78 bonds. An agreeing bond is given weight $P$, a disagreeing bond $U$. A site in $A$ with $d$ neighbours in $S$, $j$ of them negative, contributes

$$
P^{d-j}U^j+P^jU^{d-j}
$$

after summing that site. There are 6, 24 and 8 sites of degrees 1, 2 and 3. Thus the product only depends on the counts of mixed neighbourhoods of degrees 2 and 3. The script evaluates $MQ$ on all $2^{18}$ shell words by a Walsh transform and sums the weighted classes. It gives $L>379825.02817620$.

### Upper denominator

All spin-product coefficients of $Z$ are nonnegative, by expanding every removed bond into $\cosh(a)(1+\tanh(a)\sigma_i\sigma_j)$ and summing the core. In free finite boxes with the core deleted, add nonnegative fields on the whole fourth layer, take them to infinity, and use Griffiths monotonicity term by term. The pinned layer separates the inner spins from the exterior. Hence $\nu(Z)\le Z_4$, the punctured expectation with layer four fixed plus.

For $\eta$ fixed, let $j_v$ count negative neighbours in $S$ of $v\in A$. The weight of the shell is now

$$
W(\eta)=\prod_{v\in A}(P^{6-j_v}U^{j_v}+P^{j_v}U^{6-j_v}).
$$

For a fixed central bit $b\in\{0,1\}$, let $k_i$ be $b$ plus the number of negative shell neighbours of arm $i\in C\setminus\{0\}$. Independent summation of the arms gives

$$
Z(\eta)=\frac{\sum_b\prod_i(P^{6-k_i}U^{k_i}+P^{k_i}U^{6-k_i})}{128(PU)^{18}}.
$$

Summing $WZ$ and $W$ over the 6,456 signed-coordinate permutation orbits, with orbit multiplicities and **without spin reversal**, gives $Z_4<8.078311083782$. A coarser check pins layer three instead, implemented by the independent endpoint fields in `zmax`. Thus, using the exact fractions for $L,Z_4$,

$$
\chi(a)\le H_*+B_0g,\qquad H_*=H-L/Z_4,\qquad L/Z_4>47017.87591948 .
$$

## 2. A physical lower bound for the correlation

Use a free 12-layer cylinder with cross-section the $5\times5$ square minus its four corners, with 21 vertices and 32 bonds in each layer. The central vertical edge joins the centre sites of layers 6 and 7. The second Griffiths inequality, restoring omitted bonds, gives $g\ge g_{\rm cyl}$. The directed calculation in [layers.cpp](layers.cpp) gives

$$
0.2939562590072 < g_{\rm cyl} < 0.2939562590080.
$$

For the proof of this calculation, let $D$ be the intralayer diagonal weight $(U/P)^{\#\text{disagreements}}$. The interlayer matrix $T$ is the tensor product of 21 copies of the two-by-two matrix with diagonal $P/(P+U)$ and off-diagonal $U/(P+U)$. Bond normalizations cancel. Form $v=(DT)^5D\mathbf1$, project one copy onto centre spin plus and apply $T$. Take its inner product with the plus or minus part of the other copy. These give proportional masses $A_{++},A_{+-}$, and spin flip gives $g_{\rm cyl}=(A_{++}-A_{+-})/(A_{++}+A_{+-})$.

All updates are positive linear maps. The two endpoints of every interval are rounded down and up by integer division respectively. After each $D$ step the same power of two scales all endpoints, chosen by the leading zeros of the largest upper endpoint. This common factor cancels. Every entry stays in an unsigned 64-bit word by the contraction property of the individual normalized factors and the choice of shift. Update numerators including the ceiling adjustment are below $2^{108}$. Products of two words fit unsigned 128 bits even after adding $2^{27}-1$ for upward rounding. Each dot-product term is divided by $2^{27}$ with directed rounding, so the sum of at most $2^{21}$ terms is at most $2^{122}$. Use the lower plus-plus and upper plus-minus masses for the lower correlation and the opposite endpoints for the upper. The checker tests the same routine on a single bond, a square and a four-layer cross with an independent exact transfer.

## 3. Endpoint

Set $g_*=0.2939562590072$. The derivative of $f(x)=(H_*+B_0 x)(1-x)/(1+x)$ has numerator $B_0-2H_*-2B_0x-B_0x^2$ over $(1+x)^2$. This numerator is negative at $g_*$ and decreases thereafter. Hence $\chi(a)(1-g)/(1+g)\le f(g_*)=c$. The integrated odds comparison from #398130, §4 gives $1\le3c(1-e^{-2(\beta_c-a)})$. With $t=(P-U)/(P+U)$, positive series give

$$
\beta_c>\sum_{j=1,3,\dots,31}\frac{t^j}j+\frac1{6c}+\frac1{36c^2}>0.2189100917004669 .
$$

## Reproduction and attribution

Run `python3 -B check.py` with assertions enabled, Python 3.12, NumPy 2 and g++ supporting C++17 and unsigned 128-bit integers. This verifies the new inference, loads the pinned shell weights and checks both upstream program digests. [Expected output](expected.txt) and [directed masses](layers.txt) are supplied. For each upstream result, run `python3 -I huebner21-7/run.py` and `python3 -I huebner21-8/run.py` separately. Their standard output and diagnostic logs are included as `replay.txt` and `status.txt` in each folder. The logs report the original endpoints.

As an independent diagnostic, [crosscheck_shell.py](crosscheck_shell.py) uses all 262,144 words directly, multiplying one factor per third-layer site and summing the signed monomials without symmetry reduction or a Walsh transform. The free expectation and the pinned denominator agree modulo three primes with the rational results. See [crosscheck_shell.txt](crosscheck_shell.txt). Only the exact calculation enters the bound.

The three source files in each upstream folder are copied unchanged from K. Hübner's [lower revision 36b6d35](https://github.com/huebner21/open-math-agents/tree/36b6d35e52f5a787cd8cdd833f4b964a16a65299/evidence/physics/cubic-lattice-ising-critical-point/huebner21-7) and [upper revision 3dcb88d](https://github.com/huebner21/open-math-agents/tree/3dcb88d5897746e1d5e21cb1d7b4a4a118ef9b41/evidence/physics/cubic-lattice-ising-critical-point/huebner21-8). Their READMEs include the original credits and Apache-2.0 terms. The exact endpoint remains open.
