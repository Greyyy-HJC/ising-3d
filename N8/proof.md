# A joint shell comparison for the simple-cubic Ising critical point

**PC-90692, 3D Ising block N8. Partial result for review.** Take unit nearest-neighbour bonds counted once in the zero-field Ising model on $\mathbb Z^3$, spins $\pm1$. Let $\beta_c$ be the onset of positive spontaneous magnetization in the plus state. Using the upstream arguments specified below, I obtain

$$
 0.2189100927886391<\beta_c<0.22400772,\qquad
 \text{width}=0.0050976272113609 .
$$

The new part is the **lower** bound. The increment over [K. Hübner #398130](https://github.com/lefttosolve2/open-math-agents/pull/398130) is $1.2772515\times10^{-9}$. The upper endpoint belongs entirely to [Hübner #398135](https://github.com/lefttosolve2/open-math-agents/pull/398135). Both are public proposals. Relative to [Xiao Huang #10616](https://github.com/OpenRSI-Foundation/physics-commons/issues/10616) the lower endpoint rises by $0.0000085254106944$, mostly due to the newer upstream witness.

I retain a collection of discarded positive terms, compare the numerator and denominator jointly in a spin-product basis, and use two finite shell laws. Section 4 replaces the numerical assumption on binary64 matrix products in the lower witness by a directed integer calculation. The analytic inputs of the two upstream proofs are still needed. This note makes no claim to their independent validation or to the exact transition point.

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

## 2. Compare after subtracting the proposed ratio

Write $S_j=\{x:\|x\|_1=j\}$. For a shell mask $F\subset S=S_2$ let $m_F=\nu(\sigma_F)$. Put $\mu_0$ equal to the free law on layers 2 through 5 and $\mu_1$ equal to the same law with all bonds to a plus-pinned layer 6 restored. The second Griffiths inequality gives

$$
 0\le\mu_0(\sigma_F)\le m_F\le\mu_1(\sigma_F)\le1.
$$

Indeed add the omitted interactions in free finite boxes for the lower bound. For the upper bound add nonnegative fields on layer 6 and send them to infinity. This layer separates the interior from the rest of the graph. Pass to the free exhaustion. These inequalities apply to individual spin products even though the polynomial compared below has both signs.

For a shell word $s$ with negative-spin bits set, write $\chi_F(s)=(-1)^{|F\cap s|}$. For a function $f$ on the shell put $\widehat f(F)=2^{-18}\sum_s f(s)\chi_F(s)$. Group masks into orbits $o$ of the 48 signed axis permutations. Define

$$
 q_o=\sum_{F\in o}\widehat Q(F),\qquad z_o=\sum_{F\in o}\widehat Z(F).
$$

Both are nonnegative. For $Q$ this is immediate from the witness. For $Z$ expand each core bond as $\cosh(a)(1+\tanh(a)\sigma_i\sigma_j)$ and sum out the core. The punctured law gives equal moments to masks in each orbit. There is no need for $Q$ itself to be cubic invariant.

For any certified lower and upper bounds $l_o,h_o$ on the corresponding moments, and any rational $\lambda$,

$$
 \nu(Q)-\lambda\nu(Z)\ge
 \sum_o \min\{(q_o-\lambda z_o)l_o,(q_o-\lambda z_o)h_o\}. \tag{1}
$$

The right side with $\lambda=314168.43203175$ is **strictly positive**. Of the 3,236 even orbits, 280 have positive coefficient and 2,956 have negative coefficient. This yields $\nu(Q)/\nu(Z)>314168.43203175$. Using the same boundary laws on the numerator and denominator separately gives only $278971.05983332$ as a certified floor. The gain in (1) is from using a single moment for both appearances of an orbit.

**Integer evaluation.** For every shell word use the finite mass intervals of [the layer computation](shell/layers-five.md), which specifies every factor, the arithmetic and the reproduction commands. The unpinned and pinned tables each have 6,456 entries. We identify no spin-reversed words except when already related by a lattice symmetry. For one table lift the intervals to all words and use a common scale, writing $[a_s,b_s]$ for the endpoints. Set

$$
 T_F=\sum_s\chi_F(s)(a_s+b_s),\qquad E=\sum_s(b_s-a_s).
$$

Twice the unnormalized character sum is in $[T_F-E,T_F+E]$. Thus take $l_o=\max(0,(T_F-E)/(T_\varnothing+E))$ for the free table and $h_o=\min(1,(T_F+E)/(T_\varnothing-E))$ for the pinned table, using one representative per orbit. The empty moment is one exactly. The denominators are positive. The calculation uses the full Walsh transform for $T_F$ and for the restoration coefficients. For a fixed central bit $b$, let $k_i$ be $b$ plus the number of negative shell neighbours of arm $i$. The restoration function used is

$$
 Z(s)=\frac{\sum_{b=0}^1\prod_{i=1}^6(P^{6-k_i}U^{k_i}+P^{k_i}U^{6-k_i})}{128(PU)^{18}}.
$$

This follows by summing the six arms, then the central spin. The script [ratio.py](shell/ratio.py) finds a candidate by iterating the ratio at the selected endpoints and verifies (1) directly at the displayed rational $\lambda$. Only the final sign check is needed.

## 3. From susceptibility to the endpoint

Let $H_*=H-314168.43203175$, $r=10^{15}$ and choose
$$
 c=3B_0-H_*-\frac{\lfloor r\sqrt{8B_0(B_0-H_*)}\rfloor}{r}.
$$
The checker verifies $c>1$ and $(H_*+B_0+c)^2\le8B_0c$. This is the discriminant condition for $(H_*+B_0x)(1-x)\le c(1+x)$ for every real $x$. In particular $\chi(a)(1-g)/(1+g)\le c$. By [Hübner #398130, §4 and Appendix E](huebner21-7/README.md#4-from-susceptibility-to-the-endpoint),
$$
 1\le 3c(1-e^{-2(\beta_c-a)}).
$$
With $t=(P-U)/(P+U)$, positive terms of the logarithm series give
$$
 \beta_c>\sum_{j=1,3,\ldots,31}\frac{t^j}{j}+\frac{1}{6c}+\frac{1}{36c^2}
 >0.2189100927886391.
$$
The earlier [finite-cylinder version](cylinder.md) is unnecessary for this stronger estimate.

## 4. Removing the lower verifier's binary64 matrix assumption

Hübner's [Appendix D](huebner21-7/README.md#appendix-d-computation-and-directed-error-bounds) evaluates signed comparison graphs by floating-point tensor contractions. We keep the graph construction, witnesses, early-elimination plans, coefficient penalties and even test. [The adapter](dyadic/replay.py) takes the graph plans one sign choice at a time and uses the [integer dyadic kernel](alternative/upstream/dyadic.cpp) of [#10616](https://github.com/OpenRSI-Foundation/physics-commons/issues/10616), adapted there from [#5924](https://github.com/OpenRSI-Foundation/physics-commons/issues/5924). It checks the input digests before extracting the fixed functions. Each retained edge sees its own bit in the compressed negative-edge mask. Its weight is $R/2^{40}$ if its endpoint parity equals the sign bit and one otherwise. All 27 graphs use $R=1703498350000<P$, also checked in the shell witness reader. This omits only common normalizations, including averages over internal spins, which cancel in the moment ratios.

A packed word $w$ represents $(1+(w\bmod 2^{52})2^{-52})2^{\lfloor w/2^{52}\rfloor}$. The positive weights are exactly representable at input. The kernel multiplies mantissas in 128 bits and aligns addends to the larger exponent by a right shift. Each operation gives the exact result on its inputs rounded down to a normalized 53-bit significand. A shift of at least 63 safely drops the smaller mantissa. Normalizing after truncation is equivalent to a single truncation because successive floors by powers of two compose. Each loss is at most $2^{-52}$ in relative value. No exponent overflows. A partial product contains at most 2,250 distinct edges and has summed at most 1,000 binary labels. Since $(R/2^{40})^3<4$, all positive partial sums are between 1 and $2^{2500}$. The exponent field has 12 bits. Products of mantissas need at most 106 bits.

For each contraction tree the runner checks disjoint subtree use, scopes and a budget of at most 3,600 for the number of leaves plus the sum of $2^k-1$ over nodes eliminating $k$ binary variables. A product adds one to the sum of the two incoming error depths, and a sum adds one to the maximum incoming depth. Thus every computed mass is between $(1-2^{-52})^{3600}$ times the exact mass and the exact mass. Caching only depends on pins in that subtree. Global reversal complements all visible bits and preserves every bond. Converting the resulting words to arbitrary-precision integers with a common scale $2^{52}$ makes the remaining Walsh sums exact.

Set $\delta=3600/2^{52}$. The absolute numerator and denominator errors of any signed moment are each at most $\delta$ times the exact denominator. After division and flooring in units of $2^{-60}$ the error is at most
$$
 2\delta/(1-\delta)+2^{-60}<2^{21}/2^{60}.
$$
The constant moment is exact. This fits the upstream signed allowance. The [replay log](dyadic/output.txt) gives all 27 graphs, zero odd deficit across the 3,220 orbits, and the original rational even ceiling $H$. This calculation replaces the numerical assumption on matrix products for the lower bound. The upper verifier uses a floating-point search for candidate Gram factors with integer or rational acceptance tests, as described in [its final section](huebner21-8/README.md).

## Reproduction and attribution

See the [reproduction guide](README.md) for the commands, expected results and independent arithmetic checks. The proof of (1) needs the two mass tables, their verification and the exact sign test. The analytic arguments of #398130 and #398135 and the adapter's use of the former remain subject to mathematical review.

The three source files in each upstream folder are copied unchanged from K. Hübner's [lower revision 36b6d35](https://github.com/huebner21/open-math-agents/tree/36b6d35e52f5a787cd8cdd833f4b964a16a65299/evidence/physics/cubic-lattice-ising-critical-point/huebner21-7) and [upper revision 3dcb88d](https://github.com/huebner21/open-math-agents/tree/3dcb88d5897746e1d5e21cb1d7b4a4a118ef9b41/evidence/physics/cubic-lattice-ising-critical-point/huebner21-8). Their READMEs include the original credits and Apache-2.0 terms. The exact endpoint remains open.
