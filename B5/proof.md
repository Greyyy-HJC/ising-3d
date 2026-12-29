# An endpoint bound for cubic reflection-odd correlations in the three-dimensional Ising model

**Physics Commons PC-90691, block B5. Partial result.**

Let $\langle\cdot\rangle$ be the free infinite-volume state of the zero-field nearest-neighbor ferromagnetic Ising model on $\mathbb Z^3$, at any $0\le\beta<\infty$, including $\beta_c$. Write $\tau_x$ for translation, $\rho_i$ for the reflection flipping coordinate $i$, $P_{ij}$ for swapping two coordinates, $Q_s=[-s,s]^3\cap\mathbb Z^3$ for integer $s\ge1$, and $\|\cdot\|_p$ for the state norm. Spatial and internal spin-flip parities are distinct throughout.

## 1. Statements

**Theorem 1.** If $V,W$ supported in $Q_s$ are odd under $\rho_1,\rho_2$ and invariant under $\rho_3,P_{12}$, then for all nonzero $x$, $R=\|x\|_\infty$,

$$
|\langle V\,\tau_x W\rangle|\le C(s/R)^5\|V\|_2\|W\|_2. \tag{1}
$$

Here and below $C$ is universal and may increase between displays. There is no degree restriction in (1). These are the signs of the $12$ component of the cubic $T_{2g}$ representation. For example (1) includes the half-difference of the two opposite-corner spin products on a square centered at the origin in the $12$-plane.

**Theorem 2.** Let $V,W$ be odd under $\rho_1,\rho_2$, with no other symmetry required. Suppose that each has a presentation on $Q_s$ as a polynomial in smeared spins

$$
 V=\sum_\ell c_\ell\prod_{j=1}^{m_\ell} M(f_{\ell j}),\qquad
 M(f)=\sum_{x\in Q_s}f(x)\sigma_x .
$$

For this presentation put
$$
 B(V)=\sum_\ell |c_\ell|8^{m_\ell}\sqrt{(2m_\ell-1)!!}\prod_{j=1}^{m_\ell}\|M(|f_{\ell j}|)\|_2 ,
$$
with the empty product and $(-1)!!$ equal to 1. Then for all integers $R>0$,
$$
 |\langle V\,\tau_{R e_3} W\rangle|\le C(s/R)^5 B(V)B(W). \tag{2}
$$
If both probes are odd under all three coordinate reflections, (2) holds in every direction with $R=\|x\|_\infty$. In particular it holds for cubic pseudoscalars, in **both** spin-flip sectors. All these correlations are centered by symmetry.

Every fixed local probe has a spin polynomial expansion. More significantly, (2) applies uniformly to products of a fixed number of nonnegatively weighted block magnetizations, each divided by its actual standard deviation, after projecting to the indicated spatial signs. Projection by averaging signed reflections costs no increase in $B$ relative to the unprojected presentation. The supports may grow, and the sum of the absolute values of the normalized site coefficients need not be bounded. A concrete family is the projection of $M(1_A)^m/\|M(1_A)\|_2^m$ onto the three odd signs, for $A=\{1,\ldots,s\}^3$ and $m\ge1$. Its bound with the same probe at both ends is $C\,64^m(2m-1)!! (s/R)^5$.

**Relation to previous work.** [X. Bai, submission #8668](https://github.com/OpenRSI-Foundation/physics-commons/issues/8668), [pinned proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/587d86d031fe69d92e23f7e29b370c3ae7f7bd1e/pc-90691/proof.md), Thm. 4.3, gives $O_\epsilon(R^{-5+\epsilon})$ for the abstract kernels below. We remove the loss, with a direct lattice argument. Bai's Prop. 7.1(3) has a differentiated Gaussian example showing why a larger exponent would require more input. For even double-mirror-odd Ising probes Cor. 4.4 there has the same loss and a fixed-support constant exponential in the volume. For fixed odd probes Thm. 4.2 there already gives the endpoint at criticality and a potentially stronger bound involving the spin correlation. The growing-support estimate here avoids local surgery, using Bai's signed four-spin transform and symmetry averaging (Thm. 3.1 and Cor. 3.2) in an $L^2$ comparison. We include those ingredients below.

These are lattice statements. They exclude growth by an unbounded positive logarithmic factor over $R^{-5}$ for fixed probes. They do not exclude a pure $R^{-5}$ law, prove $R^{-6}$, construct the scaling limit or count its relevant scalars. No claim for arbitrary growing probes with unbounded $B$ is implicit in (2).

## 2. A lattice endpoint lemma

Use the three labels $\mathcal I=\{12,23,31\}$, viewed as unordered pairs. Signed coordinate permutations $g$ act by $g\cdot\alpha$ and signs $s(g,\alpha)$ as on $x_i x_j$, meaning $q_\alpha(g^{-1}x)=s(g,\alpha)q_{g\cdot\alpha}(x)$. Let $U_{\alpha\alpha'}(x)$ be real, bounded by 1 in absolute value and satisfy
$$
 U_{\alpha\alpha'}(-x)=U_{\alpha'\alpha}(x),\quad
 U_{\alpha\alpha'}(x)=s(g,\alpha)s(g,\alpha')U_{g\cdot\alpha,g\cdot\alpha'}(gx).
$$
Let $v$ be a signed axis or the sum of two different signed axes, $d=|v|^2$, and $\theta_{v,c}$ the reflection in $x\cdot v=c$, with $\theta_v=\theta_{v,0}$. Assume for $c=0,-d/2$ that the matrices indexed by $(\alpha,x)$ with $x\cdot v\ge d$,
$$
 s(\theta_v,\alpha') U_{\alpha,\theta_v\cdot\alpha'}(x-\theta_{v,c}y), \tag{3}
$$
are positive semidefinite on finite subsets. These are precisely the delayed reflection conditions of Bai, §4.2.

**Lemma.** Under these hypotheses,
$$
 |U_{\alpha\alpha'}(x)|\le C\|x\|_\infty^{-5}\quad(x\ne0). \tag{4}
$$

### 2.1. Envelope and local variation

We recall the short transfer argument used for (4.9)–(4.10) in Bai. Write $U=U_{12,12}$. In the inner product (3) for $c=0$, write $b_{\alpha,x}$ for the formal basis elements. Translation by $v$ gives a symmetric positive contraction $T$ after quotient and completion. Indeed symmetry holds on the formal span, positivity is (3) at $-d/2$, and $\|T^n b\|$ is bounded in $n$ for each finite combination $b$ by boundedness of the matrix entries. The inequality $\|T^n b\|^2\le\|b\|\|T^{2n} b\|$ iterated gives contractivity and preservation of null vectors.

For integers $r\ge2$ let
$$
 M_r=\max\{U(r e_3),-U(r e_1)\}.
$$
Both terms are nonnegative and nonincreasing, by taking moments $T^{r-2}$ at $b_{12,v}$ for the appropriate axis. Using the same positive power and Cauchy–Schwarz at $b_{\alpha,x-(r-1)v},b_{\alpha',v}$ for an axis $v$ with $x\cdot v=r=\|x\|_\infty$ gives $|U_{\alpha\alpha'}(x)|\le M_r$. The two diagonal pairings are among the two terms defining $M_r$ by cubic symmetry.

If $h=x\cdot v\ge40$, take $q=\lceil h/2\rceil e$ with a signed axis $e\cdot v=1$, $y=x+\theta_v q$, $k=\lfloor\lfloor h/2\rfloor/(2d)\rfloor$. The points $y'=y-kv$, $q'=q-kv$ have projections on $v$ at least $h/5$, and $2k\ge h/6$. Up to sign, $U(x+v)-U(x)$ pairs $b_{12,y'}$ with $T^{2k}(T-I)b_{\theta_v\cdot12,q'}$. The two squared norms are bounded by $M_{\lfloor h/5\rfloor}$ using the envelope, as the reflected separations have sup norm at least $h/5$. Since $\max_{0\le t\le1}t^{2k}(1-t)\le1/(2k+1)$, this bounds the difference by $(6/h)M_{\lfloor h/5\rfloor}$. Hence on every unit edge with smaller endpoint radius $r\ge40$,
$$
 |U(x)-U(y)|\le (12/r) M_{\lfloor r/5\rfloor}. \tag{5}
$$
Indeed orient the step toward increasing absolute value of the changed coordinate. If this coordinate does not attain $r$ initially, express the step as an outward diagonal followed by reversing a maximal outward axis, using the forward estimate at both endpoints.

### 2.2. Opposite Fourier inequalities on the actual lattice

First assume $L=\sum_x |U(x)|<\infty$ and let $F(a,b,z)=\sum_x U(x)e^{i(ax_1+bx_2+zx_3)}$. It is real by symmetry. We claim
$$
 |F(a,b,z)-F(0,0,z)|\le 3L(a^2+b^2) \quad(a,b,z\in\mathbb R). \tag{6}
$$

For the axial direction $e_1$ put $h_n=\sum_{x_1=n} U(x)e^{i(bx_2+zx_3)}$. Then $h_{-n}=h_n$ is real, and $h_n\le0$ for all $n\ge2$. Indeed on a layer $x_1=j\ge1$, (3) carries the sign $-1$. Testing with a normalized plane wave cut off to a square in the transverse lattice gives $-h_{2j}\ge0$ and $-h_{2j+1}\ge0$ for the two mirrors, respectively. The normalized overlap of two such squares at any fixed offset tends to 1, so absolute summability justifies the limit. Thus
$$
 F(a,b,z)-F(0,b,z)=-2\sum_{n\ge1}h_n(1-\cos na)\ge -La^2/2
$$
by bounding the $n=1$ term. The same inequality along $e_2$ gives the lower half of (6).

For either diagonal $v=e_1\pm e_2$, let $u=e_1\mp e_2$, $n=x\cdot v$, $m=x\cdot u$, and now put
$$
 h_n=\sum_{x\cdot v=n} U(x)e^{i(qm+zx_3)}.
$$
Again $h_{-n}=h_n$ is real, by the two diagonal reflection symmetries and the third-axis symmetry. The mirror sign is now positive. At $c=0$, (3) implies
$$
 [h_{j+k}]_{j,k\ge2}\succeq0. \tag{7}
$$
For clarity, on layer $j$ the allowed $m$ equal $2l+(j\bmod2)$, $l\in\mathbb Z$. Use the wave $e^{i(qm+zx_3)}$ cut off to $|l|,|x_3|\le N$ and divided by $2N+1$. Between layers $j,k$ the reflected separation has normal index $j+k$, transverse index $m-m'$ and third coordinate $x_3-x_3'$. Each allowed transverse difference has normalized multiplicity tending to 1 and bounded by 1. This proves (7) with no factor of two or omitted coset.

Consequently $h_n\ge0$ for even $n\ge4$, and $h_n\ge-(h_{n-1}+h_{n+1})/2$ for odd $n\ge5$. Write $w_n=1-\cos(nt)$. Then
$$
 \sum_{n\ge4} h_n w_n
 \ge \sum_{\substack{n\ge4\\n\ {\rm even}}}
 h_n\left[w_n-\tfrac12(w_{n-1}+w_{n+1})\right]
 \ge -\tfrac12 t^2\sum_{\substack{n\ge4\\ n\ {\rm even}}}h_n .
$$
At $n=4$ we have only decreased the right side by including $w_3$. The bracket is $\cos(nt)(\cos t-1)$. The first three layers have $w_n\le9t^2/2$. Thus, with momenta as vectors,
$$
 F(tv+qu+ze_3)-F(qu+ze_3)\le 5Lt^2 .
$$
Apply this successively on the two diagonals with $t=(a+b)/2$ and $t=(a-b)/2$ to get the upper half of (6). This treatment of the odd layers is important because (7) does not give their individual positivity.

### 2.3. From Fourier cancellation to pointwise control

Let $p_N$ be the probability law of $X_1+X_2-X_3-X_4$ for independent uniforms on $\{0,\ldots,N-1\}$. Its transform is $P_N(t)=|D_N(t)|^4$ with $D_N(t)=N^{-1}\sum_{j=0}^{N-1} e^{ijt}$. On $[-\pi,\pi]$, using normalized measure $dt/(2\pi)$,
$$
 \int P_N\le 1/N,\qquad \int t^2P_N\le \pi^2/N^3 ,
$$
since $\int|D_N|^2=1/N$, $|D_N|\le1$, and $|tD_N(t)|\le\pi/N$. For $p_N^{\otimes3}$ centered at $y$ with $|y_1|>2N$, the $F(0,0,z)$ term integrates to zero by the support of $p_N$. Fourier inversion and (6) therefore give
$$
 \left|\sum_x p_N^{\otimes3}(x-y)U(x)\right|\le6\pi^2 L/N^5. \tag{8}
$$

Fix $D=2^{27}$. If $R\ge 2D$ is a record of $r^5M_r$ over $2\le r\le R$, choose $x_0=Re_1$ or $Re_3$ realizing $|U(x_0)|=M_R$. Put $N=\lfloor R/D\rfloor$ and $y=x_0+3Ne_1$. Every point in (8) can be reached from $x_0$ in at most $9N$ unit steps staying at radius $\ge R/2$. By (5), monotonicity and the record property, the oscillation relative to $x_0$ is at most
$$
 9N(24/R) M_{\lfloor R/10\rfloor}\le (216\cdot 11^5/D)M_R < M_R/2
$$
when $M_R>0$. Thus $M_R\le12\pi^2 L/N^5$. For smaller records use $M_R\le1$. Taking a maximizing record up to each desired radius proves
$$
 M_r\le C_0(1+L)r^{-5}\qquad(r\ge2) \tag{9}
$$
with an absolute $C_0$, for instance $120(2D)^5$.

There is no dependence on the unknown summability norm in the final constant. Summing the envelope (9) over $r>K$ bounds that tail of $L$ by $C_0(1+L)\sum_{r>K}(24r^2+2)r^{-5}$. Choose fixed $K$ making this coefficient at most $1/2$. The inside contributes at most $(2K+1)^3$. Absorption bounds $L$ universally and proves (4) in the summable case.

### 2.4. Removing summability

For $m>0$ multiply every matrix entry at $x\ne0$ by $G_m(x)=e^{-m|x|}/|x|$ and at $0$ by 1. Entries stay bounded by 1 and become summable. The multiplier preserves (3) by the Schur product theorem. In fact each tested pair has positive normal separation $t+t'$ across the plane, and for tangential coordinates $w,w'$ the scalar kernel is
$$
 G_m(t+t',w-w')=
 \int_{\mathbb R^2} e^{ip\cdot(w-w')}
 \frac{2\pi e^{-(t+t')\sqrt{|p|^2+m^2}}}{\sqrt{|p|^2+m^2}}\frac{d^2p}{(2\pi)^2}.
$$
This follows by Fourier inversion of $4\pi/(|k|^2+m^2)$, integrating the normal variable first. The latter transform follows by applying $-\Delta+m^2$ to $e^{-m|x|}/|x|$, whose flux at zero is $4\pi$. The displayed integral is a positive Gram representation and absolutely convergent at positive separation.

Apply the summable case uniformly in $m$ and send $m\downarrow0$. It gives $|U_{\alpha\alpha'}(x)|\le C|x|\|x\|_\infty^{-5}$ for the original kernel. This is summable in three dimensions. A second application, now without the multiplier, proves (4). $\square$

## 3. Application to the Ising model

**Reflection positivity used here.** The free state is translation and cubic invariant. For coordinate or diagonal lattice mirrors through sites, conditional on the plane spins the two open sides of a symmetric free finite box are independent mirror copies, since no nearest-neighbor edge skips the plane. This gives reflection positivity including the plane. For a coordinate bond mirror, expand each crossing weight as $\cosh\beta(1+\tanh\beta\,\sigma_i\sigma_{\theta i})$. Each term gives a nonnegative coefficient times a square. Symmetric finite domains exhausting the lattice give the stated inequalities in the free state. The free limit and independence of exhaustion follow, for example, by monotonicity of every spin monomial moment under adding ferromagnetic edges. To recall that argument, the derivative is a covariance, half the two-replica expectation of a product of two monomial differences. Expand in site sums and differences of replica spins. Each monomial difference has nonnegative coefficients in that basis, as does the expanded replicated Boltzmann weight. At each site the two variables are supported on the two coordinate axes with symmetric signs, so all their monomial sums are nonnegative. This also proves monotonicity without a uniqueness premise.

**Proof of Theorem 1.** For $V$ with unit $L^2$ norm let $V_{12}=V$ and define $V_{23},V_{31}$ by permuting coordinates. The stabilizer signs in Theorem 1 ensure the resulting triple transforms exactly as the $q_\alpha$ above. Define
$$
 U_{\alpha\alpha'}(x)=\langle(\tau_{s x} V_\alpha)V_{\alpha'}\rangle .
$$
Cauchy–Schwarz gives the entry bound. Condition (3) uses physical mirrors at $x\cdot v=0,-sd/2$, which are allowed lattice mirrors. In particular for $d=2$ the latter coordinate is integral. Each translated support with center $sx$ and $x\cdot v\ge d$ lies in the nonnegative closed half-space, since each point of $Q_s$ projects by at most $sd$ in absolute value. Thus (4) bounds self-correlations at multiples of $s$.

For a coordinate direction $e_i$ set $a_n=\langle V\,\tau_{ne_i}(\rho_i V)\rangle$ for $n\ge2s$. The same transfer construction as in §2.1, with allowed centers at depth at least $s$ and one-site translation, writes $a_n$ as a moment of order $n-2s$ of a positive contraction. Thus $0\le a_n\le a_{s\lfloor n/s\rfloor}\le C(s/n)^5$ by (4). For general $x$ with $R\ge2s$, reflect across $x_i/2$ in a maximizing coordinate $i$. Reflection Cauchy–Schwarz bounds the correlation by the geometric mean of the corresponding two self-pairings at distance $R$. The probes are eigenvectors of that coordinate reflection, so each self-pairing is of the form just bounded, including when reflected. For $R<2s$ ordinary Cauchy–Schwarz suffices after adjusting $C$. Rescaling proves (1).

**Folded positivity.** We recall the signed transformation in [Bai, §3](https://github.com/wwwbxy123/physics-commons-solutions/blob/587d86d031fe69d92e23f7e29b370c3ae7f7bd1e/pc-90691/proof.md). At a representative $y=(|x_1|,|x_2|,x_3)$, order the spins at $y,\rho_2y,\rho_1y,\rho_1\rho_2y$ as a column $S$, with repetitions on the mirrors. Put
$$
 u(y)=\tfrac12
 \begin{pmatrix}1&1&1&1\\1&1&-1&-1\\1&-1&1&-1\\-1&1&1&-1\end{pmatrix} S .
$$
The transform is orthogonal. The four rows have respective $(\rho_1,\rho_2)$ signs $(++),(-+),(+-),(--)$. Every monomial in these $u$ variables at representatives has nonnegative expectation. Indeed take a symmetric free box. Each nearest-neighbor edge orbit joins two distinct representative orbits and has a representative edge with both endpoints in the closed quadrant. Summing its spin products gives the dot product of the corresponding $u$ columns times the orbit size divided by four. Expand the exponential of these dot products in powers with nonnegative coefficients. In the remaining uniform sum, each free four-site orbit gives either the eight vectors $\pm 2e_i$ or the eight sign vectors of product $+1$, each once. On a boundary orbit the choices are the two signs on each of the allowed axes, once each. On all these sets the sum of any monomial is nonnegative. Passing to the free limit gives the assertion, including products on overlapping supports. Also $\rho_3,P_{12}$ and translations parallel to $e_3$ preserve this positive monomial family.

**Moment estimate.** For $f\ge0$ and $m\ge1$ we use
$$
 \|M(f)\|_{2m}\le ((2m-1)!!)^{1/(2m)}\|M(f)\|_2 .
$$
Here is a short derivation. On a finite graph write $Z_A=\sum_{\partial n=A}\prod_e\beta^{n_e}/n_e!$, where $n_e$ are nonnegative integers and $\partial n$ is the odd-degree vertex set. The exponential series gives spin moments $Z_A/Z_\varnothing$. For a list of $2m$ vertices let $A$ be its parity set. If the first vertex repeats, pair it with any repetition and the remaining moment equals the original. Otherwise, in every pair of currents with boundaries $A,\varnothing$, the first vertex connects in their union to at least one other listed vertex, since every component has even source count. For each candidate $j$ bound its connected contribution by $Z_{A\triangle\{x_1,x_j\}}Z_{\{x_1,x_j\}}$. Indeed for fixed edge totals, label the parallel edges. The two-current weight is a common total weight times the number of two-colorings with prescribed boundaries. Interchanging colors on a fixed path from $x_1$ to $x_j$ selected from the totals is an injection into the indicated colorings. Summing, dividing by $Z_\varnothing^2$ and inducting gives the sum over pairings bound. Smearing by $f\ge0$ and taking the free limit proves the estimate. Nonnegativity of spin moments follows from the same series.

**Proof of Theorem 2.** Project the given polynomial presentation of $V$ by $(I-\rho_1)(I-\rho_2)/4$, which fixes $V$. After inverse orthogonal substitution this deletes exactly the terms without the required two odd signs. Take absolute coefficients of all remaining terms, keeping repeated terms separate, to define a positive sum $A$ of folded monomials with those signs. Define $A'$ similarly for $W$. Positivity gives
$$
 |\langle V\,\tau_{Re_3}W\rangle|
 \le\langle A\,\tau_{Re_3} A'\rangle
 \le16\langle \bar A\,\tau_{Re_3}\bar A'\rangle,\qquad
 \bar A=\tfrac14(I+\rho_3)(I+P_{12})A .
$$
Indeed all sixteen terms after averaging are nonnegative and one is the unaveraged term. Both averaged probes have precisely the signs in (1).

It remains to bound $\|\bar A\|_2\le\|A\|_2$. Restoring the deleted terms with absolute coefficients can only increase the squared norm by folded positivity. The restored polynomial is $\sum_\ell |c_\ell|\prod_j H(f_{\ell j})$, where
$$
 H(f)=\sum_x |f(x)|\tfrac12\sum_{i=0}^3 u_i(|x_1|,|x_2|,x_3).
$$
At each representative the inner expression is a signed linear combination of the four orbit spins with coefficients of absolute value $1/2$. Partition the support into four coordinate quadrants, assigning boundary points once. On each quadrant the map to each orbit image is a single reflection or product of reflections. The triangle inequality, invariance and the moment estimate give
$$
 \|H(f)\|_{2m}\le 8((2m-1)!!)^{1/(2m)}\|M(|f|)\|_2 .
$$
Here the $L^2$ norm of each restricted nonnegative smear is bounded by that of the full smear by nonnegativity of two-spin correlations. Hölder with exponent $2m$ on each factor of a degree-$m$ product now gives $\|A\|_2\le B(V)$. This proves (2) by (1). For triply odd probes permute the maximizing direction to $e_3$, then apply the reflection Cauchy–Schwarz argument of Theorem 1 to the axial estimates (2) for each probe separately. For $R<2s$ use $\|V\|_2\le B(V)$ by the same majorization. $\square$

## 4. Scope of the computational checks

The companion script checks finite identities in the proof. The infinite-volume estimate is an analytic argument and requires mathematical review. In particular no finite-size fit, postulated critical exponent or assumption on the continuum limit enters the estimate.
