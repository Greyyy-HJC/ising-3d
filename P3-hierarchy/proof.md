# Sharp bounds at all orders for Ising magnetic response

**3D Ising · P3 · PC-90693**

Jinchen He · Fermilab · 30 December 2026 · Developed with OpenAI Codex.

## 1. Statement

Consider the nearest-neighbor, unit-coupling ferromagnetic Ising model on $\mathbb Z^3$. Let $p(h)$ be the pressure per site with field term $h\sum_v\sigma_v$. Use the free-box limit at fixed $0\le\beta<\beta_c$ before any critical limit. Write $\chi_j=p^{(j)}(0)$, $\chi=\chi_2$, $D_4=-\chi_4$, $m=p'$, and let $\theta$ be the radius of analyticity at zero, the limiting first Lee–Yang zero modulus. Set
$$
 a=\sqrt{2\chi/D_4},\qquad b=2\theta/\pi,\qquad
 A=\frac{\chi\chi_6}{D_4^2},\qquad B=\frac{\theta^2D_4}{6\chi}.
$$
The coefficients $t_n>0$ are defined by $\tan z=\sum_{n\ge0}t_n z^{2n+1}$. In particular $t_0=1$, $t_1=1/3$, $t_2=2/15$.

**Theorem.** For every integer $n\ge1$,
$$
 \boxed{\quad a^{-2n}\ \le\
 Q_n:=\frac{(-1)^n\chi_{2n+2}}{(2n+1)!\,t_n\,\chi}
 \ \le\ b^{-2n}.\quad} \tag{1}
$$
All the constants are sharp, with simultaneous equality for independent spins. In particular
$$
 \boxed{\quad A\ge4,\qquad AB^2\le\frac{\pi^4}{36}.\quad} \tag{2}
$$
The second inequality links two previously separate endpoint estimates. For example a critical lower bound $\liminf A\ge4+\eta$ gives $\limsup B\le(\pi^2/12)(1+\eta/4)^{-1/2}$.

There is a further lower bound throughout the hierarchy. Define $x\ge1$ by
$$
 (x-1)(47x+1)=A/4-1.
$$
Then for $n\ge2$,
$$
 a^{2n} Q_n\ge x^n. \tag{3}
$$
Thus any positive critical gap in $A$ also forces exponential separation of the normalized higher responses from the independent-spin coefficients. We do not claim the constant $47$ is optimal.

For the entire real-field response and on the imaginary interval before the edge, the bounds are
$$
 \boxed{\quad m(h)\ge \chi a\tanh(h/a)\quad(h\ge0),\qquad
 \chi a\tan(h/a)\le \frac{m(ih)}{i}\le \chi b\tan(h/b)\quad(0\le h<\theta).\quad} \tag{4}
$$
In particular $D_4\ge2\chi^3$ by letting $h\to\infty$ in the real-field bound and using $m(h)\le1$.

These bounds also hold on every nonempty finite zero-field ferromagnetic Ising graph with uniform probing field, using its first zero, and for the subcritical nearest-neighbor bulk in any fixed dimension. No critical exponent, CFT construction or limit of the magnetic ratios is assumed. The elementary Fourier test below builds on [Huai-Ming Yu, #4769, Sections 2–5](https://github.com/hmyuuu/OP/blob/0369789e6ded2e019d67f27a2b67faeba236d041/problems/Ising3D-Track1-chi6-leeyang/proof.md). The $n=1$ upper and $n=2$ lower tests in (1) recover that work. The two families at general order, the mixed test and the real-field resolvent are the extensions here.

## 2. A test for the zeros

Work first in a finite graph with $V$ sites. By the Lee–Yang theorem and even entire-function factorization, writing the positive zero ordinates as $\alpha_j$ with all copies and multiplicities,
$$
 \frac{Z(h)}{Z(0)}=\prod_j(1+h^2/\alpha_j^2),\quad
 S_k=V^{-1}\sum_j\alpha_j^{-k},\qquad
 \chi=2S_2,\qquad Q_n=\frac{S_{2n+2}}{t_n S_2}. \tag{5}
$$
See [Jiang–Newman, (25)](https://arxiv.org/pdf/2210.03602). Equivalently the exponential type gives genus at most one, the opposite zeros cancel the linear factors and evenness fixes the exponential prefactor. Applying (5) to a single spin gives
$$
 t_n=2\sum_{k\ge0} ((k+1/2)\pi)^{-2n-2}.
$$

Take an even real function $N$ vanishing to order at least two at zero. Below it is a polynomial or a polynomial plus a multiple of $v\sin(uv)$ with real $u$. Put
$$
 P(y)=\int_0^\infty e^{-yv}\frac{N(v)}{v}\,dv,\qquad
 H(v)=\frac{N(v)}{4\sinh^2(\pi v/2)},\qquad
 W(s)=\frac1{2\pi}\int_{\mathbb R}e^{ivs}H(v)\,dv .
$$
Define for $y>0$
$$
 F(y)=\begin{cases}
 2\displaystyle\int_0^\infty \frac{H(v)}{v}\sinh((\pi-y)v)\,dv,&y<\pi,\\
 0,&y\ge\pi .
 \end{cases}
$$
For any scale $l>0$ one has
$$
 \frac1V\sum_j P(\alpha_j/l)=\frac1V\sum_j F(\alpha_j/l)
 +\frac1V\int_{\mathbb R} W(s)\log\frac{Z(ls)}{|Z(l(s+i\pi))|}\,ds . \tag{6}
$$
The logarithm is nonnegative by positivity of spin weights.

For verification put $K_y(s)=\tfrac12\log((s^2+(y+\pi)^2)(s^2+(y-\pi)^2)/(s^2+y^2)^2)$. The elementary Laplace transform for logarithmic differences gives
$$
 \int W K_y=-\int_0^\infty\frac{H(v)}v
 [e^{-(y+\pi)v}+e^{-|y-\pi|v}-2e^{-yv}]\,dv .
$$
Indeed integrate the cosine transform in the positive decay parameter, taking a limit at $y=\pi$ by local integrability of the logarithm. Adding $P(y)$ leaves just $F(y)$. Sum using (5). The large-$y$ tail of $K_y$ is $O(y^{-2})$ uniformly in $s$, by the second difference of $\tfrac12\log(s^2+y^2)$, and $W$ is Schwartz. These bounds justify the interchanges.

## 3. Three families of power tests

Use the shorthand $P_j(y)=y^{-2j-2}/t_j$ and let $N_j(v)=v^{2j+2}/((2j+1)!t_j)$ be the corresponding numerators. Apply (6) to the following linear combinations, with the same combination understood for $N,H,W,F$.
$$
 \begin{array}{ll}
 U_n=P_0-P_n & (n\ge1),\\
 L_n=P_n+(n-1)P_0-nP_1 & (n\ge2),\\
 J_n=L_n-(n/48)L_2 & (n\ge3).
 \end{array} \tag{7}
$$
We prove $W\ge0$ in each case, and $F\ge0$ for $L_n,J_n$ on all $y>0$, for $U_n$ on $y\ge\pi/2$.

### 3.1. The remainder and a determinant

Write $r=\pi-y$ and $r_*=\pi/2$. On $0<r<\pi$ each $F$ is the integral of $\sinh(rv)$ against the signed density $2H(v)/v$. For the basis $P_j$, the value at $r_*$ is $1/2$, since $1/(2\sinh(\pi v/2))=\sum_{k\ge0}e^{-(k+1/2)\pi v}$. Its derivative with respect to $r$ there is $(2j+2)/\pi$. Indeed it is
$$
 \frac{2}{\pi}\int_0^\infty\frac{N_j'(v)}{2\sinh(\pi v/2)}\,dv
$$
by integration by parts, and $vN_j'=(2j+2)N_j$. Thus all three remainders vanish at $r_*$, with the derivatives vanishing as well for $L_n,J_n$.

For $U_n$ the density changes sign once, from positive to negative. For $0<r<r_*$, the ratio $\sinh(rv)/\sinh(r_*v)$ decreases strictly in $v$, since $z\coth z$ increases on $z>0$. Subtracting the ratio at the sign change proves the desired sign.

For $L_n,J_n$ the density has sign pattern $+,-,+$. In fact after division of its numerator by $v^2$ we have a polynomial in $v^2$ with positive constant and leading coefficients and all intermediate coefficients nonpositive. There are at most two positive roots by the rule of signs. The zero integral at $r_*$ forces a negative region. Denote the sign changes by $v_1<v_2$.

Write $f_t(v)=\sinh(tv)$. For $r\ne r_*$ put
$$
 D(v)=\det\begin{pmatrix}
 f_{r_*}(v_1)& f_{r_*}(v_2)& f_{r_*}(v)\\
 \partial_t f_{r_*}(v_1)&\partial_t f_{r_*}(v_2)&\partial_t f_{r_*}(v)\\
 f_r(v_1)& f_r(v_2)& f_r(v)
 \end{pmatrix}.
$$
Here the middle row is differentiated in the parameter at $r_*$. The cofactor of $f_r(v)$ is positive by monotonicity of $v\coth(r_*v)$. Also $D(v)$ has signs $+,-,+$ as $v$ passes $v_1,v_2$. To see this, first order the columns increasingly and use two distinct increasing parameters for the first two rows. For increasing positive row and column parameters the determinant of $\sinh(t_i v_j)$ is strictly positive. Expand a finite Taylor truncation by Cauchy–Binet. Each term is a positive multiple of two increasing odd-monomial alternants. Their signs follow on factoring out the lowest power and using the strict convexity of $z\mapsto z^p$ for the remaining two powers with ratio $p>1$. Divide by the difference of the two coalescing row parameters and take the limit. All terms are nonnegative and the term with powers $1,3,5$ stays positive by the Vandermonde formula. Taylor convergence includes the first derivative. Moving the last row across both other rows when $r<r_*$ has even parity. This proves the asserted signs.

Integrate $D(v)$ against the density. The first two rows give zero by the midpoint conditions, leaving the positive cofactor times the desired remainder. This proves all the signs of $F$.

### 3.2. The Fourier side

Let $K(s)=\tfrac12\operatorname{sech}^2s$. Its Fourier transform is $\pi v/(2\sinh(\pi v/2))$, for instance from the beta integral after $z=e^{2s}$. Thus for the basis $P_j$,
$$
 W_0=\pi^{-2}K*K,\qquad
 W_j=\frac{(-1)^j W_0^{(2j)}}{(2j+1)!t_j}.
$$
Under the probability density proportional to $K(z)K(s-z)$ let $R=\tanh^2 z$. Its law stochastically dominates that at $s=0$. Indeed on symmetrizing over $\pm z$ the extra weight relative to $s=0$, up to a constant, is
$$
 \frac{1+R\tanh^2s}{(1-R\tanh^2s)^2},
$$
which is increasing in $R$. At $s=0$, $R$ has the law of $w^2$ under $\tfrac32(1-w^2)\,dw$ on $[0,1]$, with mean $1/5$. Since $K''/K=6R-2$, this gives
$$
 -4/5\le W_0''/W_0\le4,\qquad -2\le W_1/W_0\le2/5. \tag{8}
$$
Also $K^{(4)}/K=16-120R+120R^2$, of absolute value at most $16$, so $|W_2|\le W_0$. For $L_2$ specifically,
$$
 W[L_2]/W_0=\tfrac{15}{2}\,\mathbb E[R(R-1/5)]\ge0.
$$
This follows from $\mathbb E R\ge1/5$ and Jensen. The upper bound $W[L_2]\le6W_0$ follows from (8) and $W_2\le W_0$.

For $j\ge3$ we use
$$
 |W_j|\le d_j W_0,\qquad
 d_j=\frac{\sup_s |K^{(j)}(s)/K(s)|^2}{(2j+1)!t_j}, \tag{9}
$$
by placing $j$ derivatives on each convolution factor. The following sufficient bounds hold:
$$
 d_3<1/4,\qquad d_4<1/4,\qquad d_5<1/4,\qquad d_6<1/4,\qquad d_j<1\quad(j\ge7).
$$
For $j=3,4,5,6$ one can use the respective derivative bounds $8,16,272,960$. With $u=\tanh s$, the derivative ratios satisfy $D_0=1$, $D_{j+1}=(1-u^2)D_j'-2uD_j$. In particular $D_3=16u-24u^3$, the fourth ratio was given above, and $D_5/u$ and $D_6$ in the Bernstein basis of degrees $2,3$ in $u^2$ have coefficients $(-272,208,-32)$ and $(-272,960,-608,64)$.

For completeness, $|D_j|\le(j+1)!$ for all $j$. Put $p=(1+u)/2$. The recurrence gives
$$
 D_j=2^j(1-p)^j E_j(-p/(1-p)),\qquad
 E_0=1,\quad E_{j+1}(z)=(1+(j+1)z)E_j(z)+z(1-z)E_j'(z).
$$
The monic degree-$j$ polynomial $E_j$ has simple negative roots by induction. At successive roots the derivative term gives alternating signs and the values at $-\infty$ and $0$ supply the two outer intervals. Its coefficients are symmetric by the recurrence, and $E_j(1)=(j+1)!$. Write $E_j(z)/E_j(1)=\prod_{k=1}^j(1-p_k+p_k z)$, with $0<p_k<1$ and $\sum p_k=j/2$ by symmetry. The absolute value of $(1-p)^j E_j(-p/(1-p))/E_j(1)$ is at most
$$
 \prod_k [(1-p)(1-p_k)+pp_k]\le 2^{-j}
$$
by arithmetic–geometric mean. This proves the factorial bound. The ratio $((j+1)!)^2/((2j+1)!t_j)$ is less than one at $j=7$ and decreases thereafter. Indeed successive ratios are bounded by
$$
 \frac{(j+2)^2}{(2j+2)(2j+3)}\cdot\frac{25}8<1
$$
using $t_j/t_{j+1}\le(\pi^2/4)\sum_{k\ge0}(2k+1)^{-2j-2}<25/8$ by integral comparison.

Consequently $W[U_n]\ge0$. For $n\ge3$, (8)–(9) give
$$
 W[L_n]/W_0\ge3n/5-1-d_n\ge n/8.
$$
Since $W[L_2]/W_0\le6$, also $W[J_n]\ge0$. This completes the sign proofs for (7).

## 4. Extracting the hierarchy

For $U_n$ choose $l=b$, so every $\alpha_j/l\ge\pi/2$. Divide (6) by $l^2 S_2$ to get $l^{2n}Q_n\le1$. For $L_n$ choose $l=a$ and note $a^2Q_1=1$. The same calculation gives $a^{2n}Q_n\ge1$. This proves (1). Since $a^4 Q_2=A/4$ and $B=(\pi^2/12)(b/a)^2$, (2) follows. Summing (1) term by term for $0\le h<\theta=\pi b/2\le\pi a/2$ gives both imaginary-field inequalities in (4).

For $J_n$ choose $l=a/\sqrt{x}$. From (6), after multiplying by $x^n/(l^2 S_2)$,
$$
 a^{2n}Q_n\ge x^n+n x^{n-2}\left[x-x^2+\frac{A/4-2x+x^2}{48}\right]=x^n.
$$
This holds for $n\ge3$. For $n=2$ it follows from $A/4=x^2+46x(x-1)$. This proves (3).

## 5. The real-field resolvent

The real-field statement needs a separate test because the Taylor coefficients of $m$ alternate. Fix $u>0$ and put
$$
 T=\tanh u,\qquad g=T/u,\qquad d=\tfrac32(g-1+T^2),\qquad c=g+d/3.
$$
Consider
$$
 P(y)=\frac{1}{y^2+u^2}-\frac{c}{y^2}+\frac{d}{y^4},\qquad
 N(v)=v\sin(uv)/u-cv^2+dv^4/6. \tag{10}
$$
Below $\mathbb E_0$ denotes expectation under the law of $R=w^2$ with density $\tfrac32(1-w^2)$ in $w\in[0,1]$. Write $f(R)=(1-T^2 R)^{-1}$. Direct integration using $\operatorname{arctanh}T=u$ gives
$$
 d=(T^3/u)\mathbb E_0 f(R). \tag{11}
$$

**Fourier sign.** The multiplier $\sin(uv)/(uv)$ averages translates on $[-u,u]$. Apply this average to the first factor $K$ in $W_0=\pi^{-2}K*K$. At argument $z$ the ratio of the average to $K(z)$ is $g/(1-T^2\tanh^2 z)$, by the addition formula for $\tanh$. Using $K''/K=6R-2$ as in Section 3,
$$
 W(s)/W_0(s)=\mathbb E_s[g f(R)-c-(d/6)(6R-2)]
 = (T^3/u)\mathbb E_s[R(f(R)-\mathbb E_0 f(R))].
$$
Here $\mathbb E_s$ uses the convolution density of Section 3.2. Its stochastic dominance gives $\mathbb E_s f\ge\mathbb E_0 f$. Also $\mathbb E_s[R f]\ge\mathbb E_s R\cdot\mathbb E_s f$ by monotonicity of $f$. Thus $W\ge0$.

**Remainder sign.** For $0<r=\pi-y<\pi$ expand the geometric series in the integral for $F$. This gives
$$
 F(y)=\sum_{k\ge1} k[P(k\pi-r)-P(k\pi+r)].
$$
The paired terms are absolutely summable. For the interchange, the integrand after taking the absolute value of $N$ is integrable as well, since $N(v)=O(v^2)$ at zero and $r<\pi$. Define
$$
 L=\sum_{k\in\mathbb Z}P(r+k\pi),\qquad
 M=\operatorname{pv}\sum_{k\in\mathbb Z}(r+k\pi)P(r+k\pi).
$$
The symmetric partial sums give $\pi F=rL-M$. Write $z=\cot r$. The cotangent partial fraction expansion at $r\pm iu$, and its derivatives at $r$, yield
$$
 \begin{aligned}
 L&=(1+z^2)\left[\frac{g}{1+T^2z^2}-c+d(z^2+1/3)\right],\\
 M&=z\left[\frac{1-T^2}{1+T^2z^2}-c+d(1+z^2)\right].
 \end{aligned} \tag{12}
$$
For example the resolvent sums come from the difference and the sum of $\cot(r\pm iu)$, respectively. The inverse-cube and inverse-fourth-power sums follow by twice and three times differentiating $\cot r$.

Let $D=z^2+R$, $E=\mathbb E_0[D f(R)]$, $C=\mathbb E_0 f(R)$, and $P_*=T^5/(u(1+T^2z^2))>0$. Equations (11)–(12) simplify to
$$
 L=P_*(1+z^2)z^2 E,\qquad M=P_* z^3(E+2C/3).
$$
For $z\le0$ the desired sign is immediate. For $z>0$, direct integration gives
$$
 (1+z^2)r-z=\tfrac23 z\,\mathbb E_0[1/D],
$$
since $r=\arctan(1/z)$. Consequently
$$
 \pi F=\tfrac23 P_* z^3\big(\mathbb E_0[1/D]\,\mathbb E_0[D f(R)]-\mathbb E_0 f(R)\big)\ge0 .
$$
Indeed $D$ and $f(R)$ are increasing functions of the same variable, and $\mathbb E_0[1/D]\mathbb E_0 D\ge1$.

Now use (6) at $l=a$. Dividing by $a^2 S_2$ and differentiating (5) shows
$$
 \frac{m(au)}{a u\chi}\ge c-d\,a^2 S_4/S_2=c-d/3=g .
$$
This proves the real-field statement of (4).

## 6. Thermodynamic limit and scope

For free cubes exhausting $\mathbb Z^3$ at fixed subcritical $\beta$, [Jiang–Newman, Theorems 1 and 2](https://arxiv.org/pdf/2210.03602) give convergence of the edge to the positive bulk radius and convergence of all fixed-order real derivatives, including $m(h)$. The normalizations are nondegenerate. For instance $\chi\ge1$ by ferromagnetism, and $D_4\ge2\chi^3$ already holds in each finite cube. Thus (1)–(3) and the real-field comparison pass to the limit. The imaginary comparison follows by summing the limiting coefficients inside that radius. The same argument works in every fixed dimension in the subcritical phase.

### Strictness at fixed positive coupling

For a finite graph with at least one positive coupling and all couplings finite, $\chi>1$ by the ferromagnetic correlation inequalities. In the nearest-neighbor bulk, $\chi\ge1+6\tanh\beta>1$ for $\beta>0$ by the same argument. The saturation inequality gives $0<b\le a\le1/\chi<1$. All the scales in the proof now lie strictly between zero and one. The logarithm in (6) is positive in finite volume, since configurations of adjacent magnetization levels have positive weight and different phases. Each test used here has a nonnegative Fourier kernel that is not identically zero, since the corresponding $N$ is not identically zero. This makes (1) strict except for the lower identity at $n=1$. The two bounds in (2) and the real and imaginary comparisons at positive field are also strict. The mixed tests give strictness in (3) for $n\ge3$, and $A>4$ gives strictness at $n=2$.

These strict comparisons persist at fixed $0<\beta<\beta_c$ in the cubic bulk. As in [Yu, Section 6](https://github.com/hmyuuu/OP/blob/0369789e6ded2e019d67f27a2b67faeba236d041/problems/Ising3D-Track1-chi6-leeyang/proof.md), condition at real field $ls$ on the spins outside the larger parity class of the cube. The remaining spins are conditionally independent at local fields of modulus at most $l+6\beta$ when $|s|\le1$. Each conditional characteristic function at frequency $\pi l$ has squared modulus $1-\sin^2(\pi l)\operatorname{sech}^2 h_{\mathrm{loc}}$. Thus the normalized logarithm in (6) is at least $\tfrac14\sin^2(\pi l)\operatorname{sech}^2(l+6\beta)$ on that interval. All finite-volume test scales converge to values in $(0,1)$. The integral of each $W$ over this interval is positive, since its Fourier multiplier decays exponentially and hence $W$ is real analytic. The remainder therefore stays positive in the bulk limit. The imaginary comparisons again follow by summing coefficients.

At $\beta=0$ one has $m(h)=\tanh h$, $a=b=1$ and $Q_n=1$ for every $n$. All statements above are exact inequalities. They provide neither the existence nor the numerical values of the critical amplitude ratios. They can be used without any spatial input from previous proofs of strict separation, or combined with such an input as in (2)–(3).


In fact $D_4>2\chi^3$ at positive coupling. Equality would force $a=1/\chi<1$ and $m(h)\ge\tanh(h/a)$. But the single-site conditional mean gives $m(h)\le\tanh(h+6\beta)$ in the cubic bulk, a contradiction for large $h$. In finite graphs use the maximal weighted degree in place of $6\beta$.

## 7. Connection to the earlier three-visit result

The previous [three-visit bound, #13267](https://github.com/OpenRSI-Foundation/physics-commons/issues/13267) and its [odd-moment extension, §5](https://github.com/Greyyy-HJC/ising-3d/blob/5a0efaf2c446a671e9a064dd520c2e03b1db2526/P3-moments/proof.md) use spatial inputs to separate the sixth ratio from four. Their numerical separation is unnecessary for the analytic tests above. To see what these tests add, take any $0<\varepsilon\le1$ with $\liminf_{\beta\uparrow\beta_c} A\ge4+\varepsilon$. For all $\beta$ sufficiently close to $\beta_c$, **simultaneously for every** $n\ge2$,
$$
 a^{2n}Q_n\ge(1+\varepsilon/400)^n.
$$
Indeed $A/4-1\ge\varepsilon/8$ eventually, and at $x=1+\varepsilon/400$ the left side of the defining equation for $x$ is at most $(48+47/400)\varepsilon/400<\varepsilon/8$. Apply (3). For instance the conditional choice $\varepsilon=10^{-2\,790\,100}$ from that extension propagates to every order under the hypotheses there. No estimate of higher spatial visit probabilities is needed for this propagation.
