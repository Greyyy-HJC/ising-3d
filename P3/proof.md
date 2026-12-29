# A three-visit estimate for double currents and a smaller loss in four-point transport

**3D Ising P3 · PC-90693 · partial result for review**

## 1. Claim and dependencies

The main result bounds the probability that the component of two sources visits three marked sites on **any finite zero-field ferromagnetic Ising graph** (Section 2). Its application replaces a squared loss by a power $3/2$ at each of two transports of a fourth cumulant. This gives a **power $9/4$** of the initial lower bound after both transports, in place of the fourth power in Case 1 of [Xiao Huang #8961, Proposition 7.6](https://github.com/xiaohuang-6/ising-3d-p3-sharp-separation/blob/faf54a3ec7bfa50e8196713a8b0cd43fdbd6f2f2/proof.md), abbreviated H below.

The application uses the nearest-neighbor unit-bond model on $\mathbb Z^3$ with field term $h_{\rm ext}\sum_x\sigma_x$. Take the free-box thermodynamic limit first at fixed $0<\beta<\beta_c$. Write $\chi_j=p^{(j)}(0)$ for derivatives of the limiting pressure in this field, $\chi=\chi_2$, $D_4=-\chi_4$, and $\theta$ for the Lee–Yang edge in the same units. **Conditional on the upstream estimates itemized in Sections 3–5**, the consequence is
$$
\liminf_{\beta\uparrow\beta_c}\frac{\chi\chi_6}{\chi_4^2}
  \ge 4+10^{-6\,247\,000},\qquad
\limsup_{\beta\uparrow\beta_c}\frac{\theta^2 D_4}{6\chi}
  \le \frac{\pi^2}{12}-10^{-6\,247\,000}.
$$
H quotes $10^{-11\,200\,000}$ and gives a sharper intermediate $10^{-11\,160\,021}$. The new number is still far too small to estimate the physical ratios. The signs of the gaps are already claimed in earlier work. This note does not determine the ratios, their convergence or any critical exponent. The argument below is a new incremental estimate, with no claim that H's spatial or Lee–Yang inputs have been independently established here.

## 2. A finite-graph third moment

Write $G(a,b)=\langle\sigma_a\sigma_b\rangle$ and $J=-U_4/2$, so $2J$ is the sum of the three Wick products minus the four-spin expectation. Use multilinearity for weighted arguments. A current $n$ has weight $\prod_e K_e^{n_e}/n_e!$ with $K_e\ge0$ and sources the odd-degree vertices. Let $C$ be the component containing $a,b$ in the union of independent currents of sources $ab,\varnothing$, where concatenation means symmetric difference. For $a=b$ use the marked vertex's component, even if isolated. Zero-weight laws contribute zero. Let $G'$ be the correlation in the induced complement of $C$, extended by zero if **either** mark is deleted, including repeated marks. Put $d_{vw}=G(v,w)-G'(v,w)\ge0$ by Griffiths monotonicity.

For nonnegative probability weights $P,Q,U$ on vertices define a finite measure and a random mass
$$
 \mu[F]=\sum_{a,b} P(a)Q(b)G(a,b)\,\mathbb E^{ab,\varnothing}F,\qquad L=U(C).
$$
Write $I_u={\bf1}_{u\in C}$. Suppose $G(P,i)\le p$, $G(Q,i)\le q$ at each of $i=u,v,w$. With $G_{ij}=G(i,j)$ the pointwise estimate is
$$
 \boxed{\quad \mu[I_u I_v I_w]\le18pq
 (G_{uv}G_{uw}+G_{uv}G_{vw}+G_{uw}G_{vw}).\quad} \tag{1}
$$
For $P,Q$ concentrated at $a,b$ this controls $G(a,b)$ times the probability of visiting all three marks. The marks need not be distinct. In particular if the hypotheses hold on $\operatorname{supp}U$ and $k_1=\sup_{u\in\operatorname{supp}U}G(U,u)$, then $W=\mu[L^3]\le54pq\,k_1^2$.

**Proof.** At fixed total current, label the parallel edge copies. Assigning a subgraph of prescribed boundary is possible precisely when that boundary is even in every component, and all feasible assignments have the same count by symmetric difference. Conditioning on $C$ leaves two independent sourceless currents on its complement, by factorization of the weights across a cut with no occupied edge. These observations give
$$
\begin{aligned}
G(a,b)\mathbb P(u\in C)&=G(a,u)G(b,u),\\
G(a,b)\mathbb E d_{vw}&=J(a,b,v,w),\\
G(a,b)\big[\mathbb P(v,w\in C)+\mathbb E d_{vw}^2\big]
 &=G(v,w)[G(a,v)G(b,w)+G(a,w)G(b,v)].
\end{aligned} \tag{2}
$$
For clarity, the middle identity follows by counting the $ab,vw$ configurations where the two marked pairs are disconnected. Their mass is $G(a,b)\mathbb E G'(v,w)$, by swapping the $vw$ sources into the complement. The mass where all four marks are connected is $J$, by counting the three pairing splits against the four-source split. For the last line, switching on $v\leftrightarrow w$ gives $G(v,w)\langle\sigma_a\sigma_b\sigma_v\sigma_w\rangle=G(a,b)(\mathbb P(v,w\in C)+\mathbb E [G'(v,w)^2])$. Expand and use the middle identity. See also [Tzu Chen Huang, Section 2.2](https://hexagonmath.org/pdf/2612.01421v1) and H, Lemma 2.2.

The key additional switch uses the split $auvw,buvw$. The component of $a$ must contain an odd number of the **three occurrences** $u,v,w$. If it contains only $u$, the other two occurrences must be connected in the exterior, which has probability $G'(v,w)^2$ given $C$. Thus
$$
\begin{aligned}
\langle\sigma_a\sigma_u\sigma_v\sigma_w\rangle
\langle\sigma_b\sigma_u\sigma_v\sigma_w\rangle
=G(a,b)\,\mathbb E\left[
{\bf1}_{u,v,w\in C}+
\sum_{\rm cyc}{\bf1}_{u\in C}G'(v,w)^2\right].
\end{aligned} \tag{3}
$$
The sum has three terms even for repeated labels. For instance if $v=w$ occurs outside, its exterior factor is one. If either mark lies inside, that factor vanishes. The argument uses occurrence parity also when a mark coincides with $a$ or $b$.

**A visit and a deletion.** We claim
$$
 \mu[I_u d_{vw}]\le 4pq(G_{uv}+G_{uw}). \tag{3a}
$$
Write $T_{ijkl}$ for a four-spin moment. Before averaging, Griffiths' inequality gives $G_{au}G_{bu}G_{vw}\le G_{au}T_{buvw}$. Interpret the right side as the normalized mass of the split $au,buvw$. The union component of $a$ contains $u$.

* If $v,w$ both lie outside this component, parity forces $b$ inside it. The mass of this case is **exactly** $G_{ab}\mathbb E[I_u G'_{vw}]$. Indeed, inside this component the split $au,bu$ switches to $ab,\varnothing$ along a fixed path from $u$ to $b$. The exterior carries $\varnothing,vw$, accounting for the factor $G'_{vw}$.
* If $v$ lies inside, switch along a fixed $a$–$v$ path. This maps injectively to $uv,abuw$. The union still connects $a$ to $u$, so the image excludes the event in the latter split that $a,b$ share a component disjoint from $u,v,w$. The mass of this excluded event is $G_{ab}\mathbb E[G'_{uv}G'_{uw}]$: inside, the colours carry $\varnothing,ab$, and outside they carry $uv,uw$. The other case, $w$ inside, works with $v,w$ interchanged. The two upper bounds may overlap.

All switches are at fixed labelled total. Paths of length zero are allowed. If a coincidence prohibits one of the stated separations, the corresponding zero-extended exterior product vanishes. Combining the cases and subtracting the first gives
$$
 G_{ab}\mathbb E[I_u d_{vw}]
 \le G_{uv}T_{abuw}+G_{uw}T_{abuv}
          -2G_{ab}\mathbb E[G'_{uv}G'_{uw}].
$$
Use the four-spin Wick upper bound ($J\ge0$) on both terms. After averaging, the two products with $G_{ab}$ combine with the subtraction, at cost at most $2(G_{uv}\mu[d_{uw}]+G_{uw}\mu[d_{uv}])$. By (2) each such mean loss is at most $pq$ because $J$ is bounded by every pairing product. The other four products cost at most $2pq(G_{uv}+G_{uw})$. This proves (3a).

**Finish of (1).** Use the Wick upper bound in each factor on the left of (3). The three diagonal terms $G_{au}G_{bu}G_{vw}^2$ and its permutations cancel the leading part of the exterior terms by (2). The six cross terms, averaged over $P,Q$, are at most $2pq$ times the sum of the three tree products in (1). Since $G^2-(G')^2\le2Gd$, the remainder is bounded by $2\sum_{\rm cyc} G_{vw}\mu[I_u d_{vw}]$. By (3a) it costs at most another $16pq$ times the same tree sum. This proves (1). Each tree integrates to at most $k_1^2$ under $U^{\otimes3}$ by conditioning on its central vertex.

## 3. A transport inequality with a third moment

We use the four-colour counting inequality of [Tzu Chen Huang, Section 3](https://hexagonmath.org/pdf/2612.01421v1), in the precise form H, Proposition 5.1. For four distinct marks, at fixed total labelled multigraph, let $R_0,R_1$ count colourings into two paired source currents and two vacua for pairings $12|34$ and $13|24$. Let $T$ count the colourings with all four marks connected in the union of the two source currents, identical for either pairing. The input is $R_0 R_1\le T(R_0+R_1)$, hence $\min R_j\le2T$.

For nonnegative endpoint distributions $P_i$ and nonnegative test $b(u,v)$ put
$$
 S=\sum_{u,v} b(u,v)G(P_1,u)G(P_4,v)J(P_2,u,P_3,v).
$$
For each pairing group each source current with its own vacuum, obtaining two independent marked components $C_1,C_2$ under the product of the two measures $\mu_{ij}$ from Section 2 with endpoint weights $P_i,P_j$. Write $Z=\sum_{u\in C_1,v\in C_2}b(u,v)$. For $p_0=2$ or $3$,
$$
 S^{p_0}\le (2J(P_1,P_2,P_3,P_4))^{p_0-1}
 \sum_{ij|kl=12|34,13|24}(\mu_{ij}\otimes\mu_{kl})[Z^{p_0}]. \tag{4}
$$

Indeed fix the marks and the total. Count colourings with sources $x_1u,x_2u,x_3v,x_4v$ and $u$ connected to $v$ in colours 2 and 3, weighted by $b(u,v)$. Switching on $u,v$ in those colours also gives the crossed arrangement. For each arrangement switch within the two pairs of colours to make a source plus a vacuum for each pair. The marked components must contain $u,v$, respectively. Dropping the original connection restriction gives at most $\sum Z$ for **either** pairing. Choose the smaller count $R_j$ and use Hölder to bound this by $(2T)^{1-1/p_0}(\sum_{\rm both}\sum Z^{p_0})^{1/p_0}$. Now sum over totals with the normalized current weights, and over endpoints with their product weights, using Hölder again. The connected mass is $J$. For coincident endpoints, attach four distinct auxiliary leaves to the original endpoints with identical positive couplings. Each source leaf forces an odd edge in its source colour and an even edge otherwise. When components are restricted to old vertices this leaves the same laws, and moments with two or four endpoint spins gain the corresponding powers of the common $\tanh K$. The factors cancel in (4).

In particular $P_1=P_4=A$, $P_2=P_3=U$ and $b=U\otimes U$ give
$$
 \big[(\inf_{\operatorname{supp}U}G(A,\cdot))^2 J(U,U,U,U)\big]^3
 \le 8J(A,U,A,U)^2 W^2, \qquad W=\mu_{A,U}[U(C)^3]. \tag{5}
$$
All component estimates can be applied on finite free boxes. The upper bounds on $G$ can use infinite-volume majorants by monotonicity. In taking limits use the uniform bound on $W$ on the right, then pass only the spin correlations to the limit. In particular a lower bound on $G$ or $J$ is used only **after** taking the limit.

## 4. Application to the subcritical box estimate

Use $|x|=\|x\|_\infty$, $\Lambda_r=\{|x|\le r\}$, $X_r=\sum_{x\in\Lambda_r}G(0,x)$ and $g_r=X_r/r^3$. Write $\pi_r$ for uniform measure on $\Lambda_r$. The following inputs specify the extent of reliance on H. We work at $1/6\le\beta<\beta_c$.

* Use H, Lemma 3.1, Proposition 3.5 and Corollary 4.4. For $l=|x|\ge1$, $G(0,x)\le X_l/l^3$. For integers $v\ge u\ge1$, $X_v\le7050(v/u)^2X_u$. If $X_{32s}\le10^{-5}\chi$ for dyadic $s$, then $G(0,x)\ge10^{-27}g_s$ for $\|x\|_1\le32s$, using axial monotonicity.
* Use H, Proposition 7.5 with $M=2^{158}$, $D=2^{42}$, $\alpha=49/32$, $r_0=2^{768223}$, $\delta_*=10^{-693651}$. For dyadic $r\ge r_0$ with $X_{Mr}\le10^{-5}\chi$ and $X_{Dr}\le D^\alpha X_r$,
$$
 J(\pi_{5r},\pi_{5r},\pi_{5r},\pi_{5r})\ge 1331^{-4}\delta_* g_r^2.
$$
This is the contrapositive in the normalization $|\Lambda_{5r}|\le1331 r^3$.
* Use the summation bound $J(\pi_s,\pi_s,\pi_s,\pi_s)\le D_4/(2|\Lambda_s|^3)$ from H, Proposition 2.7, which follows from $J\ge0$ and the zero-field fourth cumulant sum.

**Goal.** For dyadic $s\ge r_0$ with $X_{Ms}\le10^{-5}\chi$ we get
$$
 D_4\ge 10^{-1\,561\,100}s^3 X_s^2. \tag{6}
$$

Descend through $s,s/D,\ldots$ as long as the scales are at least $r_0$. Stop at the first $r$ with $X_{Dr}\le D^\alpha X_r$. If $r=s$, apply the last two inputs directly at scale $5s$ for the summation bound and scale $s$ for the lower bound. This gives $D_4\ge (2/1331)\delta_*s^3X_s^2$ by using the exact normalization $J({\bf1}_{\Lambda_{5s}}^{\otimes4})>\delta_*(s^3 X_s)^2$ from H.

**First transport when $r<s$.** Put $A=\pi_s$, $h=g_s$, $k=g_r$, $W_s=8s e_1+\Lambda_s$ and let $U_m$ be uniform on $m+\Lambda_{5r}$ for $m\in W_s$. Every $u$ there has distance at least $s$ in maximum norm and at most $32s$ in one-norm from every point in $\Lambda_s$, since $r\le s/D$. Hence $10^{-27}h\le G(A,u)\le h$. In (1) take $P=A,Q=U=U_m$, $p=h,q=10^6k$. Indeed $G(U_m,u)\le X_{10r}/|\Lambda_{5r}|\le10^6k$.

By (1), $W\le54\cdot10^{18} h k^3\le10^{20} h k^3$. Substitution in (5), using $10^{-54}1331^{-4}>10^{-68}$, gives uniformly
$$
 J(A,U_m,A,U_m)\ge 10^{-130}\delta_*^{3/2} h^2. \tag{7}
$$

**Second transport.** Use $P_i=A$, $b=\mathbb E_m U_m\otimes U_m$ with $m$ uniform on $W_s$. Put $B_{mn}=\sup_{x\in\operatorname{supp}U_m} G(U_n,x)$ and $Q_2=\sup_m\mathbb E_n B_{mn}^2$, with independent uniform centers. Use $p_0=3$ again. For $L_m=U_m(C)$, integrating (1) over the three marks gives
$$
 \mu_{A,A}[L_m L_n L_l]\le18 h^2
 (B_{mn}B_{ml}+B_{nm}B_{nl}+B_{lm}B_{ln}).
$$
Each product is obtained by first integrating the two leaves. By the independence of the two components, $(\mu_{A,A}\otimes\mu_{A,A})[Z^3]$ equals the average of the **square** of this mixed moment. Squaring the sum costs a factor three, and the average of each squared product is at most $Q_2^2$ by conditioning on its common center. Consequently
$$
 S\ge 10^{-184}\delta_*^{3/2} h^4,\qquad
 S^3\le 8 J(A,A,A,A)^2\,54^2 h^4 Q_2^2. \tag{8}
$$
For $r\le l\le s$ the steps before stopping give $X_l\le D^\alpha(l/s)^\alpha X_s$ by rounding up to a visited scale. We record
$$
 Q_2\le10^{24}D^{2\alpha} h^2. \tag{9}
$$
For $|m-n|\le20r$ the probability is at most $41^3(r/s)^3$ uniformly in $m$, and $B_{mn}\le X_{30r}/|\Lambda_{5r}|\le10^6k$. For $20r<l=|m-n|\le s$, all pairs are at distance at least $l/2$, so their correlations are at most $8X_l/l^3$ by the axial bound at $\lceil l/2\rceil$. In $s 2^{-j-1}<l\le s 2^{-j}$ the probability is at most $27\cdot2^{-3j}$ for nonempty shells, and the squared bound costs at most $64\cdot2^{2(3-\alpha)(j+1)}D^{2\alpha}h^2$. Sum using $\sum_{j\ge0}2^{-j/16}<25$. For $l>s$ use $8h$. This proves (9). Consequently $D_4\ge 10^{-310} D^{-2\alpha}\delta_*^{9/4} s^3 X_s^2$, using $2|\Lambda_s|^3\ge16s^9$. This implies (6).

**If no scale stops**, take $U_m$ to be the unit mass at $m$. The same argument uses $J(A,m,A,m)=G(A,m)^2$, so $S\ge10^{-108}h^4$. For all $1\le l\le s$ the growth bound holds with $D^\alpha$ replaced by $(Dr_0)^\alpha$, since the last visited scale is less than $Dr_0$. Use the same shells for $1\le l\le s$ and the bound $8h$ for $l>s$ to obtain (9) with this replacement. Here the $m=n$ contribution is bounded by $s^{-3}\le (Dr_0)^{2\alpha} h^2$ by the growth bound at $1$ and $2\alpha>3$. Using (8) with this new lower bound on $S$ gives $D_4\ge10^{-200}(Dr_0)^{-2\alpha}s^3X_s^2$, again sufficient.

## 5. Conditional magnetic corollary

For clarity we propagate the constants. Let $C=7050$, $e=10^{-5}/(4C^2M^2)$, $d=10^{-1561100}$, $R=(D_4/\chi^2)^{1/3}$ and $c=10^{-1041100}$. As $\chi\to\infty$ (H, Lemma 2.3), the first dyadic $s$ with $X_s\ge e\chi$ tends to infinity. The integer growth inequality gives $X_{Ms}<10^{-5}\chi$. Hence (6) gives $R\ge(de^2)^{1/3}s$. For $b\in(0,1]$ with $bR\ge1$ we have
$$
 X_{bR}/\chi \ge b^2 \min\{e,(de^2)^{2/3}e/(4C)\}\ge c b^2 .
$$
Indeed for $bR<s$ apply the integer inequality at $\lfloor bR\rfloor\ge bR/2$, otherwise use monotonicity. Now take $b=c/350$. Eventually $bR\ge100$. **Invoking H, Theorem 1.3** (the separate modular Lee–Yang estimate, with no use of H's final critical constant), both gaps are larger than
$$
 \frac{4\cdot10^{-14} c^6}{\log(1/c)+6}>10^{-6\,247\,000}.
$$
This completes the conditional application. The accompanying script checks finite combinatorics and scalar budgets only. Neither H nor the general analytic arguments are certified by those computations.
