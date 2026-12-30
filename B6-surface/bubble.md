# The three-dimensional bubble estimate from finite currents and the pair kernel

**Scope and provenance.** This is a verification and reduction of the argument of [T. C. Huang, *Construction of the three-dimensional Ising conformal field theory*, v2, §§2.1, 3.1–3.2, 3.6, 4 and 5.1–5.2](https://hexagonmath.org/pdf/2612.02399v2). The bubble estimate and the main ideas below are due to Huang. We give the steps needed for this application, including the current counts and the comparison under bond deletion. We localize the current estimate inside an auxiliary boundary before taking free limits and use powers of half-space translations for the pair kernel. This avoids convergence or tightness assumptions on infinite currents, the full scaling field, and the four-current lower bound. No theorem from the 2026 preprint is assumed.

Take the nearest-neighbor zero-field Ising model on the cubic lattice with all couplings at the critical value. Write $Q_r=[-r,r]^3\cap\mathbb Z^3$, $Q_r(v)=v+Q_r$, $G(z)=\langle\sigma_0\sigma_z\rangle$, $g(r)=G(re_1)$, and
$$
 \chi_r=\sum_{Q_r}G(z),\qquad A_r=\chi_r/r^3,\qquad
 B_r=\sum_{Q_r}G(z)^2,\qquad M_r=r^3 A_r^2 .
$$
Use integer radii with harmless rounding, and $|z|=\|z\|_\infty$ unless Euclidean length is specified. The assertions needed here are
$$
 G(z)\asymp A_r\quad(|z|=r\ge1),\qquad
 B_r\asymp M_r,\qquad
 c(L/r)^{3/2+\epsilon}\le\chi_L/\chi_r\le C(L/r)^2\quad(L\ge r\ge1) . \tag{1}
$$
Here and below all scale comparisons are uniform. The proof first gains a power over the exponent one by estimating prediction from a plane. A failure of the bubble bound would then force the normalized fourth cumulant to vanish. On that sequence prediction from a sphere would become exact, forcing the pair to have the growth of the three-dimensional Green function. The outer shells would then grow too rapidly for the bubble bound to fail.

## 1. Published inputs and positive prediction

Critical uniqueness follows from [Aizenman, Duminil-Copin and Sidoravicius, Corollary 1.5 and Appendix B](https://arxiv.org/pdf/1311.1937). We take free limits. By [Aizenman and Duminil-Copin, Proposition 5.1, Theorem 5.6 and Corollary 5.8](https://arxiv.org/pdf/1912.07973), $g$ decreases and
$$
 cr^{-2}\le g(\|z\|_1)\le G(z)\le g(r)\le C A_r,\qquad
 \chi_L\le C(L/r)^2\chi_r\quad (r=|z|\ge1,\ L\ge r).
 \tag{2}
$$
The lower bound uses infinite correlation length at criticality. The last bound on $g$ uses the sum over $Q_{r/3}$. We will also use the usual Griffiths inequalities for spin products and the following published field comparison.

On a finite zero-field ferromagnet $D$, let $G_D$ denote the matrix of pairs and use multilinear notation for tests, e.g. $G_D(f,b)=\sum f_i G_D(i,j)b_j$. Deleted-site rows are zero, even on the diagonal. For nonnegative $f$ and a set $S$ put
$$
 p_S(f)=\sup_{\lambda\ge0,\ \operatorname{supp}\lambda\subset S,\ \lambda\ne0}
 \frac{G_D(f,\lambda)}{\sqrt{G_D(\lambda,\lambda)}} ,
 \qquad p_\varnothing(f)=0 .
$$
Then
$$
 0\le G_D(f,f)-G_{D-S}(f,f)\le p_S(f)^2,\qquad
 p_{\cup_i S_i}(f)^2\le\sum_i p_{S_i}(f)^2 . \tag{3}
$$
For the second assertion partition the predictor among the sets. The squared norm dominates the sum of the squared norms, so apply Cauchy–Schwarz. The first sign is Griffiths.

To prove the upper bound, independently vary every bond meeting $S$ between zero and its given strength. Let $V$ be the minimum of $\langle W^2\rangle$ for $W=(f-\lambda)\cdot\sigma$ over predictors as above, including zero. Each Gram matrix is positive definite by finite energy, uniformly on this compact rectangle. The minimizer is unique, bounded and continuous. At the minimum $h_i=\langle W\sigma_i\rangle\le0$ on $S$ and $\lambda_i h_i=0$. Evaluating the difference quotient at the old and new minimizers gives
$$
 \partial_{K_{ij}} V
 =\operatorname{cum}(W,W,\sigma_i,\sigma_j)+2h_i h_j\le 2h_i h_j .
$$
Indeed the cumulant is the second derivative of the covariance of spins $i,j$ in a field along the signed coefficients of $W$. That covariance is maximized at zero by [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243).

Maximize $V-\delta\sum K_{ij}$ over the variable bonds for $\delta>0$. At any positive variable bond we may decrease its strength, so $2h_i h_j\ge\delta$. Consequently every site with $\lambda_i>0$ is isolated and has coefficient zero in $W$. This makes all coefficients of $W$ nonnegative, hence $h_i\ge0$ everywhere by Griffiths and $h_i=0$ on $S$. Thus all variable bonds vanish at the maximum. There $V=G_{D-S}(f,f)$, whereas at the original strengths $V=G_D(f,f)-p_S(f)^2$ by minimizing on rays. Let $\delta\downarrow0$. This proves (3). All applications to fixed finite sets and tests pass to free limits, by positive definiteness of fixed-site Gram matrices or by uniform estimates on those matrices. If $S$ separates two nonnegative tests $f,b$, then
$$
 2G_D(f,b)\le p_S(f+b)^2,  \tag{4}
$$
by applying (3) to their sum and dropping the two nonnegative separate losses.

## 2. Lower growth on a plane

For dyadic $m$ put $P_m=1+\sum_{\ell\le m,\ \ell\ {\rm dyadic}}\chi_\ell/\ell$ and $S_m=Q_m\cap\{z_1=0\}$. Then
$$
 \sum_{S_m}G(z)\asymp P_m,\qquad P_{2m}\le C P_m.
$$
For the upper bound sum (2) on dyadic rings. For the converse expand the sum defining $P_m$, giving each $G(z)$ weight at most $C/(1+|z|)$. Hence $P_m\le C\sum_{j=0}^m(1+j)g(j)$. Each square rim of radius $i$ contributes at least $c(1+i)g(2i)$, so monotonicity gives the claim. Doubling follows from (2). Pairing a nonnegative predictor $\lambda$ on $S_m$ with the sum of spins on $S_{2m}$ gives
$$
 G(\lambda,\lambda)\ \ge\ c P_m m^{-2}\Big(\sum\lambda_i\Big)^2.
$$
Indeed each row against that sum is at least $cP_m$ and its variance is at most $Cm^2P_m$. Similarly on $\partial Q_m=Q_m\setminus Q_{m-1}$, pairing against the sum on $Q_{2m}$ gives the lower bound $c A_m(\sum\lambda_i)^2$.

Take $f$ the two unit masses at $\pm(R/2)e_1$ with $R\ge2$ dyadic. The plane square $S_m$ and $\partial Q_m$ together separate them for dyadic $m\ge2R$. The surface in (3)–(4) costs at most $CA_m\to0$, since each row against $f$ is $O(A_m)$ by (2). Decompose the plane into $S_R$ and the dyadic rings to $m$, with rows at radius $\ell$ bounded above by $C A_\ell$. Thus
$$
 \frac{g(R)}{A_R}
 \le C\sum_{\ell=R,2R,\ldots}\frac{A_\ell}{A_R}\frac{\chi_\ell}{\ell P_\ell}
 \le C\sum_{j\ge0}\min\!\left(2^{-j},\frac{\chi_R}{R P_R}\right)
 \le C\sqrt{\frac{\chi_R}{R P_R}} . \tag{5}
$$
For the last inequality use the geometric mean of the two bounds. Given dyadic $r\ge2$, choose dyadic $R\ge r$ with $\chi_R/R$ at most $4/3$ times the infimum over dyadic radii at least $r$. The infimum is positive by (2). Then $\chi_{2R}\ge(3/2)\chi_R$, implying $g(R)\ge c A_R$ by summing the outer shell. Equation (5) now gives $P_r\le P_R\le C\chi_r/r$. Therefore $P_{r/2}\le(1-c)P_r$ and iteration gives, for some $0<\eta<1$,
$$
 \chi_L/\chi_r\ge c(L/r)^{1+\eta},\qquad
 G(z)\asymp A_r\quad(|z|=r). \tag{6}
$$
Indeed round using (2), then choose a fixed $M$ with $\chi_{Mr}\ge2\chi_{3r}$ and bound the shell outside $Q_{3r}$ by its volume times $g(3r)$. This proves the lower comparison in (6).

## 3. Finite-current identities

Work on a finite graph $D$, writing $A=G_D$. Define
$$
 2J_D(a,b,i,l)=
 A(a,b)A(i,l)+A(a,i)A(b,l)+A(a,l)A(b,i)
 -\langle\sigma_a\sigma_b\sigma_i\sigma_l\rangle_D .
$$
Use multilinearity on tests. A current assigns counts $n_e\ge0$ with weights $\prod_e K_e^{n_e}/n_e!$. Its boundary consists of its odd-degree sites. Products of marks in a source list mean addition modulo two. Expanding in powers of the couplings under uniform independent spins shows that the mass of currents with boundary $ab$ is $Z_D A(a,b)$, with $Z_D$ the mass of empty-boundary currents (vacua). Denote probabilities of two independent currents with the indicated boundaries by $\mathbb P^{ab,0}$ etc. Identities multiplied by a vanishing source mass count as zero. For coincidences, mark the indicated vertex even when its boundary cancels. A component always includes its root.

Fixing the total counts and distinguishing the copies of each edge, each allocation of the copies to the two currents has the same weight by the binomial formula. For prescribed total boundary, any first boundary having even cardinality in each component is feasible and has the same number of allocations. In fact switching colors along paths joining pairs of marks within their components gives bijections. In the $ab,0$ law let $C$ be the component of $a$ in the union. Then
$$
 A(a,b)\mathbb P^{ab,0}(i\in C)=A(a,i)A(i,b),\qquad
 J_D(a,b,i,l)=A(a,b)A(i,l)\mathbb P^{ab,il}(\text{all four together}) . \tag{7}
$$
For the first identity switch the pair $ib$. For the second, the four-source and vacuum split is always feasible. Either all three pairings are feasible or exactly one is, counting labels with their multiplicities. This gives (7), including $J_D\ge0$.

On exposing $C$, both exterior currents are vacua on $D-C$, since the cut has count zero. Put $A'=G_{D-C}$ and $d=A(i,l)-A'(i,l)$. Replacing one exterior vacuum by a current with sources $il$ counts exactly the contribution to the $ab,il$ law where the two pairs are disconnected. Thus
$$
 A(a,b)\mathbb E^{ab,0}d=J_D(a,b,i,l).
$$
Also $A(a,b)\mathbb P^{ab,0}(i\leftrightarrow l)= A(i,l)\langle\sigma_a\sigma_b\sigma_i\sigma_l\rangle_D$ by switching $il$. This connection lies either in $C$ or outside it, with exterior probability $A'(i,l)^2$ by (7) in two vacua. Expanding that square yields
$$
 A(a,b)\mathbb P^{ab,0}(i,l\in C)=
 A(i,l)\big[A(a,i)A(b,l)+A(a,l)A(b,i)\big]
 -A(a,b)\mathbb E^{ab,0}d^2 . \tag{8}
$$

**Erasing a component in two vacua.** Now $C_l$ denotes the component of $l$ in two vacua, $\Delta=A-G_{D-C_l}$ and $\mathbb E_l$ averages these vacua. Then for $Y\ge0$,
$$
 \mathbb E_l\Delta(a,b)=A(a,l)A(l,b),\qquad
 \mathbb E_l\big[\Delta(Y,Y)^2\big]\le A(l,Y)J_D(l,Y,Y,Y). \tag{9}
$$
For the first identity insert sources $ab$ on the complement of $C_l$ to count misses of $l$ and subtract from the full mass, using (7). Writing $A''=A-\Delta$ and counting also a visit to $i$ in this exterior gives
$$
 \mathbb E_l[A''(a,i)A''(i,b)]
 =A(a,b)\mathbb P^{ab,0}(i\in C,\ l\notin C).
$$
Expand the left using the first part of (9), then substitute (7) and (8) on the right. The surviving terms give
$$
 \mathbb E_l[\Delta(i,a)\Delta(i,b)]
 = A(a,b)\mathbb E^{ab,0}d^2
 \le A(i,l)J_D(a,b,i,l),
$$
as $0\le d\le A(i,l)$ by Griffiths. Sum against $Y_aY_b$, take the triangle inequality in $L^2$ for the remaining sum over $i$, then apply Cauchy–Schwarz with weights $Y_i$ to get (9).

**Changing one vacuum.** Suppose $D_0,D_1$ share a vertex set, $0\le K^0\le K^1$ and the bonds internal to $T^c$ agree. Call $m_{ij}$ the probability for the union of a vacuum on each of $D_i,D_j$ to miss $T$ from a fixed $v\notin T$. Then
$$
 m_{11}\le m_{10}\le\sqrt{m_{00}m_{11}},\qquad
 1-m_{11}\le 2(1-m_{10}). \tag{10}
$$
Indeed the component $B$ of $v$ on a miss gives $m_{ij}=\sum_{B\subseteq T^c}w(B) z_i(B)z_j(B)$ with common internal weights and $z_i(B)=Z_{D_i-B}/Z_{D_i}$. By Griffiths, differentiating the log ratio as bonds increase gives $z_1\le z_0$. Apply Cauchy–Schwarz, then use $m_{00}\le1$.

## 4. An upper bound on the integrated fourth cumulant

Write $U$ for uniform probability on $Q_R$ and $h_v=G(U,v)$. From (2) and (6),
$$
 h_v\asymp A_{\max(R,|v|)},\qquad \sum_v h_v^4\le C R^3 A_R^4 .
$$
For $|v|\le2R$ use a row sum on $Q_{3R}(v)$ and the lower bound throughout $Q_R$. For larger $|v|$ use distance comparison, then $A_{2^jR}\le C2^{-j} A_R$. We prove
$$
 J(U,U,U,U)\le C R^3 A_R^4/B_R . \tag{11}
$$
Here $J$ with no subscript is the infinite-volume limit of the fixed four-spin expression.

Take a large free cube $D$ with $A=G_D$, $H=A(U,U)$ and write $q_D(v,T)$ for the probability that two vacua on $D$ connect $v$ to $T$. Choose $x,y$ with probability $U_x U_y A(x,y)/H$ and draw **one** current with sources $xy$. Let $T$ be its component of $x$, keeping the mark if $x=y$. We have
$$
 \frac{2J_D(U,U,U,U)}{3H}
 \le\mathbb E[H-G_{D-T}(U,U)],\qquad
 \mathbb E q_D(v,T)\le 2 A(U,v)^2/H . \tag{12}
$$
For the first inequality fix four labels. For a pairing $1j\mid kl$, expose the component of 1 in a single $1j$ current. Multiplying its mass by $G_{D-T}(k,l)$ inserts sources $kl$ in the exterior. This counts just those single four-source currents whose component of 1 contains exactly labels $1,j$. The three events are disjoint, also for repeated marks. Subtract their total mass, bounded above by the four-spin moment, from the sum of pair products and average all four labels independently with law $U$. For the second inequality, condition on $T$. The exterior is a vacuum on $D-T$. Add a fresh vacuum on $D$. In the union a visit from $v$ to $T$ tests only the exterior and the new vacuum. By (10) with $D_0=D-T$ (deleted sites isolated), $D_1=D$, its conditional probability is at least $q_D(v,T)/2$, trivially so also on $T$. Its unconditional probability is $A(U,v)^2/H$ by (7).

Fix $L>2R$ before exhausting $D$. We can replace $T$ by $(T\cap Q_L)\cup\partial Q_L$ to upper-bound the loss in (12). Indeed deleting the extra surface can only increase the loss, after which everything beyond it is irrelevant. By (3), the surface term is $O(A_L)$, uniformly for all sufficiently large $D$ at fixed $L,R$, as in §2. For $S=T\cap Q_L$ we claim
$$
 p_S(U)^2\le \frac C{B_R}\sum_{v\in Q_{L+R}} h_v^2 q_D(v,T). \tag{13}
$$
For a nonnegative predictor $\lambda$ on $S$ and the two-vacuum component $C_v$ let $Z_v=\sum_{z\in C_v\cap Q_R(v)}\lambda_z$. In this fixed region choose $D$ large enough that $A(v,z)\ge G(v-z)/2$ for all relevant pairs. As $h_v\asymp h_z$ when $|v-z|\le R$, (7) gives
$$
 \sum_v h_v\mathbb E Z_v
 =\sum_z\lambda_z\sum_{v\in Q_R(z)}h_v A(v,z)^2
 \ge c B_R A(U,\lambda).
$$
Using (8) with coincident source marks $v,v$, and discarding the subtracted square, gives
$$
 \sum_v\mathbb E Z_v^2\le
 2\sum_{z,w}\lambda_z\lambda_w A(z,w)
 \sum_{v\in Q_R(z)\cap Q_R(w)} A(v,z)A(v,w)
 \le 2 B_R A(\lambda,\lambda).
$$
The last step is Cauchy–Schwarz and $A\le G$. Since $Z_v=0$ on a miss, Cauchy–Schwarz over probability and $v$ proves (13). All constants are independent of $L,R$ once $D$ is sufficiently large.

Average (13) and the surface cost, apply (12) and multiply by $H$. We get
$$
 J_D(U,U,U,U)\le C H A_L+\frac{C}{B_R}\sum_{v\in Q_{L+R}} h_v^4 .
$$
First take $D$ to the lattice with $R,L$ fixed, then $L\to\infty$. This proves (11) entirely with finite-current probabilities.

## 5. Two bounds uniform under deletion

**Monotonicity of $J$.** Here is the comparison with the fourth cumulant at the original couplings. For two independent spin samples $X,X'$ on $D$ write $\Sigma=X+X'$. With $C$ the marked component in the $ua,0$ law, let $D'=D-C$. Then for any function $F$,
$$
 \tfrac12\mathbb E[(X_u-X'_u)(X_a-X'_a)F(\Sigma)]
 =A(u,a)\mathbb E^{ua,0}\!\left[\mathbb E_{D'}F(\Sigma)\right]. \tag{14}
$$
The inner expectation uses two independent samples on $D'$ extended by zero. To see this set $s=\Sigma/2$, $t=(X-X')/2$. Exactly one of $s_i,t_i$ is a sign at each site. Expand the interactions $2K_{ij}(s_i s_j+t_i t_j)$ with the insertion $2t_u t_a$. The $t$-component at $u$ contains $a$ by parity and has zero $s$ everywhere, including for an isolated coincident mark. For fixed counts on this component, with total $m$ edge copies, the weight against uniform independent spins is $2^{1+m-|C|}\prod K_e^{n_e}/n_e!$. Indeed each site pays $1/2$ to choose $t$ and each copy gives a factor two. This is also the two-current weight, since there are $2^{m-|C|+1}$ allocations with prescribed parities on a connected graph, by choosing all copies outside a spanning tree freely and solving on its tree edges. Exterior weights are unrestricted two-spin partitions with the test $F$. Division by $Z_D^2$ proves (14).

Let $\Phi_D(h)=\mathbb E_D e^{h\cdot\sigma}$ and $m_D(v;h)=\partial_{h_v}\log\Phi_D(h)$. For the orientations $(u,v)$ of a bond $e=xy$, symmetrizing the field derivative on two samples and applying (14) gives
$$
 \partial_{h_a}\langle\sigma_x\sigma_y\rangle_{D,h}
 =\sum_{(u,v)}
 \frac{\mathbb E[(X_u-X'_u)(X_a-X'_a)\Sigma_v e^{h\cdot\Sigma}]}{4\Phi_D(h)^2}
 =\sum_{(u,v)} A(u,a)\mathbb E^{ua,0}
 \left[m_{D'}(v;h)\left(\frac{\Phi_{D'}(h)}{\Phi_D(h)}\right)^2\right].
$$
At zero the mean has first derivative $G_{D'}$ and third derivative $-2J_{D'}$, and the even squared ratio has Hessian $2(G_{D'}-A)$. Take three further derivatives in $b,c,d$ and multiply by $-1/2$. Since the bond expectation is the derivative of the log partition function in $K_e$, this yields
$$
 \partial_{K_e}J_D(a,b,c,d)=
 \sum_{(u,v)} A(u,a)\mathbb E^{ua,0}\!\left[
 J_{D'}(v,b,c,d)+
 \sum_{\mathrm{cyc}(b,c,d)}G_{D'}(v,b)(A-G_{D'})(c,d)\right]\ge0. \tag{15}
$$
Use (7) and Griffiths for the sign. Adding isolated sites preserves old values and adds only nonnegative entries. Thus finite subgraphs with strengths at most $\beta_c$ satisfy $J_D\le J$ entrywise, with zero entries for deleted marks.

**Escape of a vacuum component.** On any such finite subgraph $D$, two independent vacua satisfy
$$
 \mathbb P_D^{0,0}(C_u\not\subseteq Q_s(u))\le C A_s . \tag{16}
$$
We give the coincident-mark version of Huang's folding argument. Take one of the six coordinate planes $P$ just outside $Q_s(u)$, and denote the reflection of $u$ by $u'$. Include the graph inside a sufficiently large symmetric box with missing bonds of zero strength. Let $L$ contain the original bonds strictly on the side of $u$ and those joining it to $P$. Complete $D$ to a graph $H$ containing $L$ and its exact reflected copy $L'$, topping up opposite-side bonds to $\beta_c$ by parallel edges and retaining the original in-plane bonds as extras. Parallel strengths add by the binomial formula. The visit probability to $P$ cannot decrease under this completion, by the miss comparison in (10) with $T$ the closed opposite half-space including $P$. Apply (10) again with $D_0=L,D_1=H$. It suffices to bound the mixed visit probability for vacua on $L,H$ by $G_H(u,u')$, at a cost of two.

Fold $L'$ onto $L$ and fix the counts on all extra edges of $H$. For every folded edge distinguish copies of the combined counts and color them $X$ (vacuum on $L$), $Y$ ($L$ part of the vacuum on $H$) or $Z$ (reflected $L'$ part). The three strengths agree so allocations at fixed totals have equal weight. Initially $X$ is even and $Y$ is even off $P$. At $P$ only the parity of $Y+Z$ is prescribed after the extras are fixed. This is automatic for compatible totals and even $X$. Off $P$ the parity of $Z$ is determined by the totals and the other colors. The visit is equivalent to $u$ reaching $P$ in $X\cup Y$.

We inject these visiting allocations into those with $X$ even and $Y$ having the single odd site $u$ off $P$. This toggles the parity of $Z$ at the reflected $u'$ and preserves all plane constraints. Fix orderings of the plane and paths. Let $p$ be the first plane vertex reachable from $u$. Switch $X,Y$ on a prescribed path from $u$ to $p$ selected from their union alone. Now $X$ has exactly the two odd vertices $u,p$, so $X$ by itself connects them. Also $Y$ has just $u$ odd off $P$. Freeze $X$ and every edge meeting the union $B$ of the components in $X\cup Y$ of plane sites earlier than $p$. This union misses $u,p$, and all edges leaving it are $Z$.

On the remaining non-$X$ edges, the indicator $y$ of color $Y$ satisfies $D_*y=\mathbf1_u$ modulo two, where $D_*$ is the incidence matrix restricted to sites outside $B\cup P$. No frozen $Y$ edge crosses that cut out of $B$. Add a fixed solution chosen from $D_*,u$ alone to $y$, interchanging $Y,Z$ on those copies. This leaves $Y$ even off the plane and keeps $p$ the first hit, since $X$ still connects $u,p$ and $B$ is unchanged. Switch $X,Y$ again along the prescribed path in their new union. This makes $X$ even and $Y$ odd just at $u$ off $P$. The image identifies $p$ as the first hit. Undo the second switch, reconstruct $B$, $X$ and $D_*$, add the same solution and undo the first switch. This proves injectivity. Summing with the original denominators $Z_L Z_H$ bounds the mixed visit by the mass for a vacuum on $L$ and sources $u,u'$ on $H$, namely $G_H(u,u')$. By (2), (6) and Griffiths this is at most $C A_s$. Sum over the six planes to get (16).

## 6. A reverse bound for a buffered predictor

Set $N=R^3$, $X=\chi_R$, $Y=\mathbf1_{Q_{LR}}$, $Y_+=\mathbf1_{Q_{(L+1)R}}$ for fixed integer $L\ge1$ and define
$$
 \delta_R=J(Y_+,Y_+,Y_+,Y_+)/(NX)^2 .
$$
Take $0\le f\le Y$, $|b|\le Y$, and a set $T\subset Q_{LR}$ containing $Q_s(l)$ for every $l$ in the support of $b$, $1\le s\le R$. We claim
$$
 G_{-T}(f,f)\le G(f-b,f-b)+
 C_L X\|b\|_1(\delta_R A_s/A_R)^{1/4}. \tag{17}
$$
Here $G_{-T}$ is the free-limit pair after deletion. In a large finite cube $D$ take the lower envelope over all $B\subseteq T$ of $G_{D-B}(f-tb,f-tb)$ for $0\le t\le1$. At a minimizer write $H=D-B$, $A=G_H$ and $w=f-tb$. For $l$ in the support of $b$ which survives, erase its component in two vacua on $H$. If the component stays in $T$, then $\Delta(w,w)\le0$ by minimality. Otherwise $\Delta(w,w)\le4\Delta(Y,Y)$ by entrywise positivity. From (9), (16) and Cauchy–Schwarz,
$$
 (Aw)_l^2\le C\{A_s A(l,Y)J_H(l,Y,Y,Y)\}^{1/2}
 \le C_L\{A_s N X^3\delta_R\}^{1/2}.
$$
Indeed $A(l,Y)\le C_L X$ by (2). By (15) replace $J_H$ by $J$, then translate all four entries by each vector in $Q_R$. There are at least $N$ distinct first entries, all within $Y_+$, and the translated tests are bounded by $Y_+$. Positivity gives $N J_H(l,Y,Y,Y)\le J(Y_+,Y_+,Y_+,Y_+)$. Deleted sites have zero row. Consequently $|(Aw)_l|\le C_L X(\delta_R A_s/A_R)^{1/4}$. The envelope is the minimum of finitely many quadratics with derivative $-2\sum_l b_l(Aw)_l$ wherever differentiable. Its value at zero is $G_{D-T}(f,f)$ by Griffiths, and at one it is at most $G_D(f-b,f-b)$. Integrate and exhaust to get (17).

## 7. Subsequential pair limits are radial

In this section use Euclidean length $\|x\|_2$ for continuum points. Along any sequence $R\to\infty$ we can pass to a subsequence so that
$$
 G(\lfloor Rx\rfloor)/A_R\ \longrightarrow\ K(x)
 \quad\text{locally uniformly on }\mathbb R^3\setminus\{0\}.
 \tag{18}
$$
The limit is positive and continuous there. To justify compactness and the required analytic continuations, let $w$ be a signed coordinate unit vector or a signed face diagonal of length $\sqrt2$. Reflection $\theta$ in $z\cdot w=0$ gives the nonnegative form $\langle\overline{\theta F}H\rangle$ on observables in the closed positive half-space. Condition on the plane in symmetric free boxes, then exhaust. Translation of observables by $w$ gives a symmetric positive contraction $T$ on the completed quotient. Symmetry follows by invariance. Positivity follows by reflection in the plane $z\cdot w=-\|w\|_2^2/2$, a site plane for a diagonal. For an axis it is a bond plane, where expanding crossing factors as $\cosh K_e(1+\tanh K_e\,\sigma_i\sigma_{\theta' i})$ gives a sum of squares for the shifted reflection $\theta'$. Contractivity follows by iterating $\|T^n F\|^2\le\|F\|\|T^{2n}F\|$ since all these reflected norms are bounded by the ordinary $L^2$ norm. This also preserves the null space.

If $|z|=m$ and $|z\cdot w|\ge c m$, then
$$
 |G(z+w)-G(z)|\le C_c A_m/m . \tag{19}
$$
Orient and translate to make the projection positive. Translate both spins by $-q$ with $q\cdot w=\lfloor z\cdot w/2\rfloor$. In the reflected form they now correspond to sites $-\theta q$ and $z-q$. Pull the latter back by $k w$ with $k=\lfloor c m/10\rfloor$ so both depths remain comparable to $m$. Their squared reflected norms are at most $C_c A_m$ by (2) and (6), and the operator $T^k(T-I)$ has norm at most $C/(1+k)$ by the spectral theorem. Bounded $m$ are absorbed into the constant. Any short-projection unit step $e_i$ with $|z_i|<m/3$ is the difference of $e_i+e_j$ and $e_j$ with $|z_j|=m$. This proves (19) for all unit steps. By interpolation, (2), (6) and (19) give (18) and, for $t=\|x\|_2$,
$$
 0<K(x)\le C
 \begin{cases}
 t^{-2+\eta},&0<t\le1,\\
 t^{-1},&t\ge1 .
 \end{cases} \tag{20}
$$
Moreover the measures $\chi_R^{-1}\sum_z G(z)\delta_{z/R}$ converge vaguely to $K(x)\,dx$ since the mass at distances at most $aR$ has limsup at most $C a^{1+\eta}$ by (6). In particular $[-1,1]^3$ has mass one.

**Complex time.** For any fixed transverse vector $b\perp w$, $K(t w/\|w\|_2+b)$ extends holomorphically to $\Re t>0$ with modulus bounded by $C(1+(\Re t)^{-2})$, uniformly in $b$. Approximate $Rb$ by a lattice point $b_R$ on the plane, with error bounded independently of $R$. The spectral calculus gives
$$
 A_R^{-1}(\sigma_0,T^{Rt/\|w\|_2}\sigma_{b_R})
$$
in the reflected inner product, with zero spectral value assigned zero. For $u=\Re t>0$ split the real power equally at the two ends and use Cauchy–Schwarz. Each squared norm before normalization is at most $G(\lfloor Ru/\|w\|_2\rfloor w)$ by spectral monotonicity. Equations (2) and (6) give the claimed bound, including a zero step since $A_R^{-1}\le C R^2$. Normal families and the real values on grids $t=n\|w\|_2/R$ identify the extension by (18). The same reasoning, or normal families and uniqueness applied to varying transverse vectors, gives continuity in $b$ on compact subsets of the half-plane.

**Radiality.** In any coordinate two-plane write $e_\theta$ for its unit vector at angle $\theta$, with $e$ a perpendicular unit axis. Fix $y\in\mathbb R$, $r,\lambda>0$. Average
$$
 F(\theta)=\sqrt{\lambda/\pi}\int_{\mathbb R}
 e^{-\lambda l^2}K(r e^l e_\theta+y e)\,dl .
$$
Near each real angle choose $\gamma\in(\pi/4)\mathbb Z$ so $s=\theta-\gamma$ is strictly between $0$ and $\pi/2$, a fixed distance from both endpoints. Write $K_\gamma(t,x)=K(t e_\gamma+x e_{\gamma+\pi/2}+y e)$. Substituting $e^v=r e^l\sin s$ gives an extension on the vertical strip with this real-angle range, by integrating
$$
 \sqrt{\lambda/\pi}\exp\!\left[-\lambda(v-\log(r\sin s))^2\right]\,
 K_\gamma(e^v\cot s,e^v)\,dv,\qquad s=z-\gamma .
$$
Indeed $\Re\sin s>0$ and $\Re\cot s=\sin(2\Re s)/(2|\sin s|^2)>0$. With $a=v-\log(r|\sin s|)$, the absolute Gaussian is bounded by $C_\lambda e^{-\lambda a^2}$ using the principal logarithm, and $\Re(e^v\cot s)\ge c r e^{a-|\Im z|}$. Thus the integral is holomorphic with $|F(z)|\le C_{r,\lambda} e^{2|\Im z|}$. The strips agree on real overlaps. This gives an entire function of period $\pi/2$ by cubic symmetry. Shifting the integration contour for any nonzero Fourier mode $4n$ to height of the appropriate sign kills that coefficient, since $4|n|>2$. Hence $F$ is constant. Let $\lambda\to\infty$ using continuity and (20) for the tails. This gives invariance under rotations in each coordinate two-plane, so $K(x)=k(\|x\|_2)$.

## 8. What a failure of the bubble bound would imply

Suppose along a sequence $R\to\infty$ that $B_R/M_R\to\infty$. Then $\delta_R\to0$ in (17) for every fixed $L$. Indeed apply (11) at radius $(L+1)R$, use $B_{(L+1)R}\ge B_R$, $A_{(L+1)R}\le C_L A_R$, and multiply by the fourth power of the volume of that cube. This gives $\delta_R\le C_L M_R/B_R$. Pass to a subsequence as in §7.

Write $\omega$ for uniform probability on the Euclidean unit sphere. With radii $s,t>0$,
$$
 B_s^*(t)=\int k(\|te_1-sn\|_2)\,d\omega(n)
 =\frac{1}{2st}\int_{|t-s|}^{t+s} u k(u)\,du,\qquad c_r=B_r^*(r)>0 .
$$
Here the first coordinate of $n$ is uniform on $[-1,1]$. By (20), $u k(u)$ is locally integrable at zero, so this formula is jointly continuous for positive radii. For smooth compactly supported radial tests $f,g$ let $f_R(z)=f(z/R)$ and
$$
 P f(t)=\int f(x)k(\|x-te_1\|_2)\,dx,\qquad
 (f,g)_K=\int f(x)P g(\|x\|_2)\,dx .
$$
Vague convergence in §7 gives
$$
 G(f_R,l)/X=P f(\|l\|_2/R)+o(1),\qquad
 G(f_R,g_R)/(NX)\longrightarrow(f,g)_K .
$$
The first convergence is uniform for $l/R$ on compact sets by compactness of that family of translates in the uniform norm, and the second is a Riemann sum.

Fix $r>0$, $0<h<\min(1,r/4)$, and delete $T=\{z:|\|z\|_2/R-r|<h\}$. For any nonnegative test $f$ as above the loss satisfies
$$
 \lim_{h\downarrow0}\limsup_{R\to\infty}
 \left|\frac{G(f_R,f_R)-G_{-T}(f_R,f_R)}{NX}
 -\frac{P f(r)^2}{c_r}\right|=0 . \tag{21}
$$
To see this, take a smooth nonnegative radial density $b$ of integral one supported within $h/2$ of radius $r$. Let $m,M$ be the minimum and maximum on $T$ of $G(f_R,l)/G(b_R,l)$. The function $P b(t)$ averages $B_s^*(t)$ over radii within $h/2$ of $r$. By joint continuity, both $m,M$ tend to $P f(r)/c_r$ and $G(b_R,b_R)/(NX)$ tends to $c_r$ in the sense of the successive absolute errors in (21). The upper bound follows from (3), because for each nonnegative predictor on $T$,
$$
 G(f_R,\lambda)\le M G(b_R,\lambda)\le M\sqrt{G(b_R,b_R)G(\lambda,\lambda)} .
$$
For the other direction (17) with predictor $m b_R$ gives a loss of at least $m^2G(b_R,b_R)-o(NX)$, using $G(f_R,b_R)\ge m G(b_R,b_R)$. For fixed $h$ both tests can be scaled by a fixed common constant to meet the size bounds, $L$ can be fixed, the buffer $s=\lfloor hR/5\rfloor$ works, $A_s/A_R=O_h(1)$ and $\|m b_R\|_1=O_h(N)$. Therefore the error indeed vanishes for each fixed $h$ as $R\to\infty$.

Take nonnegative radial tests $f,g$ supported strictly inside and outside the sphere, respectively. For all small $h$ and large $R$, the deleted cross term vanishes by separation. Subtract (21) for $f,g$ from the formula for $f+g$ to obtain $(f,g)_K=P f(r)P g(r)/c_r$. Approximate a unit mass at the origin and the uniform probability on a sphere of radius $t>r$, respectively. The arguments stay a positive distance apart, so continuity gives
$$
 k(t)=k(r) B_r^*(t)/c_r .
$$
For $t\ge4r$, $k(t\pm a)/k(t)=1+O(r/t)$ uniformly for $0\le a\le r$. This follows by summing (19) along the positive axis, using (6) to divide by the pair at $tR$, then taking (18). Thus $B_r^*(t)/k(t)\to1$ as $t\to\infty$, giving $k(r)=c_r$. It follows that $w(t)=t k(t)$ satisfies
$$
 2r\, w(t)=\int_{t-r}^{t+r}w(u)\,du\qquad(0<r<t).
$$
Differentiating in $r$ gives the midpoint equation. Continuity makes $w$ affine and (20) bounds it at infinity. Hence $k(t)=c/t$, $c>0$.

## 9. Closing the scale estimate

The measure with density $c/\|x\|_2$ gives $[-1/2,1/2]^3$ exactly one fourth of the mass of $[-1,1]^3$, with no boundary mass. Consequently on the selected subsequence $\chi_{R/2}/\chi_R\to1/4$ and $M_{R/2}/M_R\to1/2$. This holds on **every** sequence with $B_R/M_R\to\infty$, since every subsequence has such a further subsequence.

On dyadic radii let $D_R=B_R/M_R$. By (2), (6) the outer dyadic shell contributes between $c M_R$ and $C M_R$ to $B_R$. For all sufficiently large values of $D_R$ the ratio $M_{R/2}/M_R$ is at most $3/4$, by the preceding sequential conclusion. Thus either $D_R$ is bounded by a fixed threshold or $D_R\le C+(3/4)D_{R/2}$. Iteration gives $B_R\asymp M_R$ for all dyadic $R$, then all radii by (2) and monotonicity of $B,\chi$. Finally $B_{R/2}\le(1-c)B_R$ by the same shell lower bound, so $M_L/M_r\ge c(L/r)^{2\epsilon}$ for some $\epsilon>0$ by dyadic iteration. Using $M_R=\chi_R^2/R^3$ proves (1). The argument requires neither the existence of a critical exponent nor uniqueness of a scaling limit.
