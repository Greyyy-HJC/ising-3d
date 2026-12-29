# Arbitrarily high visit moments for smeared double currents and near-linear four-point transport

**3D Ising P3 · PC-90693 · proposed extension of [#13267](https://github.com/OpenRSI-Foundation/physics-commons/issues/13267).**

## 1. Result and scope

The two transports of a local fourth-cumulant lower bound $\delta$ in [Xiao Huang #8961, Proposition 7.6](https://github.com/xiaohuang-6/ising-3d-p3-sharp-separation/blob/faf54a3ec7bfa50e8196713a8b0cd43fdbd6f2f2/proof.md), denoted H, previously cost a power $4$. The three-visit estimate in #13267 reduces this to $9/4$. Here for **any odd integer $n\ge3$** we obtain power $(n/(n-1))^2$, with a constant depending on $n$. Keeping track of that constant gives a uniform transport bound of order
$$
 \frac{\delta}{(1+\log(1/\delta))^{59}}\qquad (0<\delta\le1),
$$
as shown at the end of Section 4. This is a statement about **smeared** moments under the specified spatial estimates. No new pointwise tree estimate for four or more visits is required.

The input from H consists of the subcritical spatial estimates, slow-growth implication, thermodynamic facts and separate Lee–Yang stability theorem identified below. Under those inputs, using $n=1001$ gives
$$
 \liminf_{\beta\uparrow\beta_c}\frac{\chi\chi_6}{\chi_4^2}
 \ge4+10^{-2\,790\,100},\qquad
 \limsup_{\beta\uparrow\beta_c}\frac{\theta^2D_4}{6\chi}
 \le\frac{\pi^2}{12}-10^{-2\,790\,100}.
$$
Use unit nearest-neighbor couplings on $\mathbb Z^3$, field $h_{\rm ext}\sum_x\sigma_x$, free-box limit first at fixed $0<\beta<\beta_c$, pressure derivatives $\chi_j=p^{(j)}(0)$ in this field, $\chi=\chi_2$, $D_4=-\chi_4$ and Lee–Yang edge $\theta$ in the same units. These are small explicit separations. They give no accurate estimates of the physical ratios or critical exponents. The upstream estimates have not been independently proved here.

## 2. Two finite lemmas

On a finite zero-field Ising ferromagnet let $G(a,b)=\langle\sigma_a\sigma_b\rangle$ and $J=-U_4/2$, half the three Wick products minus half the four-spin moment. Use multilinearity for weighted arguments. For probability weights $P,Q$ let
$$
 \mu_{P,Q}[F]=\sum_{a,b}P(a)Q(b)G(a,b)\mathbb E^{ab,\varnothing}F .
$$
In the expectation use independent currents of sources $ab,\varnothing$ and let $C$ be the component of $a,b$ in their occupied union. Sources are lists reduced modulo two. For $a=b$ take the component of that vertex, possibly a singleton. Terms with $G(a,b)=0$ are zero. Put $I_u=\mathbf1_{u\in C}$.

**Odd visits.** For odd $n$ and marks $u_1,\ldots,u_n$ in a set where $G(P,\cdot)\le p$, $G(Q,\cdot)\le q$, suppose $G(u_i,u_j)\le g$ for $i\ne j$. Then
$$
 \mu_{P,Q}\left[\prod_j I_{u_j}\right]\le (n!!)^2pq\,g^{n-1}. \tag{1}
$$
In particular $\mu_{P,Q}[I_u]\le pq$ by the $n=1$ case.

Indeed write $X$ for the list of marks. At fixed labelled total current the number of splits of the two colors with prescribed sources is the same for all feasible assignments, by toggling the symmetric difference with fixed representatives. If all marks belong to $C$, the split $aX,bX$ is feasible, since the source count in every component is even and $n$ is odd. Dropping the visit restrictions gives the upper bound $\langle\sigma_a\sigma_X\rangle\langle\sigma_b\sigma_X\rangle$ at each $a,b$. Here the current weights are $\prod_e K_e^{n_e}/n_e!$, and at fixed totals the split counts supply the binomial factors. The Wick bound follows by pairing the first occurrence in an even list with any connected partner in the union of its current and a vacuum, switching this pair to the vacuum, and summing over possible partners. Such a partner exists by parity. The length-zero switch covers coincidences. Induction gives the sum over pairings. Averaging each factor separately now gives (1).

We will also use
$$
 \mu_{P,Q}[I_u I_v]\le 2pq\,G(u,v). \tag{2}
$$
This is the two-visit bound of [Tzu Chen Huang, §2.2, (10)](https://hexagonmath.org/pdf/2612.01421v1#page=5). For a direct proof, let $G'$ be the correlation after deleting the marked component, zero if either argument is deleted. Conditioning on that component leaves two independent vacua outside. Switching on $u\leftrightarrow v$ thus gives $G(a,b)\mathbb E[I_uI_v+(G'_{uv})^2]=G_{uv}\langle\sigma_a\sigma_b\sigma_u\sigma_v\rangle$. Also $G(a,b)\mathbb E[G_{uv}-G'_{uv}]=J(a,b,u,v)$ by the usual two-pair disconnection identity. Substitution gives (2) with a nonpositive remainder $-\mu[(G_{uv}-G'_{uv})^2]$.

**Geometric moment lemma.** Fix an integer $n\ge2$. Let $Y_x\ge0$ on a common finite measure space $(\Omega,\nu)$, indexed by a cube of $L^3$ lattice points, and zero outside. Let $0<\gamma<3$, $a\ge1$, $A,B>0$. Suppose
$$
 \nu[Y_x^n]\le B[A(L/a)^\gamma]^{n-1},\qquad
 \nu\left[\prod_{j=1}^nY_{x_j}\right]\le B[A(L/d)^\gamma]^{n-1}
 \quad\text{if }d=\min_{i\ne j}|x_i-x_j|_\infty>a .
$$
Choose an integer $D_0>6$ with
$$
 n^{2n}D_0^3(6/D_0)^{3+(3-\gamma)(n-1)}\le1/2. \tag{3}
$$
Then
$$
 \nu\left[\left(L^{-3}\sum_x Y_x\right)^n\right]
 \le4 B[A D_0^\gamma]^{n-1}. \tag{4}
$$

To prove this, for every lattice cube of side length $l$ (number of sites per side), bound the $n$th moment of its sum $Y$ by
$$
 4B(A L^\gamma D_0^\gamma)^{n-1}l^{3+(3-\gamma)(n-1)} .
$$
For $l\le D_0a$ the diagonal bound and Jensen give this directly. Otherwise set $b=l/D_0$, and partition into at most $D_0^3$ cells of side at most $\lceil b\rceil$. For each cell choose a lattice cube $E$ of side $3\lceil b\rceil\le6b$ containing its closed $b$-neighborhood. Use the following deterministic alternatives on each sample with $Y>0$.

* If some $E$ contains mass at least $Y/n^2$, bound $Y^n$ there by $n^{2n}\sum_E(\sum_{x\in E}Y_x)^n$. By induction this costs at most half the target, by (3). Enlarged cubes may extend beyond the cube being estimated.
* Otherwise sample $n$ sites independently with probabilities $Y_x/Y$ in the original cube. Each pair has probability at most $1/n^2$ of distance at most $b$. A union bound gives probability greater than $1/2$ of pairwise distances greater than $b$. Therefore $Y^n$ is bounded by twice the sum of products over those separated ordered tuples. Integrating and using the second hypothesis costs at most $2l^{3n}B[A(L/b)^\gamma]^{n-1}$, exactly half the target.

This proves the induction. We will use $n=1001$ and $D_0=10^{112}$, which meet (3) for both $\gamma=2$ and $\gamma=47/16$. Only positivity and the strict inequality $\gamma<3$ are needed for the induction. The integer $D_0$ can be chosen separately for every fixed $n$.

## 3. Transport and spatial inputs

We recall the transport from [#13267](https://github.com/OpenRSI-Foundation/physics-commons/issues/13267), extended to any integer $p_0\ge2$. For endpoint probabilities $P_i$ and nonnegative test $b(u,v)$ let
$$
 S=\sum_{u,v} b(u,v)G(P_1,u)G(P_4,v)J(P_2,u,P_3,v).
$$
Under $\mu_{ij}\otimes\mu_{kl}$, abbreviating $\mu_{ij}=\mu_{P_i,P_j}$, let $Z=\sum_{u\in C_1,v\in C_2} b(u,v)$. Then
$$
 S^{p_0}\le (2J(P_1,P_2,P_3,P_4))^{p_0-1}
 \sum_{ij|kl=12|34,13|24}(\mu_{ij}\otimes\mu_{kl})[Z^{p_0}]. \tag{5}
$$

For completeness use the fixed-total four-color inequality of [Tzu Chen Huang, §3](https://hexagonmath.org/pdf/2612.01421v1) or H, Proposition 5.1. At four distinct marks $x_i$, let $R_j$ count colorings for pairing $j$ with two vacuum colors, and let $T$ count colorings with the four marks connected in the two source colors. Then $T$ is common and $\min(R_0,R_1)\le2T$. At a fixed labelled total, count colorings with respective sources $x_1u,x_2u,x_3v,x_4v$ and $u,v$ connected in colors two and three. Switching that path allows either pairing. Switching within each pair of colors gives a paired source and a vacuum with the prescribed visit. Dropping the connection constraint and summing against $b$ costs at most the sum of $Z$ over colorings of either pairing. For the smaller count apply Hölder, obtaining $(2T)^{1-1/p_0}$ times the $p_0$th root of the sum of $Z^{p_0}$ over both pairings. Sum over totals and endpoints by Hölder once more to obtain (5). For repeated endpoints one can first work at each fixed endpoint tuple and attach four distinct auxiliary leaves of equal positive coupling. Restrict components to old sites. Each endpoint contributes the same $\tanh K$ factor on both sides before taking powers, since a source leaf forces odd parity and otherwise even parity. The leaf factors cancel. The final endpoint averaging uses Hölder as above.

Write $\Lambda_r=\{|x|_\infty\le r\}$, $X_r=\sum_{\Lambda_r}G(0,x)$, $g_r=X_r/r^3$, and $\pi_r$ for uniform probability on $\Lambda_r$. For $1/6\le\beta<\beta_c$ we use these inputs from H.

* Lemma 3.1, Proposition 3.5 and Corollary 4.4 give $G(0,x)\le X_l/l^3$ for $|x|_\infty\ge l\ge1$ integer, and $X_v\le7050(v/u)^2X_u$ for integers $v\ge u\ge1$. For dyadic $r$ with $X_r\le10^{-5}\chi$, $X_l\le10^{22}(l/r)X_r$ for $1\le l\le r$. If $X_{32s}\le10^{-5}\chi$ for dyadic $s$, then $G(0,x)\ge10^{-27}g_s$ at $|x|_1\le32s$.
* Put $D=2^{42}$, $M=2^{158}$, $\alpha=49/32$, $r_0=2^{768223}$, $\delta=10^{-693651}$. By Proposition 7.5, for dyadic $r\ge r_0$ with $X_{Mr}\le10^{-5}\chi$ and $X_{Dr}\le D^\alpha X_r$,
$$
 J(\pi_{5r},\pi_{5r},\pi_{5r},\pi_{5r})\ge1331^{-4}\delta g_r^2.
$$
* By Proposition 2.7, $D_4\ge2|\Lambda_s|^3J(\pi_s,\pi_s,\pi_s,\pi_s)$.

Component arguments apply first in finite free boxes, using infinite-volume upper bounds on correlations by Griffiths monotonicity. After bounding the right sides of (5) uniformly in volume, take limits of the spin correlations. The lower bounds on $G$ and $J$ are used only in the limit.

## 4. Applying the two moment estimates

Take dyadic $s\ge r_0$ with $X_{Ms}\le10^{-5}\chi$. Set $A=\pi_s$, $h=g_s$ and $W=8s e_1+\Lambda_s$. Descend through $s,s/D,\ldots$ while at least $r_0$, stopping at the first $r$ with $X_{Dr}\le D^\alpha X_r$. For $r=s$ the slow-growth implication at $s$ and the summation bound at $5s$ already give $D_4\ge 2\cdot1331^{-4}\delta s^3X_s^2$. Suppose first that $r<s$ is found. Then
$$
 X_l\le D^\alpha(l/s)^\alpha X_s\qquad(r\le l\le s) \tag{6}
$$
by rounding up to a visited scale and using the failed tests above the stopping scale.

**Local moments.** Put $k=g_r$ and let $U_m$ be uniform on $m+\Lambda_{5r}$ for $m\in W$. For any $u$ in one of these small cubes, $10^{-27}h\le G(A,u)\le h$ by the spatial inputs and $r\le s/D$. Also $G(U_m,u)\le X_{10r}/|\Lambda_{5r}|\le10^6 k$ on its own cube. For $1\le d\le r$, two sites separated by at least $d$ have correlation at most $10^{22}k(r/d)^2$. For $d>r$ the bound $k$ suffices. On the small cube of side $L=10r+1$, (1) and (4) with $Y_u=I_u$, $a=1$, $\gamma=2$ therefore give
$$
 \mu_{P,Q}[U_m(C)^n]\le 4(n!!)^2 pq(10^{22}k D_0^2)^{n-1}
 \le10^{252n} pq k^{n-1}. \tag{7}
$$
The diagonal hypothesis holds since $1\le X_1\le10^{22}X_r/r$. Here and below $p,q$ bound the two endpoint rows on the relevant cube. In the numerical bounds we use $n=1001$.

Use (5) with $P_1=P_4=A$, $P_2=P_3=U_m$, $b=U_m\otimes U_m$ and $p_0=n$. Each paired measure in (7) has $p=h$, $q=10^6 k$ in a suitable order. Writing $q_n=n/(n-1)$ gives
$$
 (10^{-68}\delta h^2 k^2)^n
 \le 2^n J(A,U_m,A,U_m)^{n-1}(10^{260n}h k^n)^2,
 \qquad J(A,U_m,A,U_m)\ge10^{-600}\delta^{q_n}h^2. \tag{8}
$$

**Moments over centers.** On $W$ of side $L=2s+1$, let $Y_m=U_m(C_1)U_m(C_2)$ under $\nu=\mu_{A,A}\otimes\mu_{A,A}$. Take $a=20r$, $\gamma=2(3-\alpha)=47/16$ and
$$
 B=10^{520n} h^4,\qquad A_0=10^6D^{2\alpha}h^2 .
$$
We verify (4) with $A_0$ in the role of its parameter $A$. The diagonal estimate follows from (7) twice with $p=q=h$, because $k^2\le D^{2\alpha}h^2(s/r)^\gamma\le A_0(L/a)^\gamma$ by (6). For centers at minimum separation $d>20r$, all points in different small cubes are at distance at least $d/2$. If $d\le s$, the correlation between such points is at most $8D^\alpha h(s/d)^{3-\alpha}$ by (6) and the axial bound at $\lceil d/2\rceil$. For $d>s$ it is at most $8h$. Thus the squared pointwise correlation is at most $A_0(L/d)^\gamma$. Apply (1) to sites sampled independently from these cubes and square the resulting bound, using independence of the two components. This gives the separated hypothesis since $(n!!)^4\le10^{520n}$. Consequently
$$
 \nu\left[\left(|W|^{-1}\sum_{m\in W}Y_m\right)^n\right]
 \le4\cdot10^{520n}h^4(10^6D^{2\alpha}h^2D_0^{47/16})^{n-1}
 \le10^{910n}h^{2n+2}. \tag{9}
$$

Apply (5) again with all four endpoints $A$, $b=|W|^{-1}\sum_m U_m\otimes U_m$ and $p_0=n$. By (8) and the two-point floor, $S\ge10^{-654}\delta^{q_n} h^4$. Hence
$$
 (10^{-654}\delta^{q_n} h^4)^n\le2^n J(A,A,A,A)^{n-1}10^{910n}h^{2n+2}.
$$
It follows that $D_4\ge10^{-1570}\delta^{q_n^2}s^3X_s^2$. For any other fixed odd $n\ge3$, the same derivation gives the power $q_n^2$ with an $n$-dependent constant.

**No stopping scale.** Let $r'$ be the last visited scale, so $r_0\le r'<Dr_0$. The same growth bound (6) holds on $[r',s]$. Use point masses $U_m$ at the centers, with the same averaged $b$, and use $p_0=2$. For $m,m'$ independent uniform on $W$ we have
$$
 \mathbb E G(m,m')^2\le 10^{47} D^{2\alpha}h^2r'. \tag{10}
$$
Indeed at $1\le l=|m-m'|_\infty\le r'$ the linear bound from Corollary 4.4 gives
$$
 G(m,m')\le10^{22}D^\alpha h s^{3-\alpha}(r')^{\alpha-1}l^{-2}.
$$
The same bound with $l=1$ covers coincident marks by $X_1\ge1$. Each radius $l\ge1$ contributes at most $26l^2$ sites. Sum using $\sum_{l\ge1} l^{-2}\le2$ and $s^{3-2\alpha}(r')^{2\alpha-2}\le r'$. At $r'<l\le s$ use $D^\alpha h(s/l)^{3-\alpha}$ and the same shell count. Here $\sum_{l=1}^s l^{2\alpha-4}\le16s^{1/16}$ by integration. For $l>s$ use $h$. This proves (10).

Now $J(A,m,A,m)=G(A,m)^2$ and hence $S\ge10^{-108}h^4$. By (2) and (10) the second moment on the right in either pairing is at most $4 h^4\mathbb E G(m,m')^2$. Thus $J(A,A,A,A)\ge10^{-310} h^2/r'$, using $D^{2\alpha}<10^{43}$.

In all three cases,
$$
 D_4\ge d_* s^3 X_s^2,\qquad d_*=10^{-697000}. \tag{11}
$$
Indeed $1570+693651(1001/1000)^2<697000$, and $310+(768223+42)/3<697000$ since $2^3<10$.

### Uniform dependence on the local lower bound

Keep all spatial inputs and scale thresholds fixed. Suppose the slow-growth implication in Section 3 holds with any $0<\delta\le1$ in place of its numerical value. There exists a constant $c_0>0$ independent of $s,\beta,\delta$ such that
$$
 D_4\ge c_0\,\frac{\delta}{(1+\log(1/\delta))^{59}}\,s^3X_s^2. \tag{12}
$$
Only the intermediate stop needs work, since $r'<Dr_0$ in the no-stop case. Here we optimize the dependence on $\delta$, allowing the absolute constant to be very small.

In the geometric lemma, replace the dense threshold $Y/n^2$ by $Y/(2n)$. In the dispersed case sample the sites successively. Whatever the first $j<n$ draws, the probability of avoiding their closed $b$-neighborhoods is at least $1-j/(2n)\ge1/2$. The probability of complete separation is therefore at least $2^{1-n}$. The induction now works with $(2n)^n$ in place of $n^{2n}$ in (3), and $2^n$ in place of $4$ in (4) and the inductive target. Choose
$$
 D_0=(10^4 n)^{1/(3-\gamma)}
$$
for each application separately. The two exponents are $1$ and $16$, so these are integers. The new left side of (3) is at most $432n(12/10^4)^{n-1}<1/2$ for $n\ge3$.

Below $C$ may increase between inequalities and is independent of $n,\beta,s,\delta$. Since $(n!!)^2\le n^{n+1}\le(2n)^n$, the modified local bound in (7) costs at most $(C n^3)^n$ in place of $10^{252n}$. Indeed $D_0^2=(10^4n)^2$ in that application. The first transport thus gives
$$
 J(A,U_m,A,U_m)\ge C^{-1} n^{-6q_n}\delta^{q_n} h^2.
$$
For the centers the diagonal and separated moment hypotheses hold with $B=(C n^6)^n h^4$ by the local estimate twice and (1) twice, respectively. Here $D_0^\gamma=(10^4n)^{47}$. The last bound in (9) becomes $(C n^{53})^n h^{2n+2}$. Using (5) gives
$$
 J(A,A,A,A)\ge C^{-1} n^{-6q_n^2-53q_n}\delta^{q_n^2} h^2 .
$$
Since $6q_n^2+53q_n=59+65/(n-1)+6/(n-1)^2$ and $n^{1/(n-1)}\le2$, the power of $n$ here is at least a fixed multiple of $n^{-59}$. Take the least odd $n\ge3+\log(1/\delta)$. Then $(q_n^2-1)\log(1/\delta)\le3$ and $n\le5+\log(1/\delta)$. The summation bound for $D_4$ gives (12).

## 5. Conditional consequence for the magnetic ratios

Take $C_*=7050$, $e=10^{-5}/(4C_*^2 M^2)$, $R=(D_4/\chi^2)^{1/3}$, $c=10^{-465000}$. As $\chi\to\infty$ by H, Lemma 2.3, the first dyadic $s$ with $X_s\ge e\chi$ tends to infinity, and $X_{Ms}<10^{-5}\chi$ by the integer growth bound in Section 3 at $s/2$. Hence $R\ge(d_*e^2)^{1/3}s$. For $0<b\le1$ with $bR\ge1$, use monotonicity if $bR\ge s$ and otherwise the integer growth bound at $\lfloor bR\rfloor\ge bR/2$ to obtain
$$
 X_{bR}/\chi\ge b^2\min\{e,(d_*e^2)^{2/3} e/(4C_*)\}\ge c b^2 .
$$
Here $e>10^{-112}$, $4C_*<10^5$, and $3\cdot465000\ge2\cdot697000+7\cdot112+15$. For $b=c/350$ eventually $bR\ge100$. Invoking H, Theorem 1.3 gives both claimed gaps uniformly bounded below by
$$
 4\cdot10^{-14} c^6/(\log(1/c)+6)>10^{-2\,790\,100}.
$$
All numerical exponents are conservative. This application depends on the specified external estimates. The finite geometric lemma and the odd-visit count do not use them.
