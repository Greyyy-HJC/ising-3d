# Plus-boundary magnetization from the bubble bound

**Scope and credit.** We give the one-arm argument of [Li, Mei and Xia, §§3–5 and Appendix A.5](https://arxiv.org/pdf/2612.27027v2) (LMX), including the finite four-colour inequality of [T. C. Huang, §2.2](https://hexagonmath.org/pdf/2612.02399v2#page=16). The argument, including the comparison of a surface cost to a volume cost, is theirs. We use a finite-scale version of the field estimate and the bubble bound throughout. The only scale estimates needed are the pair and bubble bounds in the companion bubble note. We include the finite counts so that no result of either preprint is needed as a black box.

Use the critical pairs $G$, $g(r)=G(re_1)$, $Q_r=[-r,r]^3\cap\mathbb Z^3$ and $|z|=\|z\|_\infty$. For $1\le r\le R$, the inputs from (1) of the bubble note are
$$
 G(z)\asymp g(|z|)\quad(z\ne0),\qquad
 cR/r\le g(r)/g(R)\le C(R/r)^{3/2},\qquad
 \sum_{Q_r}G(z)^2\le C r^3g(r)^2.
 \tag{A1}
$$
In particular $\sum_{Q_r}G(z)\le C r^3g(r)$, also by Cauchy–Schwarz. Let $\pi(L)$ be the central spin mean with all external neighbors of $Q_L$ fixed to plus. We prove
$$
 \pi(L)\le C\sqrt{g(L)}. \tag{A2}
$$

We record the finite-range scope for later use. The same conclusion with the same reference function $g$ holds up to $L\le N$ for translation-invariant positive nearest-neighbor couplings whose infinite-volume **free** pairs are comparable to $G$ up to distance $4N$. Constants may depend on the comparison constants. In this version assume also $\pi(L_0)$ sufficiently small at a fixed scale $L_0$, as will be specified below. This follows uniformly for couplings converging to the critical isotropic point, by continuity in a fixed plus box and critical uniqueness. No information on the perturbed pairs at distances larger than $4N$ is required. Denote the free reference law at the couplings under consideration by $\mu^f$.

## 1. Four colours at fixed total

Throughout this section work on a finite ferromagnetic graph at zero field. Denote its pair matrix by $A$ and minus half the fourth cumulant by $J$, as in (7)–(8) of the bubble note. Use a fixed labelled multigraph $M$ of edge copies with boundary the parity of four labels $x_1,\dots,x_4$, allowing repetitions. A colouring divides the copies among four currents. Write $L$ for the count with all labels in the first colour. For a pairing $\pi$ let $R_\pi$ be the count with the pair including the first label in colour one and the other pair in colour two. All unmentioned colours have empty boundary. Let $T$ count those latter colourings with the labels connected in the union of the two source colours. Fixing the two vacuum colours and using the switching count in the bubble note gives
$$
 T\text{ independent of }\pi,\qquad R_\pi\ge T,\qquad
 L=\sum_\pi R_\pi-2T .
$$
Indeed each remaining connected component has an even number of labels, and either all pairings are feasible or just one is.

We need $R_\pi R_\rho\le T(R_\pi+R_\rho)$ for distinct pairings. Here is Huang's proof of the underlying inequality $L^2\le\sum_\pi R_\pi^2$. Use colour group $F=\mathbb F_2^2$, $q(p)=p_1p_2$, $J_0p=(p_2,p_1)$ and
$$
 O_{ip}=\tfrac12(-1)^{q(i)+i\cdot p}.
$$
At each vertex sample independent fair signs $s_p,t_p$ for $p\in F$, independently across vertices, and put $\phi_{h,i}=\sum_p O_{ip}s_p t_{p+h}$.

Every monomial in these sixteen variables at one vertex has nonnegative mean. Indeed write
$$
 s_p=(-1)^{a q(p)+u\cdot p+c},\qquad
 t_p=(-1)^{b q(p)+v\cdot p+d}.
$$
The coefficients are independent uniform bits or pairs of bits, since $1,p_1,p_2,p_1p_2$ form a basis of the functions on $F$. Put $\ell=u+v$. For $a=b$ the only nonzero entries have $i=\ell+bJ_0h$, and are $2(-1)^{(v+b\ell)\cdot h+c+d+q(\ell)}$. Conditional on $a,b,\ell$ the linear and constant coefficients of this sign are uniform independent. For $a\ne b$, the identity $\frac12\sum_p(-1)^{q(p)+w\cdot p}=(-1)^{q(w)}$ gives
$$
 \phi_{h,i}=(-1)^{(J_0\ell)\cdot i+(v+b\ell)\cdot h+c+d+q(\ell)+b i\cdot h}.
$$
Conditional only on $a\ne b$, the four coefficients $J_0\ell,v+b\ell,c+d+q(\ell),b$ are independent uniform variables. In both cases products average to zero or a positive number.

Index the four labels by the four different $i\in F$. Take the expectation of $\prod_i\phi_{0,i}(x_i)$ times the product over all labelled edges $xy$ of $\sum_{h,i}\phi_{h,i}(x)\phi_{h,i}(y)$. It is nonnegative by the preceding calculation. By orthogonality of $O$, each edge factor is
$$
 \left(\sum_p s_p(x)s_p(y)\right)\left(\sum_p t_p(x)t_p(y)\right).
$$
Thus the expectation equals $\sum_{(p_i)}(\prod_iO_{i p_i})C_M((p_i))^2$, where $C_M$ counts colourings with each label $i$ assigned colour $p_i$. The two edge expansions are independent and the insertion uses the same colours in both. Only even multiplicities of every colour contribute. The four-equal coefficient sums to $-1/4$ by the formula for $O$. For a specified pairing, summing over two arbitrary colours gives zero by orthogonality, so the distinct-colour coefficient is $1/4$. This proves the square inequality. Substituting $R_\pi=T+B_\pi$ gives $\sum_{\pi<\rho}B_\pi B_\rho\le T^2$, and hence
$$
 R_\pi R_\rho\le T(R_\pi+R_\rho). \tag{A3}
$$

## 2. The one-bubble inequality with four identical tests

For a set $I$ in the finite graph let $f=1_I$, $q_z=A(z,f)$ and $J_I=J(f,f,f,f)$. Then
$$
 \left(\sum_{z\in I}q_z^2\right)^2
 \le 8J_I\sum_{z,w\in I} A(z,w)^2. \tag{A4}
$$
Use weights $b_z=1_I(z)/q_z^2$ on $I$ and zero elsewhere. At the same fixed total and labels as above let $N_z$ count the colourings whose colour $i$ has sources $x_i,z$, and put $S=\sum_z b_zN_z$. For a pairing $ij|kl$ group the corresponding two pairs of colours. Fix the total in each group. Splitting its two colours with boundaries $x_i z,x_j z$ has the same count as splitting with sources $x_ix_j,\varnothing$ and requiring the marked component to visit $z$, by (7) of the bubble note at fixed total. The marked component includes its root even for coincident labels. Hence $S$ is the sum over the $R_\pi$ colourings of $Z=\sum_{z\in C_1\cap C_2}b_z$, where each $C_j$ is the marked component of its own source and vacuum group, after relabelling colours. Write $D_\pi$ for the corresponding sum of $Z^2$. By Cauchy–Schwarz and (A3), for any two distinct pairings,
$$
 S^2\le T(D_\pi+D_\rho).
$$
Indeed add $S^2/R_\pi\le D_\pi$ for both pairings and use $1/R_\pi+1/R_\rho\ge1/T$. Zero counts force $S=0$.

Sum the square-root bound over labels in $I^4$ and over totals with the common normalized weight $Z_0^{-4}\prod_e K_e^{M_e}/M_e!$, where $Z_0$ is the vacuum mass. Apply Cauchy–Schwarz again. The sum of $S$ is $\sum_z b_z q_z^4$ and that of $T$ is $J_I$ by (7). In each of the two independent groups the summed mass of visits to $z,w$ is at most $2 A(z,w)q_zq_w$ by (8). Thus each summed $D_\pi$ costs at most $4\sum_{z,w\in I}A(z,w)^2$, proving (A4).

## 3. A finite-scale field estimate

Fix $I=Q_L$ and a large finite free graph containing $I$, with couplings as in the statement. For $Y=|I|^{-1}\sum_{x\in I}\sigma_x$ let $M(u)$ be its expectation in field $u>0$ on $I$ only. Write $T_u=uM'(u)$. For $1\le R\le L$ we prove
$$
 0\le T_u\le M(u),\qquad
 T_u^4\le C u M(u)\,[R^3g(R)^2+g(R)M'(u)]. \tag{A5}
$$

Expand the field exponential as marks at vertices of $I$, with weight $u^j/j!$ for $j$ marks. A current is admissible when degrees plus mark counts are even at every vertex. In two independent currents let $N_r,N_b$ denote the red and blue mark counts, and $N_2$ the number of components of their occupied union with exactly two marks. Differentiating the partition function $Z(u)$ normalized by the uniform spin law gives
$$
 |I|u M(u)=\mathbb E N_r,\quad
 |I|u^2 M'(u)=\mathbb E\left[\binom{N_r}{2}+\binom{N_b}{2}-N_r N_b\right]=\mathbb E N_2.
$$
For the last equality fix the total and label all marks and edge copies. A pair of marks contributes $+1$ if colours agree and $-1$ otherwise. If a component meeting the pair has an unselected mark, switch that mark with one selected mark there by toggling both marks and an edge path between them, possibly empty. Use a choice depending only on the uncoloured total and the selected pair. This bijection reverses the contribution. Each component has an even count of each colour of marks, so only the two marks alone in one component survive. Thus $N_2\le(N_r+N_b)/2$ gives $T_u\le M(u)$.

Delete all components carrying any mark and call the induced remaining graph $H$. Write $I_H=I\cap H$, $A_H$ for its zero-field pairs and $J_{I_H}$ for its fourfold test in (A4). One has
$$
 |I|M'(u)=\mathbb E\sum_{z,w\in I_H} A_H(z,w),\qquad
 u^4\mathbb E J_{I_H}\le 2|I|u M(u). \tag{A6}
$$
Indeed distinguish one component carrying exactly two marks, or exactly two of each colour. Fix the other marked components, leaving a graph on which the unmarked pair of currents has mass $Z_H(0)^2$. Dividing this mass by $Z(u)^2$ and multiplying by the fixed component weights gives precisely the original distribution of the marked components left fixed and their unmarked complement. Reinsert the distinguished marks on the complement. For two marks the remaining edge sources are $zw,\varnothing$ or the reverse, so the expected number of such distinguished components is $(2u^2/2!)\mathbb E\sum_{z,w\in I_H}A_H(z,w)$. For two marks of each colour the remaining currents have two pairs of sources, with all four labels connected. By (7) the expected count is $u^4\mathbb E J_{I_H}/(2!2!)$, at most $\mathbb E(N_r+N_b)/4$. The factorials account for orderings, including coincident sites. This proves (A6).

Set $q_z=\sum_{w\in I_H} A_H(z,w)$. From (A6), Cauchy–Schwarz, then (A4) and another Cauchy–Schwarz,
$$
 T_u^4\le\frac{u^4}{|I|^2}\left(\mathbb E\sum_{z\in I_H}q_z^2\right)^2
 \le\frac{8u^4}{|I|^2}\mathbb E J_{I_H}\,\mathbb E\sum_{z,w\in I_H} A_H(z,w)^2 .
$$
By Griffiths, $A_H(z,w)$ is at most the infinite-volume free pair. For distances at most $R$ use (A1) and the assumed comparison. For larger distances, all at most $2L$, bound one factor by $Cg(R)$ and sum the other by (A6). This proves (A5).

If $uM(u)\le R^{-3}$, then (A5) gives $T_u^4\le C[g(R)^2+g(R)M(u)^2]$. Together with $T_u\le M(u)$ this yields $T_u\le C\sqrt{M(u)}g(R)^{1/4}$, by splitting at $M(u)=\sqrt{g(R)}$. Consequently
$$
 tM(t)\le R^{-3}\quad\Longrightarrow\quad M(t)\le C\sqrt{g(R)}. \tag{A7}
$$
To verify this, integrate $T_u$ against $du/u$ on $[t/8^{j+1},t/8^j]$ with radius $2^j R$ for $j\ge0$ as long as $2^j R\le L$. The sum is bounded by $C\sqrt{M(t)}g(R)^{1/4}$ using (A1). For the remaining interval ending at $u_0=t/8^{j_{\max}+1}$ one has $u_0 M(u_0)\le L^{-3}$. By [Ding–Song–Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243), $M'(u)\le C L^3g(L)$ using the free pairs. Thus $M(u_0)^2\le Cg(L)$. Solving the quadratic in $\sqrt{M(t)}$ proves (A7).

## 4. Boundary comparison and induction

Fix $K>1$ to be chosen at the end. First treat radii with $\pi(L)\le K v$, where $v=\pi(5L)$ and $5L\le N$ in the finite-range version. Write $s\le L$ for the largest integer such that
$$
 g(s)\ge A\pi(L)^2
$$
with $A$ a sufficiently large fixed constant. We take $L\ge L_0$, where $A\pi(L_0)^2\le g(1)$, so $s$ exists by domain monotonicity. At criticality the plus mean tends to zero by uniqueness. In the finite-range statement the same single condition on $L_0$ suffices. Smaller radii can be covered by a larger constant. If $s=L$, then $v^2\le g(L)/A$ and (A1) gives (A2) at $5L$. Otherwise $g(s)\asymp_{A,K} v^2$ by maximality, (A1) at consecutive radii and $v\le\pi(L)\le Kv$.

Consider $E=\{Y\ge v/2\}$. Under plus boundary in $Q_{4L}$, the mean of every spin in $I$ is at least $v$ by comparison with the centered box of radius $5L$ about that spin. Ding–Song–Sun and Griffiths bound the variance of $Y$ by $C g(L)$. Thus $\Pr_{Q_{4L}}^+(E)\ge1/2$ unless $v^2\le Cg(L)$, which already suffices. On the other hand,
$$
 \Pr_{Q_{4L}}^+(E)\le \exp(C(L/s)^2)\,\mu^f(E). \tag{A8}
$$
Indeed condition $\mu^f$ on all plus on the outer neighbor boundary of $Q_{4L}$. The density ratio on $I$ is maximal at the all-plus assignment, since the conditional probability of these external pins increases in the inner assignment by FKG. Pin both sets to plus. On the separating shell $|x|=2L+1$ all means are at most $\pi(L)$, by comparison with plus boxes of radius $L$ centered at the shell sites. Partition the shell into $O((L/s)^2)$ patches of diameter at most $2s$. For each patch the free pair floor is $c g(s)$, the zero-field fourth-moment bound holds, and the joint mean at every site is at most $A^{-1/2}\sqrt{g(s)}$. Apply the entropy separator (2) and lower-half estimate (3) of [the mixing note, §2](https://github.com/Greyyy-HJC/ising-3d/blob/f054294eb8ce3ae060891533cb0664f3861a4d3d/B6-window/mixing.md), choosing $A$ large enough for the required small mean. These estimates use just the foregoing pair floor on a patch, the fourth-moment bound and ferromagnetic inequalities, so also apply at the perturbed couplings. They give bounded log cost per patch and hence (A8).

Take $R=\lceil C_1s\rceil$ with $C_1$ so large that the bound in (A7) is less than $v/4$, using $g(R)\le C(s/R)g(s)$. If $R>L$, then $L/s$ is already bounded. Otherwise on each finite free graph choose $t>0$ such that $M(t)=v/4$, possible by continuity and the limit one at infinite field. By (A7), $tM(t)>R^{-3}$. Integrating the field mean bounds $\log\langle e^{t|I|Y}\rangle$ at zero field by $|I|tM(t)$. Exponential Markov therefore gives $\Pr(E)\le\exp(-|I|/R^3)$, also after free exhaustion. Combining with (A8) shows
$$
 1/2\le \exp\big(C(L/s)^2-c_{A,K}(L/s)^3\big).
$$
Thus $L/s$ is bounded in every case. By (A1), $v^2\le C_{A,K}g(5L)$.

If instead $\pi(L)>K\pi(5L)$, (A1) gives
$$
 \frac{\pi(5L)}{\sqrt{g(5L)}}\le \frac{C}{K}\frac{\pi(L)}{\sqrt{g(L)}} .
$$
Here $C$ comes only from the ratio at scale five. Choose $K>C$ and induct on powers of five. Domain monotonicity and bounded-ratio comparison fill the intervening radii. This proves (A2), including the finite-range assertion.
