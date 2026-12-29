# Sharp high-temperature directional comparison in the anisotropic cubic Ising model

## 1. Problem and result

This is a partial contribution to [Physics Commons PC-627, block B6](https://openrsi.foundation/openrsi-physics/ising-3d/B6/). The two extremal problems are precisely those of [Bai, #8666, Theorem 3(4), equations (12)–(13)](https://github.com/wwwbxy123/physics-commons-solutions/blob/6e4c2b55e0052c64b35f466e0c686418b9a389ec/pc-627/proof.md). Both were bounded there between leading coefficients 2 and 4. Here we determine which endpoint is sharp in each case.

On the simple cubic torus of side $L$, put coupling $K_a>0$ on each undirected axis-$a$ edge, with spins $\pm1$, Boltzmann weight $\exp(\sum_{uv}K_{uv}\sigma_u\sigma_v)$ and zero field. Let $D_a$ differentiate in the common coupling $K_a$. Write $G(x,y)=\langle\sigma_x\sigma_y\rangle$, and let $\phi$ denote the $q=2$ random-cluster measure with $p_e=1-e^{-2K_e}$. Fix $i\ne j$ and let

* $c_{\rm spin}^*$ be the largest $c$ for which $D_jG(x,y)\ge c D_iG(x,y)$ for all $L\ge4$ and all distinct $x,y$.
* $c_{\rm FK}^*$ be the largest $c$ for which $D_j\phi(F)\ge c D_i\phi(F)$ for all $L\ge8$ and all parameter-independent increasing real bond functions $F$.

**Theorem.** Uniformly as $t=\max_a K_a\downarrow0$, with no lower bound on any ratio of couplings,
$$
 c_{\rm spin}^*=4K_iK_j(1+O(t^2)),\qquad
 c_{\rm FK}^*=2K_i^2 K_j(1-K_i+O(t^2)).
$$

The spin lower bound is the main step. A derivative counts bridges of a two-current graph. On a canonical path, we control long returns to adjacent vertices and losses of bridges uniformly in the volume and separation. Inserting a plaquette detour around an isolated bridge then yields four marked images. For FK a different test, an OR over all bonds of one orientation, improves the single-bond upper bound by a factor approaching two. The lower bound refines Bai's diagonal-pair argument.

The limit here is high temperature. These statements neither compare critical exponents at distinct fixed shapes nor improve constants in a specified neighborhood of the critical point.

## 2. Two currents and a canonical path

Write $w(n)=\prod_e K_e^{n_e}/n_e!$ for an integer current $n\ge0$, with $\partial n$ its set of odd-degree vertices. Let $Z_A=\sum_{\partial n=A} w(n)$. Then $G(x,y)=Z_{\{x,y\}}/Z_\varnothing$ by expanding the exponential. Use independent currents $n,m$ of sources $\{x,y\},\varnothing$ respectively, normalized by these sums. Let $B_a$ be the number of axis-$a$ bridges of the multigraph $n+m$, counting parallel copies as distinct. Write $b_a=\mathbb E B_a$. Then
$$
 K_aD_a\log G(x,y)=b_a. \tag{1}
$$

Indeed, for an edge $e=uv$, differentiation and switching give
$$
 \partial_{K_e} G=Z_\varnothing^{-2}
 \sum_{\partial n=\{x,y\}\triangle\{u,v\},\ \partial m=\varnothing}
 w(n)w(m)\mathbf1_{u\not\leftrightarrow v\text{ in }n+m}.
$$
For a direct verification, at fixed total current label all copies. The binomial factors in the split count two-colorings. On $u\leftrightarrow v$ switch the colors along a fixed simple $u,v$ path in the total graph. This bijects the connected terms with the splits of sources $\{x,y\},\{u,v\}$, all of which are connected between $u,v$ in the second color. This removes the product term in the derivative. Adding one copy of $e$ to $n$ in the disconnected sum multiplies the weight by $K_e$. Conversely every bridge in the resulting graph has multiplicity one, lies in $n$ since $m$ is even, and separates $x,y$ by parity. This proves (1).

Fix a total vertex order. Let $P$ be the lexicographically first simple path from $x$ to $y$ in the odd support of $n$, oriented from $x$ to $y$. It exists by parity and contains every bridge. Write $N_a$ for its step counts, $N=\sum_a N_a$, and $\tau_e=\tanh K_e$. For edge sets $A$ use $\tau(A)=\prod_{e\in A}\tau_e$. Summing multiplicities at fixed parities shows that the odd support of $n$ has weight proportional to $\tau(A)$ with boundary $\{x,y\}$. Thus the unnormalized marginal weight of a path $P$ is
$$
 W(P)=\tau(P)\sum_{R\in\mathcal R(P)}\tau(R),
$$
where $R$ is an even edge set disjoint from the edges of $P$, and $P$ must be lexicographically first in $P\cup R$. This last condition is preserved by removing components of $R$. The odd support $T$ of $m$ is independently weighted by $\tau(T)$ on all even sets.

### Path replacement

Suppose a segment $A$ of $P$ of length $l$ is replaced by a simple path $Q$ of length $k$, with the same ordered endpoints and interior disjoint from $P$, producing $P'$. Assume the two segments are edge-disjoint. For sufficiently small $t$,
$$
 W(P)\le 2^{l+k}\,\frac{\tau(A)}{\tau(Q)}W(P'). \tag{2}
$$

To see this, remove from $R$ every connected component meeting the vertices of $A\cup Q$, including the endpoints. Call the remainder $R_0$. Then $R_0\in\mathcal R(P')$. In the two graphs with $R_0$ the exchanged segment is a chain with no extra incident edges, including at its endpoints. Simple $x,y$ paths either avoid its interior and edges or traverse the entire chain. Replacing the chain gives a bijection. Lexicographic comparisons with the distinguished path are preserved because a first divergence must occur outside the chain, where the outgoing alternatives are unchanged. This also covers chains touching $x$ or $y$.

There are at most $6^r$ connected even edge sets of size $r$ containing a prescribed vertex, by reading a closed Euler tour from that vertex. Each deleted component can be assigned to its first vertex in $A\cup Q$ under our order, at most one component per vertex. The sum of deleted weights is bounded by $(1+\sum_{r\ge4}(6t)^r)^{l+k}\le2^{l+k}$. The minimum cycle length is four for every $L\ge4$. Summing proves (2).

### Occupancy away from the path

Uniformly conditional on $P$, any specified set $S$ of $k\ge1$ edges outside $P$ satisfies
$$
 \Pr(S\subseteq\operatorname{supp}(n+m)\mid P)\le52^k\tau(S). \tag{3}
$$
A single edge outside $P$ is occupied with probability $O(t^2)$, and a single edge of $P$ has multiplicity greater than one with probability $O(t^2)$, again conditional on $P$.

Here are details. For $s$ prescribed edges to belong to $R$, remove all components containing one or more of these edges. This gives an admissible remainder. Encode the removed components sequentially by Euler tours starting at the lesser endpoint of the least prescribed edge still uncovered, in a fixed edge order. For $r$ removed edges in total there are at most $2^r6^r$ encodings, allowing all compositions of $r$ into tour lengths. The weight has the prescribed factors times at most $t^{r-s}$. Summing over $r\ge s$ gives at most $24^s$ times the prescribed product for $t\le1/24$. The same argument applies to $T$. For a single edge membership in either set costs $O(t^4)$ since each component has at least four edges.

Conditional on the parities, multiplicities are independent Poisson variables of parameters $K_e$, conditioned on their parities. On an edge with both parities even the probability of positive multiplicity in either current is at most $2(1-1/\cosh K_e)\le K_e^2\le4\tau_e^2$ for small $t$. On an odd edge the chance of at least three copies in that current is $1-K_e/\sinh K_e=O(t^2)$. Assign each edge of $S$ to $R$, to $T$, or to positive even occupancy with both parities even, then sum the bounds. The factor is at most $(24+24+4)^k$. This proves all assertions.

## 3. Returns and missing bridges

Let $H$ count unordered pairs of nonconsecutive vertices on $P$ which are neighbors on the torus. We claim
$$
 \mathbb E H=O(t^2)\mathbb E N,\qquad
 \mathbb E(N-\textstyle\sum_a B_a)=O(t^2)\mathbb E N. \tag{4}
$$
All constants are absolute throughout the spin proof.

For a contact in $H$, replace its path segment of length $l\ge3$ by the single edge joining its ends. The old segment must use that edge's axis at least once, even on the torus. Thus $\tau(A)/\tau(Q)\le t^{l-1}$ without a ratio restriction. Given the shortened path choose the marked step in at most $N(P')$ ways, and recover a candidate old segment by at most $6^l$ choices. Summing (2) gives the first assertion with multiplier $\sum_{l\ge3}2^{l+1}6^lt^{l-1}=O(t^2)$.

For the second assertion, steps with extra copies cost $O(t^2)\mathbb E N$ by Section 2. If a remaining step is not a bridge, there is an occupied simple path $Q$ of edges outside $P$ with endpoints on $P$ on opposite sides of that step and interior off $P$. Indeed, follow a bypass and take the portion between successive visits to $P$ that crosses the cut in its vertex ordering. Each such path can account for at most the $l$ steps of the spanned segment $A$. Orient $Q$ in the order of those endpoints on $P$. Write $k=|Q|$.

* For $k>l$, given $P$ there are at most $N(P)$ starting positions for $A$ for each $l$, and at most $6^k$ choices of $Q$. Summing (3) gives a bound $\mathbb E N\sum_{k\ge2} k^2(312t)^k=O(t^2)\mathbb E N$.
* For $k\le l$, necessarily $l\ge2$ since the torus has no parallel edges. Apply (3) and then (2). The factor $\tau(Q)$ cancels exactly, so the original path weight times the conditional probability is at most $2^{l+k}52^k t^l W(P')$. For fixed $l,k$ and new path $P'$, the marked segment $Q$ has at most $N(P')$ starting positions and there are at most $6^l$ choices for the deleted segment. Accounting for the $l$ covered steps and summing $1\le k\le l$ gives $\mathbb E N\sum_{l\ge2} l^2(1248t)^l=O(t^2)\mathbb E N$.

These estimates are for full path weights divided by their common normalizing sum. They prove (4), with no assumption that the path stays close to a shortest lattice route.

## 4. Marked detours

Put $b_*=\max_a b_a$. By (4), $\mathbb E N\le 6 b_*$ for sufficiently small $t$. Also $\mathbb E N_j\le b_j+O(t^2)\mathbb E N$. If $b_*=b_j$, the desired $b_j\ge4K_j^2(1-O(t^2))b_*$ is immediate. Otherwise choose $a$ attaining $b_*$, so $a\ne j$.

For a fixed sign $s=\pm1$ consider bridges $uv$ of axis $a$, oriented in path order. Keep a bridge if the following hold.

1. No step of $P$ at index distance one or two from $uv$ has axis $j$.
2. Both $u'=u+s e_j$ and $v'=v+s e_j$ lie off $P$ and are isolated in $n+m$.

The expected number retained for each sign is at least
$$
 b_* - 4\mathbb E N_j -4\mathbb E H-O(t^2)\mathbb E N
 \ \ge\ b_* -4 b_j-O(t^2)b_* . \tag{5}
$$
Each $j$ step excludes at most four indices. A translated vertex on the path is either consecutive to its original vertex, already covered by condition 1, or gives a contact, affecting at most four incident path steps per contact. If off the path, its six incident edges all lie outside $P$, so the one-edge estimate conditional on $P$ controls the isolation loss without conditioning on the bridge event.

Replace the sole copy of $uv$ in $n$ by one copy each of $uu',u'v',v'v$. Leave $m$ unchanged. Sources are unchanged and the weight is multiplied by exactly $K_j^2$, since $K_{u'v'}=K_{uv}$. Each new step is a bridge. The canonical path is the former one with this chain inserted. Every simple path in the odd support must traverse the old bridge, respectively the new chain, in a fixed orientation, so lexicographic order from the source is preserved. Mark either of the two new $j$ steps.

This is an injection from retained inputs with sign and choice of mark into current pairs with a marked $j$ bridge. In the output path the mark must start or end a three-step detour with the other $j$ step two positions away. It cannot have both interpretations. If it starts the detour, a competing end interpretation requires a $j$ step two positions earlier in the old path, excluded by condition 1. If it ends the detour the reverse argument applies. Thus the chain, the sign and the old bridge are determined, and undoing the replacement recovers the currents.

Summing weights and using both signs and marks in (5) gives
$$
 b_j\ge 4K_j^2\big[b_* -4 b_j-O(t^2)b_*\big].
$$
Moving the $b_j$ term to the left gives $b_j\ge4K_j^2(1-O(t^2))b_i$. By (1) this proves the spin lower bound.

## 5. Lower bound for FK

We use the two diagonal edges and the pinned two-copy estimate of [Bai, #8666, Sections 4.1–4.3](https://github.com/wwwbxy123/physics-commons-solutions/blob/6e4c2b55e0052c64b35f466e0c686418b9a389ec/pc-627/proof.md), keeping the first correction in the local spin mean. We give the details to specify uniformity.

Write $I_e$ for the bond indicator, $D_e$ for a single coupling derivative, and $p_a=1-e^{-2K_a}$. The FK weight is proportional to $2^{k(\omega)}\prod_e(e^{2K_e}-1)^{I_e}$, where $k$ counts connected components including isolated sites. Therefore $D_e\phi(F)=2\operatorname{Cov}(F,I_e)/p_e$. For each $j$ edge $f=YO$, $O=Y-e_j$, condition on the pair $S=\{YW,OZ\}$ with $W=Y+e_i$, $Z=O-e_i$. For either $e\in S$ and either fixed state of the other edge, suppose
$$
 \frac{p_i}{p_j}\frac{\operatorname{Cov}(I_e,I_f)}{\operatorname{Var}(I_e)}\ge R \tag{6}
$$
in that conditional law. Then $D_f\phi(F)\ge R\sum_{e\in S}D_e\phi(F)$. Indeed, conditional FK laws are positively associated and increasing in the conditioned bits by the FKG lattice condition (the component count is supermodular). By (6), $\mathbb E[I_f\mid S]/p_j-R\sum_{e\in S}I_e/p_i$ is increasing in the bits, as is $\mathbb E[F\mid S]$. Take their covariance in the marginal, then use the nonnegative conditional covariance of $F,I_f$. Summing over $f$ counts each $i$ edge twice.

It suffices by symmetry to check $e=YW$. Conditioning $OZ$ closed or open deletes or contracts it. Denote by $m_0=\langle\sigma_Y\sigma_W\rangle$ the spin correlation on that minor and by $C$ the covariance of $\sigma_W,\sigma_O$ given $\sigma_Y=+1$. In the spin-bond coupling the bonds open independently conditional on spins, with probabilities $p_g(1+\sigma_{g^-}\sigma_{g^+})/2$. This follows by expanding the interaction as $e^{-K_g}(1+(e^{2K_g}-1)\mathbf1_{\sigma_{g^-}=\sigma_{g^+}})$. Thus the left-hand side of (6) is
$$
 \frac{\tau_i C}{(1+m_0)(1-\tau_i m_0)},\qquad \tau_a=\tanh K_a .
$$
Here spin-flip symmetry identifies $C$ with the covariance of the two edge spin products. The minor has degree at most ten and just one direct $YW$ edge. Splitting an odd-boundary graph into a simple $Y,W$ path and an even remainder, and dropping the restrictions on the latter, gives
$$
 0\le m_0\le \tau_i+\sum_{r\ge2}(10t)^r\le K_i+200t^2 \quad(t\le1/20).
$$

Delete $Y$ and write $\langle\cdot\rangle_0$ for zero-field expectations on the remaining graph. Pinning $Y$ to plus tilts this law by $e^H$, $H=\sum_z K_{Yz}\sigma_z$. Let $A=\langle e^H\rangle_0\le\cosh(6t)$ by symmetry. Then
$$
 A^2 C\ge \langle\sigma_W\sigma_O\rangle_0\ge\tau_i\tau_j .
$$
For the first inequality use two independent zero-field copies $\sigma,\sigma'$ of the deleted graph. The quantity on the left is the expectation of $(\sigma_W-\sigma'_W)(\sigma_O-\sigma'_O)e^{H(\sigma)+H(\sigma')}/2$. On a fixed disagreement set the two induced graphs on disagreement and agreement sites are independent zero-field spin systems at doubled couplings before the tilt. The prefactor vanishes unless both sites disagree, and then its conditional mean is nonnegative by the positive high-temperature expansion. The exponential depends only on agreement spins and has conditional mean at least one by symmetry. Dropping it gives the first inequality. For the second, the path from $W$ through $O+e_i$ to $O$ survives either conditioning. Deleting all other bonds decreases the pair correlation by the switching identity of Section 2.

Consequently
$$
 c_{\rm FK}^*\ge\frac{2\tau_i^2\tau_j}{(1+K_i+200t^2)\cosh^2(6t)}
 =2K_i^2K_j(1-K_i+O(t^2)). \tag{7}
$$

## 6. Two upper tests

Only the fixed side-eight torus is needed. Set $G_a=G(0,e_a)$ and use a superscript $(-i)$ to set $K_i=0$. The following expansions are uniform in the coupling ratios:
$$
 D_iG_i=1+O(t^2),\qquad D_jG_i=4K_iK_j(1+O(t^2)),\qquad
 G_j-G_j^{(-i)}=2K_i^2K_j(1+O(t^2)). \tag{8}
$$
For clarity, use $G_a=N_a(\tau)/D(\tau)$ in this paragraph, where the polynomials sum edge-set weights $\tau(A)$ with boundary $\{0,e_a\}$ and $\varnothing$ respectively. Each coordinate step count modulo two is fixed by the boundary since side eight is even. The denominator has constant one and no degrees one through three. The numerator begins with $\tau_a$ and its terms of degree three involving direction $b\ne a$ are $2\tau_a\tau_b^2$ from the two plaquette detours. Thus all higher terms of the cross derivative retain factors $\tau_i\tau_j$, and the difference at $K_i=0$ retains $\tau_i^2\tau_j$. The residual powers have total degree at least two after factoring, by parity, and the rational functions are analytic near zero. Converting to $K$ yields (8).

The first two assertions reproduce the spin upper test of #8666. For FK use the parameter-independent event $F=\mathbf1\{\text{at least one axis-}i\text{ edge is open}\}$. Put $q_0=\phi(F=0)>0$. With $Z_{\rm spin}$ the usual spin partition function and $M=L^3$, the spin-bond expansion gives exactly
$$
 q_0=e^{-M K_i}\, Z_{\rm spin}^{(-i)}/Z_{\rm spin},\qquad
 \frac{D_j\phi(F)}{D_i\phi(F)}
 =\frac{G_j-G_j^{(-i)}}{1+G_i}.
$$
Indeed the derivatives of the event probability are $q_0 M(G_j-G_j^{(-i)})$ and $q_0 M(1+G_i)$. Using (8) and $G_i=K_i+O(t^3)$ gives $2K_i^2K_j(1-K_i+O(t^2))$. Together with (7) and Section 4 this proves the theorem.

## 7. Relationship to earlier work

* [Yu #4685](https://github.com/OpenRSI-Foundation/physics-commons/issues/4685), [Kuang #5389](https://github.com/OpenRSI-Foundation/physics-commons/issues/5389), [Bai #8666](https://github.com/OpenRSI-Foundation/physics-commons/issues/8666), and [Huang #8841](https://github.com/OpenRSI-Foundation/physics-commons/issues/8841) give quantitative directional comparisons. Bai's equations (12) and (13) are the precise baseline here. Section 5 uses that work's diagonal-pair lower bound and pinning argument. The first two formulas in (8) are also from that work. The new steps proposed here are the uniform spin lower argument, the FK deletion test, and the matching first-order relative correction in (7).
* The [current switching method](https://arxiv.org/abs/1311.1937) and [random-cluster comparison methods](https://www.statslab.cam.ac.uk/~grg/papers/potts.pdf) have a long history. No novelty is claimed for those tools, the bridge identity, the high-temperature expansion or FKG. The proof here is finite volume and uses no exponent estimates or critical numerical inputs. Comparison against the named prior work is not an exhaustive priority determination.
