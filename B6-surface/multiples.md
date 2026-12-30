# Relative stability of all fixed even spin correlations

Use the notation and hypotheses of [the pair comparison](pairs.md). Allow any fixed number of shells in the conditional estimate (P1), with constants depending on that number. After the pair comparison, the induction uses only a single shell in the unconditional estimate. The hypotheses are used at fixed multiples of $n$, which preserves $w_n\to0$. Apply the pair comparison also to the perturbed free state. Use the critical scale bounds (A1) in [the one-arm note](arm.md).

**Theorem.** For each fixed even integer $k\ge2$, every translation-invariant perturbed Gibbs law satisfies
$$
 \sup_{x_1,\ldots,x_k\in Q_n}
 \left|\frac{\nu_h(\sigma_{x_1}\cdots\sigma_{x_k})}
              {\mu(\sigma_{x_1}\cdots\sigma_{x_k})}-1\right|=o(1).
 \tag{K1}
$$
The supremum includes arbitrary separation scales and coincident labels. No perturbed criticality assumption is needed.

## 1. Conditional moments under arbitrary exterior assignments

Write $G_h^f$ for the infinite-volume perturbed free pair function. By the pair result $G_h^f(x)\asymp G(x)$ for all distances up to any fixed multiple of $n$. Hence the finite-range assertion (A2) of the one-arm note gives $\pi_h(s)\le C\sqrt{g(s)}$ in this range. The smallness condition at a fixed radius there holds by critical uniqueness and continuity in a fixed plus box as $h\to0$. We will use this supremum bound to multiply conditional predictions from more than two boxes.

Cancel repeated labels in pairs. For a nonempty set $X$ of at most $k$ distinct marks in $Q_{s/2}(z)$ let $P_s^h(X;z)$ denote the conditional expectation of $\prod_{x\in X}\sigma_x$ in $Q_s(z)$ with its actual exterior spins. Use $P_s^0$ for the critical kernel. Define
$$
 W_s(X)=\max_{\mathcal P}\prod_{\{x,y\}\in\mathcal P}g(|x-y|_\infty)
 \cdot g(s)^{(|X|\bmod 2)/2},
$$
maximizing over pairings with exactly one unmatched mark for odd cardinality and none otherwise. Uniformly in the exterior,
$$
 |P_s^h(X;z)|+|P_s^0(X;z)|\le C_k W_s(X). \tag{K2}
$$

First, all-plus boundary bounds absolute spin products. Indeed in the FK expansion keep spins fixed on the external vertices. Each edge configuration has a factor two per component missing the boundary and a factor one for every permitted component meeting it. Thus the edge law is the plus edge law conditioned on no connection between oppositely assigned external vertices through the original edges. This is a decreasing event. The absolute spin moment is bounded by the probability that each component missing the boundary contains an even number of labels. This event is increasing, and under the plus law its probability equals the spin moment. FK association gives the comparison. Here the plus edge law has the usual wired boundary, with connectivity in the conditioning event always read before identification of boundary sites.

In the plus law use one ghost vertex and attach it as a label for odd $|X|$. The ordinary zero-field pairing bound on the augmented graph applies. For completeness, expand in two currents with the listed sources and the empty set. The component of the first label has a second listed label by parity. Summing over such partners and switching a path between them bounds the moment by the sum of the pair moment times the remaining moment. Iterate. Each site-ghost factor is at most $C\sqrt{g(s)}$ by (A2) and comparison with a centered box of radius $\lfloor s/2\rfloor$ about the site. By [Ding–Song–Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243), Griffiths and the same mean bound, each site-pair factor is at most $G_h^f(x-y)+C g(s)\le C' g(|x-y|_\infty)$. Bounded radii are harmless. The critical proof is identical. This proves (K2).

## 2. Conditional comparison by induction on the number of marks

For $z\in X$, $d=\max(1,\operatorname{diam}_\infty X)$ and dyadic $r\ge4d$, we claim
$$
 \|P_r^h(X;z)-P_r^0(X;z)\|_{L^2(\nu_h)}
 \le C_k w_r W_r(X). \tag{K3}
$$
The singleton case is (P3). Once (K3) holds at the smallest dyadic $t\ge4d$, it extends to all larger dyadic $r$ in the available range. Indeed the successive critical increments $P_s^0-P_{2s}^0$ are centered conditional on the exterior of $Q_{2s}(z)$ for every exterior assignment. Their only varying term is supported on one shell with supremum norm at most $C_k W_s(X)$. By (P1) the total additional cost is at most $C_k\sum_{t\le s<r}w_s W_s(X)\le C'_k w_r W_r(X)$ over dyadic $s$, since $W_s/W_r\le C(r/s)^{3/4}$. The initial error contracts on further conditioning, exactly as in (P3).

To prove (K3) at $t$, first handle bounded $d$ with bound depending only on $k$. Each mark $x$ lies in a shell $A_1(x\pm 2e_1)$ contained in $Q_t(z)$, taking the sign toward the first coordinate of $z$ and either sign at equality. Indeed the shell is contained within distance $\max(d+2,4)$ of $z$. Apply (P1) to this union of at most $k$ shells and use the positive lower bound on $W_t(X)$ for these finitely many relative configurations.

For larger $d$, choose dyadic $b\asymp_k d$ such that no pair distance lies in $[b/8,8b]$ and $8b<d$. For example test $\binom{k}{2}+1$ decreasing dyadic candidates separated by a factor $128$, starting at the largest power of two strictly below $d/8$. The intervals are disjoint and $d$ can be taken large enough that $b\ge4$. Join marks at distance less than $b/8$. Each component is a clique, since two such steps give distance less than $b/4$ and hence less than $b/8$ by the gap. This gives at least two children $X_i$ of diameter at most $b/8$, with mutual distances greater than $8b$. Choose $z_i\in X_i$. The cubes $Q_b(z_i)$ are separated with their outer shells inside $Q_t(z)$.

Given the exterior of all child cubes, conditional independence replaces the product of spins by $\prod_i P_b^h(X_i;z_i)$ in the perturbed model and by its critical analogue in the other. Condition further on $Q_t(z)^c$. In the perturbed product replace each child prediction by its critical version using induction, (K2), telescoping products and contraction of conditional expectation. This costs at most $C_k w_b\prod_i W_b(X_i)$ in $L^2(\nu_h)$. For the product of the critical predictions, the change between the two outer kernels costs at most $C_k w_t\prod_i W_b(X_i)$ by (P1) on the union of the child shells. Finally
$$
 \prod_i W_b(X_i)\le C_k W_t(X).
$$
Indeed pair the unmatched labels of odd children arbitrarily, leaving one when necessary. All new distances are comparable to $b$ up to constants depending only on $k$, as is $t$. This proves (K3).

For even $|X|$, take $t$ as above and average (K3). The critical prediction $P_t^0$ is a single-shell observable of supremum norm at most $C_k W_t(X)$, so the unconditional shell comparison contributes $o(W_t(X))$. The critical denominator is at least $c_k W_t(X)$ by the second Griffiths inequality on a maximizing pairing. Dividing proves (K1). An empty set after cancellation gives the identity $1=1$.

## 3. A linear relative error and a derivative bound

With (18) and the spin-even shell bound (R3) from the fixed-marginal theorem we obtain the following quantitative form. For each fixed even $k$ there are $c_k,C_k>0$ such that
$$
 \sup_{x_1,\ldots,x_k\in Q_n}
 \left|\frac{\nu_h(\sigma_{x_1}\cdots\sigma_{x_k})}
              {\mu(\sigma_{x_1}\cdots\sigma_{x_k})}-1\right|
 \le C_k m n,\qquad mn\le c_k . \tag{K4}
$$
Indeed in the proof of (P2) the final product of two critical predictions is spin-even, as is the bounded-distance observable. Apply (R3) directly, with a translated observation cube of radius at most a fixed multiple of $n$. Together with (P3) this gives a pair error $O(mn)$ throughout the small fixed range. For the free law it in particular gives uniform pair comparability up to any required fixed multiple of $n$ after decreasing $c_k$. The smallness at $L_0$ in (A2) follows on further decreasing $c_k$. The proof of (K3) with $w_r=mr$ uses (P1) only at radii at most a fixed multiple of $n$, all within the same small range. Finally $P_t^0(X;z)$ for even $|X|$ is spin-even. Applying (R3) to it in the last averaging step gives an error $O_k(mn W_t(X))$, proving (K4). In particular, by (R4), the traceless logarithmic derivative of each positive critical $k$-spin correlation has norm at most $C_k n$.

There is also a two-sided bound $\pi_h(L)\asymp\sqrt{g(L)}$ for $mL$ sufficiently small. The upper estimate was just used. For the lower estimate, place a free pair at separation $(3L+2)e_1$. Condition on the exterior of the two disjoint radius-$L$ cubes about the endpoints. Each conditional mean has absolute value at most $\pi_h(L)$ by plus comparison, so the pair is at most $\pi_h(L)^2$. The pair comparison and (A1) give the reverse bound up to constants. No assertion of criticality of the perturbed state enters either conclusion.
