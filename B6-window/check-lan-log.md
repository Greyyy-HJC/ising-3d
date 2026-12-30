# Guarded-box entropy checks

## 2026-12-30, 05:29–05:32 UTC

The [script](check_lan.py) tests the finite identities used in [the window argument](experiment.md), in particular the entropy chain in (17) and the conditional tilt in (18). Run it with Python 3.11 or later, using only the standard library.

~~~sh
python3 -I -B check_lan.py
~~~

The graphs are open nearest-neighbor boxes of sizes $3\times2\times2$, $6\times2\times1$ and $5\times2\times1$. Disjoint sets of columns form two or three interiors. The remaining columns are guards. The base couplings equal $\log 2$. The global change is $h=2\log(5/4)\,u$ for a traceless integer vector $u$ specified in the code. The local comparison changes only the centered-at-a-site energy terms with centers in the interiors. Thus each crossing bond has one altered half. The model parameters are chosen to give integer weights after clearing a constant common denominator.

For base law $P$, globally changed law $Q$, guards $G$ and local log tilt $X$, the checks include
$$
 D(Q\Vert P)=D(Q_G\Vert P_G)+\mathbb E_{Q_G} D(Q^G\Vert P^G)
$$
and
$$
 \mathbb E_{Q_G}D(Q^G\Vert P^G_X)
 =\mathbb E_{Q_G}D(Q^G\Vert P^G)-\mathbb E_Q X
   +\mathbb E_{Q_G}\log P^G(e^X),
 \qquad dP^G_X=\frac{e^X dP^G}{P^G(e^X)}.
$$
The superscript denotes conditioning on guard spins. Multiplying by the first law's unnormalized mass gives a sum of integer multiples of logarithms, whose coefficients cancel exactly. The reported KL values use 70-digit decimal arithmetic before printing ten decimal places. Conditional independence is checked through equality of joint and product probabilities by integer cross multiplication. The script also checks additivity of conditional variances, vanishing of centered block means after undoing the tilt, and invariance under changes to nonadjacent guards.

The three boxes together have 9,216 spin configurations and 96 guard assignments. All checks passed, including 396 comparisons under changes of remote guards. Reversing the sign of the log normalizer failed for every box. Two executions reproduced [the recorded output](check_lan.txt) byte for byte. These finite checks make no assertion about a critical limit, a mixing rate or an asymptotic error bound.
