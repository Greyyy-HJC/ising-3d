# Free fifth-layer and pinned sixth-layer bounds

This note supplies the two shell mass tables for the N8 follow-up. Use the [original notation](../proof.md), in particular $P=1703502150000$, $U=2^{40}$, $a=\tfrac12\log(P/U)$ and the punctured zero-field free law $\nu$ with the seven-site core removed. Write $S_j=\{x:\|x\|_1=j\}$ and $S=S_2$. The compared systems have the following laws on $S$.

* $\mu_0$ is the free Ising measure on $S_2\cup\cdots\cup S_5$, restricted to $S$.
* $\mu_1$ has the same spins and bonds, with every bond from $S_5$ to a fixed plus spin in $S_6$ included.

For any shell mask $F$,
$$
\mu_0(\sigma_F)\le\nu(\sigma_F)\le\mu_1(\sigma_F).
$$
For the first inequality, add the omitted ferromagnetic interactions in free finite boxes. For the second, send nonnegative fields on all of $S_6$ to infinity in the same boxes. The pinned layer separates the inner and outer regions. Both comparisons follow from Griffiths' second inequality for spin products and survive exhaustion. A linear combination with mixed signs must be bounded **term by term**. For a lower bound use $\mu_0$ on positive coefficients and $\mu_1$ on negative coefficients.

## The two masses

A bit equal to one means a negative spin. Enumerate each layer lexicographically. For a fixed shell word $s$, sum the weights of all spin configurations on layers 3 through 5, giving an agreeing bond weight $P$ and a disagreeing bond weight $U$. These weights are proportional to the Gibbs weights, with a common constant in each model. Write the sum as $w_m(s)$ for $m=0,1$.

There are 78 bonds from the shell to layer 3, 150 from layer 3 to 4, and 246 from layer 4 to 5. In the pinned model there are also 366 bonds to layer 6. First sum the 102 layer-5 sites individually. If such a site has $d$ neighbours in layer 4 of which $k$ are negative, and $b=m(6-d)$ positive boundary incidences, its factor is
$$
 P^{d-k+b}U^k+P^kU^{d-k+b}.
$$
The shell contributes a unary factor to each layer-3 spin. Keep every bond between the remaining 38 layer-3 and 66 layer-4 spins.

For each of the 104 remaining vertices in the supplied elimination order, multiply all factors involving that vertex, sum over its two values and return the resulting factor on the other arguments to the list. This identity follows by distributing the sum over the factors that are independent of the eliminated spin. All free choices of the remaining arguments are tabulated. The final product of constants gives $w_m(s)$. The two orders in the verifier each require at most 17 arguments in any returned factor.

Both systems are invariant under the 48 signed permutations of the axes. The code uses all 6,456 shell orbits without identifying global spin reversal, since the boundary in $\mu_1$ is fixed. In [mass0.txt](mass0.txt) and [mass1.txt](mass1.txt) each line contains the least shell word in the orbit, integers $l,h$, and an exponent $e$. Each word in that orbit has weight in $[l,h]2^e$. Orbit multiplicities are separate.

## Directed arithmetic

[contract.cpp](contract.cpp) uses integer endpoints with a common exponent and $2^{62}\le h<2^{63}$. It encodes $P,U$ exactly by a left shift of 22 with exponent $-22$, and one by $2^{62}$ with exponent $-62$. All factor operations are positive.

* Addition aligns to the larger exponent, rounding the smaller mantissa down at the lower end and up at the upper end. For a shift of at least 64 the enclosing pair is $[0,1]$. Sums are at most $2^{64}-2$. If needed, divide by two with outward rounding and increment the exponent.
* Multiplication forms two exact unsigned 128-bit products. The upper product is in $[2^{124},2^{126})$. Shift by 62 or 63 according to its leading bit, rounding down and up respectively at the two ends and adding the shift to the sum of the incoming exponents. Ceiling adjustment adds at most $2^{63}-1$ before shifting. A final common shift handles a carry.

These operations preserve enclosure by induction. No exponent approaches the signed 32-bit limit. There are at most 840 bond factors in a product and 206 binary spins to sum. Each rounded upper operation costs less than a factor two over the same operation on its inputs, even using a separate such allowance for normalization. Thus an exponent bound of 40,000 suffices, and all unscaled exact factors are at least one. Scope masks for 104 sites use 128 bits.

## Separate estimate as a check

The [incremental checker](check_stars.py) additionally evaluates $L_5=\mu_0(Q)$ and $Z_6=\mu_1(Z)$ for the original 281-term polynomial $Q$ and restoration weight $Z$. Both have nonnegative spin-product coefficients. For $Q$ this follows from the witness. For $Z$ it follows by expanding the removed interaction factors into $\cosh(a)(1+\tanh(a)\sigma_i\sigma_j)$ and summing the seven core spins. The orbit sum of **all** values of $MQ(s)$ is computed since the supplied polynomial need not itself be invariant. When computing an expectation, choose the endpoint of each mass interval according to the sign of its multiplier and bound the positive partition sum in the opposite direction.

This gives $L_5>1500780.08179891$, $Z_6<5.37969810451149$ and $\nu(Q)/\nu(Z)>278971.05983332$. Using the exact directed fractions, replace $H$ in the original calculation by $H_*=H-L_5^{\rm lo}/Z_6^{\rm hi}$. The checker verifies $(H_*+B_0+c)^2\le 8B_0c$ with a rational $c>1$. Hence $(H_*+B_0g)(1-g)\le c(1+g)$ for every physical nearest-neighbour correlation $g$. The integrated comparison in [Hübner §4](../huebner21-7/README.md#4-from-susceptibility-to-the-endpoint) then yields $\beta_c>0.2189100926426981$ under the inherited susceptibility hypotheses. This separate estimate is a cross-check. It uses neither a cylinder estimate nor a joint optimization of the two expectations.

## Reproduction

Run `python3 -I -B check_stars.py --workers 6 --alternate` in this directory with Python 3.12, NumPy 2 and g++ supporting C++17 and unsigned 128-bit integers. The first order must reproduce both files exactly. Intervals for the second order must overlap the first for every representative. [Replay output](check-output.txt) is included. The original N8 directory containing the pinned lower witness defaults to the parent directory and may be selected with `--base`.

As a separate check, `python3 -I -B exact_samples.py` uses python-flint and explicit array products with unrestricted integers to recompute three masses in each model. It builds the lattice by enumerating the six neighbours of each site and restores the exact common factor removed from each bond. See [sample output](exact-output.txt). These tests are diagnostics. The proof of enclosure uses the directed calculation on all shell words up to symmetry.
