# Integer replay of the 27 signed comparison graphs

[Proof, §4](../proof.md) · [Adapter](replay.py) · [Expected output](output.txt)

The adapter is an Apache-2.0 modification of the replay technique in [Xiao Huang #10616](https://github.com/OpenRSI-Foundation/physics-commons/issues/10616), applied to [K. Hübner #398130](https://github.com/lefttosolve2/open-math-agents/pull/398130). It uses the unmodified [dyadic kernel](../alternative/upstream/dyadic.cpp), following [Jacob Damböck #5924](https://github.com/OpenRSI-Foundation/physics-commons/issues/5924), and the two functions named in the adapter from [the earlier verifier](../alternative/upstream/verify.py). The [license](../alternative/upstream/LICENSE), [notices](../alternative/upstream/NOTICE) and [Hübner credit and license](../huebner21-7/README.md) are retained.

The original lower verifier computes products and sums over graphs with the same geometry in batches. This adapter handles one graph per call, sets the sign of each retained bond before contracting, and uses a new integer traversal cost. It replaces weight arrays and divisions by arbitrary-precision integer Walsh sums and exact floor division. The contraction plan, compressed sign construction, witness, coefficient allowance, zero-deficit assertion and released-corner test are taken from the pinned upstream code. The unused NumPy contraction closures are never called. The source substitutions are made in memory after checking the three file digests. No downloaded or unpinned code is executed.

Run `N8_WORKERS=4 python3 -I -B replay.py 2>&1 | diff -u output.txt -` with assertions enabled and shell pipefail. The worker count controls parallelism and does not change the order of the replay log.
