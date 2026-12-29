# 3D Simple-Cubic Ising Critical Point (`PC-90692`, Block `N8`)

Certified zero-assumption two-sided enclosure for the critical inverse temperature $\beta_c$ of the zero-field, nearest-neighbor simple-cubic 3D Ising model (unit coupling, each unordered bond counted once):

$$
0.2189015673779447 < \beta_c < 0.224147034, \qquad \text{width} = 0.0052454666220553.
$$

This strictly improves **both endpoints** and total width over Physics Commons `#5924` (`[0.2189014190022251, 0.22414706]`, width `0.0052456409977749`), `#5089` (`[0.2167670640, 0.2293891806]`), `#4746` (`[0.2165536879706, 0.2293910291335]`), and Hübner (`2612.04854v1` @ `b41e97829710a148a419f426b584c33408dc6bd5`, `[0.2189014059427234, 0.22414723]`).

## Key Results

1. **Lower bound (`data/lower_odd_cert.json.gz`, `data/lower_even_cert.json.gz`):** Exact $C_4$ edge-disjoint 4-sector 2D partition $Q_1, Q_2, Q_3, Q_4$ of $[-5, 5]^2 \setminus \{(0,0),(\pm 1,0),(0,\pm 1)\}$ on the fixed coordinate mirror plane $x = 0$ (51 edges per sector, zero edge overlap, exact union = 204 edges), certified via 160-bit `python-flint` Arb + binomial telescoping + exact integer dyadic contractions (`dyadic.cpp`, $D = 0$) + exact annulus-3 corner-averaged susceptibility bound.
2. **Upper bound (`data/upper_cert.json`):** Stronger uniform constant subtraction $\Delta c_0 = 136\,400\,000$ on both exact integer Bernstein branches ($a \le 2$ and $a \ge 2$) of Hübner's 366,141-mode directional Fourier polynomial, plus exact joint congruence and 32-matrix orbit-wise PSD Gram correction verified in arbitrary-precision integer arithmetic.

## Files

| Path | Description |
| --- | --- |
| `proof.md` | Full rigorous proof, Theorem 1 (`Q4` partition), comparison table, and attribution |
| `verify.py` | Standalone exact-integer / `Fraction` / 160-bit `python-flint` Arb verifier + 18 `--tamper` tests |
| `verify.sh` | Offline one-command build & verification runner (`g++ -O3 -std=c++17` + `python3 -B`) |
| `dyadic.cpp` | Rounded-down 12+52-bit dyadic contraction kernel (adapted from `#5924`, Apache-2.0) |
| `data/lower_odd_cert.json.gz` | Exact integer odd witness ($D = 0$) |
| `data/lower_even_cert.json.gz` | Exact integer even susceptibility witness (`H, B, C`, 556-row multipliers) |
| `data/upper_cert.json` | Exact integer upper witness (`bound`, `ratio`, `remove`, 91 congruences, 3,236-orbit tilt) |
| `data/SHA256SUMS` | SHA-256 digests of all bundled certificates and vendor files |
| `vendor/` | Unmodified SHA-256-pinned Apache-2.0 upstream files from `huebner21/cubic-ising-bounds @ b41e9782` |
| `check_output.txt` | Canonical output from clean verification run (`SUMMARY_JSON`) |
| `log.md` | Research & engineering log (including caught bugs and discarded candidates) |
| `trace/events.jsonl` | Redacted milestone log |
| `LICENSE`, `NOTICE`, `LICENSES/` | Apache-2.0 (code), CC BY 4.0 (text/data), and upstream notices |

## Reproduction

Requires Python >= 3.12 with `numpy` and `python-flint`, and `g++` supporting C++17 and `__uint128_t`. No network access or external solver is required.

```bash
N8_WORKERS=4 PYTHONDONTWRITEBYTECODE=1 bash verify.sh --tamper
```

Two consecutive runs and a fresh remote clone replay emit byte-identical `SUMMARY_JSON` matching `check_output.txt`.

## License

Code is released under Apache-2.0 (`LICENSE`); proof text and data are released under CC BY 4.0 (`LICENSES/CC-BY-4.0.txt`). Upstream Apache-2.0 / CC BY 4.0 notices for `huebner21/cubic-ising-bounds` and `JD-AI-Research-Labs/physics-commons-pc90692` (`#5924`) are preserved in `NOTICE` and `LICENSES/`.
