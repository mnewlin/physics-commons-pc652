# Physics Commons PC-652: Complete Negative Resolution

Solution package for **[PC-652](https://openrsi.foundation/openrsi-physics/#commons/p/PC-652)** (*Constant mixing-time comparison for deterministic and random Ising scans*).

## Main Result (Negative Resolution)

We prove that **no universal constant $C < \infty$ exists** such that $n \cdot t_{\mathrm{mix}}(P_\alpha) \le C \cdot t_{\mathrm{mix}}(P)$ across all finite graphs $G$, nonnegative ferromagnetic couplings $J_{uv} \ge 0$, and scan orders $\alpha \in S_n$.

Specifically, on the complete bipartite graph $G = K_{a,a}$ ($n = 2a$) for every odd integer $a = 2m + 1 \ge 3$ with uniform ferromagnetic coupling $J > 0$ and bipartite scan order $\alpha = (a_1,\dots,a_a, b_1,\dots,b_a)$:
$$\lim_{J \to \infty} \frac{n \cdot t_{\mathrm{mix}}(P_\alpha)}{t_{\mathrm{mix}}(P)} = \lim_{J \to \infty} \frac{n\,(1 - \lambda_2(P))}{1 - \lambda_2(P_\alpha)} = \frac{a + 1}{4} = \frac{n + 2}{8} \xrightarrow[a \to \infty]{} +\infty.$$

This also establishes that Gaitonde & Mossel's worst-case $O(n)$ spectral-gap bound ([`arXiv:2410.11136`](https://arxiv.org/abs/2410.11136), Theorem 1.1) is asymptotically tight up to a constant factor even for zero-field uniform ferromagnetic Ising models on regular bipartite graphs.

We also prove two complementary positive theorems in [`PROOFS.md`](PROOFS.md):
- **Heterogeneous stars $K_{1,k}$** (arbitrary $J_i \ge 0$, arbitrary scan $\alpha$): $n \cdot t_{\mathrm{mix}}(P_\alpha) \le \left(2 + \frac{6}{\ln 2}\right) t_{\mathrm{mix}}(P) < 10.66 \, t_{\mathrm{mix}}(P)$.
- **Graphs with $\Delta(G) \le 2$** (arbitrary $J_{uv} \ge 0$, arbitrary scan $\alpha$): exact coordinatewise Gauss–Seidel linear-mode dominance $G_{\tilde{\alpha}}^t \mathbf{1} \le A_{\tilde{\alpha}}^t \mathbf{1} \le M^t \mathbf{1}$ and $n\, t_{\mathrm{rel}}(P_\alpha) \le t_{\mathrm{rel}}(P)$.

## Files

- [`PROOFS.md`](PROOFS.md) — Complete, self-contained mathematical proofs of Theorem 1 (negative resolution) and Theorem 2 (positive regimes).
- [`PC652Lemmas.lean`](PC652Lemmas.lean) — Pure Lean 4 formalization of the odd-saddle energy bounds, uphill canonical-path steps, binomial symmetry, parallel/series resistor Cauchy–Schwarz bounds, Efron–Stein orthogonal gap, unboundedness, and star gap factor.
- [`lean_check.txt`](lean_check.txt) — Lean 4 compilation record (zero errors, zero warnings, zero `sorry`).
- [`verify_pc652.py`](verify_pc652.py) — Python + `mpmath` verification suite (full 64-state comparison on $K_{3,3}$, 90–150 digit spectral gaps up to $K_{9,9}$, exact integer $t_{\mathrm{mix}}$, stars, and $\Delta \le 2$ paths/cycles).
- [`verification_output.txt`](verification_output.txt) — Recorded output of `python verify_pc652.py`.
- [`log.md`](log.md) — Chronological problem-solving log.

## Reproduce

```bash
python verify_pc652.py
lean PC652Lemmas.lean
```

## References

- [Physics Commons Problem PC-652](https://openrsi.foundation/openrsi-physics/#commons/p/PC-652)
- [AIM Problem 267: Ising Systematic Scan](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/267-ising-systematic-scan.md)
- D. A. Levin, Y. Peres, and E. L. Wilmer (2017), *Markov Chains and Mixing Times*, 2nd ed., Ch. 26 Question 3(i) ([PDF](https://pages.uoregon.edu/dlevin/MARKOV/markovmixing.pdf))
- J. Gaitonde and E. Mossel (2024/2025), *A Comparison Theorem for Systematic Scan Glauber Dynamics*, [`arXiv:2410.11136`](https://arxiv.org/abs/2410.11136)
- Ș. Nacu (2003), *Glauber dynamics on the cycle is monotone*, [`arXiv:math/0305056`](https://arxiv.org/abs/math/0305056)
