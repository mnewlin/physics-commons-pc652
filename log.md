# Problem-Solving Log: PC-652

**Problem:** [PC-652 (*Constant mixing-time comparison for deterministic and random Ising scans*)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-652)  
**Sources consulted:**
- Physics Commons PC-652 problem card: `https://openrsi.foundation/openrsi-physics/#commons/p/PC-652`
- AIM Problem 267 (*Ising Systematic Scan*): `https://raw.githubusercontent.com/MColbrook/AIM/main/problems/267-ising-systematic-scan.md`
- Levin, Peres & Wilmer (2017), *Markov Chains and Mixing Times*, 2nd ed., Ch. 26 Question 3(i): `https://pages.uoregon.edu/dlevin/MARKOV/markovmixing.pdf`
- Gaitonde & Mossel (2024/2025), *A Comparison Theorem for Systematic Scan Glauber Dynamics*: `https://arxiv.org/abs/2410.11136`
- Nacu (2003), *Glauber dynamics on the cycle is monotone*: `https://arxiv.org/abs/math/0305056`

---

## Chronological Summary

1. **Problem formulation & prior art:** Checked Levin–Peres–Wilmer Ch. 26 Question 3(i) and Gaitonde–Mossel (`arXiv:2410.11136`), which established a worst-case $O(n)$ spectral-gap comparison for deterministic vs. random scan Glauber dynamics in log-concave / monotone regimes, leaving open whether a universal $O(1)$ comparison $n\, t_{\mathrm{mix}}(P_\alpha) \le C\, t_{\mathrm{mix}}(P)$ holds for all graphs and ferromagnetic couplings $J_{uv} \ge 0$.
2. **Initial structural exploration (positive vs. non-monotone candidates):** Verified first on small graphs ($K_{1,k}$, $P_n$, $C_n$) that stars and maximum-degree $\le 2$ graphs obey strong positive comparison bounds, and observed on complete bipartite graphs $K_{a,a}$ with bipartite scan $\alpha = (a_1,\dots,a_a,b_1,\dots,b_a)$ that even sizes ($K_{4,4}, K_{6,6}$) exhibit bounded ratios $< 1$ due to zero-field plateau states ($2m - a = 0$).
3. **Key breakthrough (odd complete bipartite graphs $K_{a,a}$, $a = 2m+1$):** For odd $a$, every vertex always sees nonzero field ($|2y-a| \ge 1$). Under bipartite scan $P_\alpha = K_A K_B$, crossing the energy barrier between the two ground states uses a single bottleneck in $T_A$ at $(m, m+1)$ with conductance $c_{T_A}(m,m+1)$, giving $1 - \lambda_2(P_\alpha) \sim 4 \binom{a}{m}\binom{a}{m+1} e^{-(a^2+1)J}$. Under random scan $P$, crossing between $(m,m)$ and $(m+1,m+1)$ passes through $(m+1,m)$ and $(m,m+1)$ via $m+1$ parallel spin choices in each direction, multiplying the conductance by $\frac{m+1}{2a}$ and giving $n(1 - \lambda_2(P)) \sim 2(m+1)\binom{a}{m}\binom{a}{m+1} e^{-(a^2+1)J}$.
4. **Exact finite-$J$ proof assembly:**
   - Proved the exact $(2t-1)$-step total-variation identity $\|P_\alpha^t(\sigma_0,\cdot) - \pi_J\|_{\mathrm{TV}} = \|\delta_{y(\sigma_0)} T_A^{2t-1} - \pi_A\|_{\mathrm{TV}}$ and strict positive semidefiniteness $T_A \succ 0$.
   - Eliminated non-symmetric modes of $P$ via exact Efron–Stein + orthogonality of $K_A K_B f \in \mathcal{H}_{\mathrm{sym}}$ to $\mathcal{H}_{\mathrm{sym}}^\perp$ ($\mathcal{E}_P(f,f) \ge \frac{1}{n}\|f\|^2$).
   - Removed the spurious $\ln(1/\pi_{\min}) = \Theta(a^2 J)$ factor in the random-scan mixing time upper bound via a uniform $J$-independent $n$-step hitting bound to $\{\mathbf{+1},\mathbf{-1}\}$ combined with the $L^2$ bound from $\mathbf{+1}$.
   - Obtained exact equality $\lim_{J\to\infty} \frac{n\, t_{\mathrm{mix}}(P_\alpha)}{t_{\mathrm{mix}}(P)} = \frac{a+1}{4} = \frac{n+2}{8} \to \infty$, disproving PC-652 completely.
5. **Complementary positive results:** Proved universal mixing-time ratio $\le 2 + \frac{6}{\ln 2}$ for all heterogeneous stars $K_{1,k}$ and arbitrary scan orders, and exact linear-mode Gauss–Seidel dominance + relaxation-time bound $n\, t_{\mathrm{rel}}(P_\alpha) \le t_{\mathrm{rel}}(P)$ for all graphs with $\Delta(G) \le 2$.
6. **Formal and computational verification:** Formalized the core algebraic, combinatorial, and resistance lemmas cleanly in standalone Lean 4.36.0 (`PC652Lemmas.lean`, zero warnings, zero `sorry`), and verified full $2^n$-state matrices, 140–150 digit `mpmath` spectral gaps, exact integer $t_{\mathrm{mix}}$ values up to $10^{20}$, stars, and $\Delta \le 2$ chains in `verify_pc652.py`.
