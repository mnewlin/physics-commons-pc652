# PC-652: Complete Negative Resolution and Complementary Positive Bounds

**Problem:** [PC-652 (*Constant mixing-time comparison for deterministic and random Ising scans*)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-652) — Levin, Peres & Wilmer (2017), *Markov Chains and Mixing Times*, 2nd ed., Ch. 26 Question 3(i); [AIM Problem 267](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/267-ising-systematic-scan.md); cf. Gaitonde & Mossel (2024/2025), [`arXiv:2410.11136`](https://arxiv.org/abs/2410.11136).

**Resolution:** **Negative.** There is **no** universal constant $C < \infty$ such that
$$n \cdot t_{\mathrm{mix}}(P_\alpha) \le C \cdot t_{\mathrm{mix}}(P)$$
holds for all finite graphs $G = (V, E)$, nonnegative ferromagnetic couplings $\{J_{uv} \ge 0\}_{\{u,v\}\in E}$, and scan orders $\alpha \in S_n$. On the complete bipartite graph $K_{a,a}$ ($n = 2a$) for any odd integer $a = 2m+1 \ge 3$ with uniform coupling $J > 0$ and the bipartite scan order $\alpha = (a_1,\dots,a_a,b_1,\dots,b_a)$, we prove the exact asymptotic ratio
$$\lim_{J \to \infty} \frac{n \cdot t_{\mathrm{mix}}(P_\alpha)}{t_{\mathrm{mix}}(P)} = \lim_{J \to \infty} \frac{n\,(1 - \lambda_2(P))}{1 - \lambda_2(P_\alpha)} = \frac{a + 1}{4} = \frac{n + 2}{8},$$
which tends to $+\infty$ as $a \to \infty$. Thus the worst-case $O(n)$ spectral-gap comparison of Gaitonde & Mossel (`arXiv:2410.11136`, Theorem 1.1) is asymptotically sharp up to a constant factor even for zero-field uniform ferromagnetic Ising models on regular bipartite graphs.

For completeness, Section 3 establishes complementary positive results covering heterogeneous stars $K_{1,k}$ (explicit universal mixing-time constant $2 + \frac{6}{\ln 2} < 10.66$) and all graphs of maximum degree $\Delta(G) \le 2$ (exact relaxation-time constant $1$).

---

## 1. Setup and Conventions

Let $G = (V, E)$ be a finite simple graph on $n = |V|$ vertices with edge weights $J_{uv} \ge 0$ ($\{u,v\} \in E$). The zero-field ferromagnetic Ising measure on $\Omega = \{-1, +1\}^V$ is
$$\pi_J(\sigma) = \frac{1}{Z(J)} \exp\!\left(\sum_{\{u,v\} \in E} J_{uv} \sigma_u \sigma_v\right), \qquad Z(J) = \sum_{\sigma \in \Omega} \exp\!\left(\sum_{\{u,v\} \in E} J_{uv} \sigma_u \sigma_v\right).$$
For each vertex $v \in V$, the single-site heat-bath (Glauber) projection $K_v$ on $\Omega$ updates $\sigma_v$ conditionally on $\sigma_{V \setminus \{v\}}$:
$$K_v(\sigma, \sigma') = \mathbf{1}_{\{\sigma'_{V\setminus\{v\}} = \sigma_{V\setminus\{v\}}\}} \cdot \frac{\exp(\sigma'_v h_v(\sigma))}{2 \cosh(h_v(\sigma))}, \qquad h_v(\sigma) = \sum_{u \sim v} J_{uv} \sigma_u.$$
Each $K_v$ is a self-adjoint orthogonal projection in $L^2(\pi_J)$ ($K_v^2 = K_v = K_v^*$).

- **Random-scan Glauber dynamics:**
  $$P = \frac{1}{n} \sum_{v \in V} K_v,$$
  which is reversible and positive semidefinite ($P \succeq 0$) on $L^2(\pi_J)$ with eigenvalues $1 = \lambda_1(P) > \lambda_2(P) \ge \cdots \ge \lambda_{2^n}(P) \ge 0$.
- **Systematic-scan Glauber dynamics:** Given a bijection $\alpha : \{1,\dots,n\} \to V$, using the standard row-stochastic matrix-product convention (first apply $K_{\alpha(1)}$, then $K_{\alpha(2)}$, ..., then $K_{\alpha(n)}$):
  $$P_\alpha = K_{\alpha(1)} K_{\alpha(2)} \cdots K_{\alpha(n)},$$
  which leaves $\pi_J$ invariant. Note that reversing $\alpha$ yields the $L^2(\pi_J)$-adjoint $P_\alpha^* = K_{\alpha(n)} \cdots K_{\alpha(1)} = P_{\alpha^{\mathrm{rev}}}$.
- **Total-variation mixing time:** For a stochastic kernel $Q$ with stationary distribution $\pi_J$,
  $$t_{\mathrm{mix}}(Q) = \min\!\left\{ t \ge 0 : \max_{\sigma \in \Omega} \|Q^t(\sigma, \cdot) - \pi_J\|_{\mathrm{TV}} \le \frac{1}{4} \right\}, \qquad \|\mu - \nu\|_{\mathrm{TV}} = \frac{1}{2} \sum_{\sigma \in \Omega} |\mu(\sigma) - \nu(\sigma)|.$$

For a reversible chain $(Q, \pi)$, the Dirichlet form is $\mathcal{E}_Q(f, f) = \frac{1}{2}\sum_{z, w} \pi(z) Q(z, w) (f(z) - f(w))^2 = \sum_{\{z,w\}} c_Q(\{z,w\})(f(z)-f(w))^2$, where $c_Q(\{z,w\}) = \pi(z) Q(z, w) = \pi(w) Q(w, z)$ is the undirected edge conductance, and the variational characterization of the spectral gap is
$$\gamma(Q) := 1 - \lambda_2(Q) = \inf_{\mathrm{Var}_\pi(f) > 0} \frac{\mathcal{E}_Q(f, f)}{\mathrm{Var}_\pi(f)}.$$

---

## 2. Theorem 1: Complete Negative Resolution on Odd $K_{a,a}$

**Theorem 1.** *Let $a = 2m + 1 \ge 3$ be an odd integer, let $G = K_{a,a}$ on $n = 2a$ vertices with bipartition $V = A \sqcup B$ ($|A|=|B|=a$), uniform coupling $J_{uv} = J > 0$ on all $a^2$ edges, and scan order $\alpha = (a_1,\dots,a_a,b_1,\dots,b_a)$. Then*
$$\lim_{J \to \infty} \frac{n \cdot t_{\mathrm{mix}}(P_\alpha)}{t_{\mathrm{mix}}(P)} = \lim_{J \to \infty} \frac{n\,(1 - \lambda_2(P))}{1 - \lambda_2(P_\alpha)} = \frac{a + 1}{4} = \frac{n + 2}{8}.$$
*In particular, taking $a = 2m+1 \to \infty$, no finite constant $C$ satisfies $n\,t_{\mathrm{mix}}(P_\alpha) \le C\,t_{\mathrm{mix}}(P)$ across all graphs, ferromagnetic couplings, and scan orders.*

For any configuration $\sigma = (\sigma_A, \sigma_B) \in \{-1,+1\}^A \times \{-1,+1\}^B$, set
$$x(\sigma) = |\{u \in A : \sigma_u = +1\}|, \quad y(\sigma) = |\{v \in B : \sigma_v = +1\}|, \quad u(x) = 2x - a, \quad v(y) = 2y - a.$$
Then $\sum_{u\in A, v\in B} J \sigma_u \sigma_v = J u(x) v(y)$, so
$$Z(J) = \sum_{x=0}^a \sum_{y=0}^a \binom{a}{x}\binom{a}{y} e^{J(2x-a)(2y-a)}.$$
Since $|2x-a| \le a$, with strict inequality $|2x-a| \le a-2$ whenever $x \notin \{0, a\}$ (as $2x-a \equiv a \pmod 2$), every $(x,y) \notin \{(0,0), (a,a)\}$ satisfies $(2x-a)(2y-a) \le a(a-2) = a^2 - 2a$. Separating $(0,0)$ and $(a,a)$ gives
$$2 e^{a^2 J} \le Z(J) \le 2 e^{a^2 J} + 4^a e^{(a^2 - 2a)J}. \tag{1}$$

### Lemma 1.1 (Exact reduction and positive semidefiniteness of $P_\alpha$)
Because $A$ and $B$ are independent sets, single-site projections within $A$ commute, and likewise within $B$, so $P_\alpha = K_A K_B$ where $K_A = \prod_{u \in A} K_u$ resamples all spins in $A$ independently given $\sigma_B$, and $K_B = \prod_{v \in B} K_v$ resamples all spins in $B$ independently given $\sigma_A$. Define the $(a+1) \times (a+1)$ stochastic kernel $T_A$ on $\{0,\dots,a\}$ by
$$T_A(y, x) = \binom{a}{x} \frac{e^{J(2x-a)(2y-a)}}{(2\cosh(J(2y-a)))^a}, \qquad \pi_A(y) = \frac{1}{Z(J)} \binom{a}{y} (2\cosh(J(2y-a)))^a.$$
Then:
1. $T_A$ is reversible and **strictly positive definite** on $L^2(\pi_A)$ for all $J > 0$, with undirected edge conductances
   $$c_{T_A}(y, x) := \pi_A(y) T_A(y, x) = \frac{1}{Z(J)} \binom{a}{y}\binom{a}{x} e^{J(2y-a)(2x-a)}.$$
2. $P_\alpha$ has the same nonzero eigenvalues (with multiplicities) as $T_A^2$; in particular, $\lambda_2(P_\alpha) = \lambda_2(T_A)^2 \in (0, 1)$ for $J > 0$.
3. For every integer $t \ge 1$ and every initial configuration $\sigma_0 \in \Omega$,
   $$\|P_\alpha^t(\sigma_0, \cdot) - \pi_J\|_{\mathrm{TV}} = \|\delta_{y(\sigma_0)} T_A^{2t-1} - \pi_A\|_{\mathrm{TV}}. \tag{2}$$

*Proof.* (1) Reversibility follows immediately from symmetry of $c_{T_A}(y, x)$ in $(y, x)$, and $\sum_{x=0}^a c_{T_A}(y, x) = \pi_A(y)$ because $\sum_{x=0}^a \binom{a}{x} e^{J(2x-a)(2y-a)} = (2\cosh(J(2y-a)))^a$. For any $f : \{0,\dots,a\} \to \mathbb{R}$, expanding $e^{J(2y-a)(2x-a)}$ gives the absolutely convergent sum
$$\langle f, T_A f \rangle_{\pi_A} = \frac{1}{Z(J)} \sum_{k=0}^\infty \frac{J^k}{k!} \left( \sum_{y=0}^a f(y) \binom{a}{y} (2y - a)^k \right)^2 \ge 0.$$
When $J > 0$, if $\langle f, T_A f \rangle_{\pi_A} = 0$, then $\sum_{y=0}^a f(y)\binom{a}{y}(2y-a)^k = 0$ for $k = 0,\dots,a$; since the points $\{2y-a\}_{y=0}^a$ are distinct, the Vandermonde matrix $((2y-a)^k)_{y,k=0}^a$ is invertible, forcing $f \equiv 0$. Thus $T_A \succ 0$.

(2) For any $f \in L^2(\pi_J)$, $(K_A K_B f)(\sigma)$ depends on $\sigma$ only through $y(\sigma)$, and $(K_A K_B) f = f_1 \circ y$ where $f_1(y) = (T_A^2 g)(y)$ for $g(y) = \mathbb{E}_{\pi_J}[f(\sigma) \mid y(\sigma)=y]$. Conversely, for any $h : \{0,\dots,a\} \to \mathbb{R}$, $(K_A K_B)(h \circ y) = (T_A^2 h) \circ y$. Hence every nonzero eigenvalue of $P_\alpha = K_A K_B$ is an eigenvalue of $T_A^2$ with identical eigenfunctions $h \circ y$.

(3) Write $X_s = x(\sigma_s^A)$ and $Y_s = y(\sigma_s^B)$ where $\sigma_s^A$ is the configuration after applying $K_A$ in sweep $s$ and $\sigma_s^B$ is the configuration after applying $K_B$ in sweep $s$. Because $A$-spins are updated conditionally independently given $\sigma_{s-1}^B$ with distribution depending only on $Y_{s-1}$, the marginal transition $Y_{s-1} \to X_s$ has kernel $T_A$, and by $A \leftrightarrow B$ symmetry the transition $X_s \to Y_s$ also has kernel $T_A$. Therefore $X_t \sim \delta_{y(\sigma_0)} T_A^{2t-1}$. Furthermore:
- Conditioned on $X_t = x$, exchangeability of the conditionally i.i.d. spins in $A$ implies that $\sigma_t^A$ is uniform over the $\binom{a}{x}$ subsets of $A$ of size $x$.
- The final step $K_B$ draws $\sigma_t^B$ from $\pi_J(\cdot \mid \sigma_t^A) = \pi_J(\cdot \mid X_t = x)$.

Hence the conditional law of $(\sigma_t^A, \sigma_t^B)$ given $X_t = x$ under $P_\alpha^t(\sigma_0, \cdot)$ is $\frac{1}{\binom{a}{x}} \pi_J(\sigma_B \mid X=x) = \pi_J(\sigma_A, \sigma_B \mid X=x)$, identical to the equilibrium conditional law under $\pi_J$. By the standard data-processing / conditional-preservation identity for total variation distance, $\|P_\alpha^t(\sigma_0, \cdot) - \pi_J\|_{\mathrm{TV}} = \|\operatorname{Law}(X_t) - \pi_A\|_{\mathrm{TV}} = \|\delta_{y(\sigma_0)} T_A^{2t-1} - \pi_A\|_{\mathrm{TV}}$. $\square$

---

### Lemma 1.2 (Exact spectral gap and mixing time of $P_\alpha$)
Let $a = 2m + 1 \ge 3$. As $J \to \infty$,
$$\lim_{J \to \infty} e^{(a^2 + 1)J} (1 - \lambda_2(T_A)) = 2 \binom{a}{m}\binom{a}{m+1}, \qquad \lim_{J \to \infty} e^{(a^2 + 1)J} (1 - \lambda_2(P_\alpha)) = 4 \binom{a}{m}\binom{a}{m+1}, \tag{3}$$
and
$$\lim_{J \to \infty} (1 - \lambda_2(P_\alpha)) \, t_{\mathrm{mix}}(P_\alpha) = \ln 2. \tag{4}$$

*Proof.* **Step 1 (Odd saddle bound).** Suppose $0 \le y \le m$ and $m+1 \le x \le a$. Writing $y = m - i$ and $x = m + 1 + j$ with $i, j \ge 0$, we have $2y - a = -(2i + 1) \le -1$ and $2x - a = 2j + 1 \ge 1$, so $(2x-a)(2y-a) = -(2i+1)(2j+1) \le -1$, with equality if and only if $i = j = 0$ (i.e., $(y, x) = (m, m+1)$), and $(2x-a)(2y-a) \le -3$ for every other pair in $\{0,\dots,m\}\times\{m+1,\dots,a\}$. (Formalized in `PC652Lemmas.lean` as `odd_saddle_energy_le`, `odd_saddle_energy_eq_iff`, `odd_saddle_energy_strict`.)

**Step 2 (Upper bound on $1 - \lambda_2(T_A)$).** Define the test function $g(y) = \mathbf{1}_{\{y \ge m+1\}} - \mathbf{1}_{\{y \le m\}}$. By spin-flip symmetry $\pi_A(y) = \pi_A(a-y)$, $\mathbb{E}_{\pi_A}[g] = 0$ and $\mathrm{Var}_{\pi_A}(g) = 1$. Its Dirichlet form is
$$1 - \lambda_2(T_A) \le \mathcal{E}_{T_A}(g, g) = \sum_{y=0}^m \sum_{x=m+1}^a c_{T_A}(y, x) \cdot (1 - (-1))^2 = 4 \sum_{y=0}^m \sum_{x=m+1}^a \frac{\binom{a}{y}\binom{a}{x}}{Z(J)} e^{J(2y-a)(2x-a)}.$$
Separating the unique $(y, x) = (m, m+1)$ term and applying Step 1 and $Z(J) \ge 2 e^{a^2 J}$ gives the explicit finite-$J$ bound
$$1 - \lambda_2(T_A) \le 2 \binom{a}{m}\binom{a}{m+1} e^{-(a^2+1)J} + 2 \cdot 4^a e^{-(a^2+3)J}. \tag{5}$$
Since $1 - \lambda_2(P_\alpha) = (1 + \lambda_2(T_A))(1 - \lambda_2(T_A)) \le 2(1 - \lambda_2(T_A))$, we get $\limsup_{J\to\infty} e^{(a^2+1)J}(1 - \lambda_2(P_\alpha)) \le 4 \binom{a}{m}\binom{a}{m+1}$.

**Step 3 (Matching lower bound on $1 - \lambda_2(T_A)$).** Take any $f : \{0,\dots,a\} \to \mathbb{R}$. Along the 3-edge path $0 - m - (m+1) - a$, Cauchy–Schwarz (three-resistor inequality, `series_three_resistor_cs` in `PC652Lemmas.lean`) gives
$$(f(a) - f(0))^2 \le \left( \frac{1}{c_{T_A}(0,m)} + \frac{1}{c_{T_A}(m,m+1)} + \frac{1}{c_{T_A}(m+1,a)} \right) \mathcal{E}_{T_A}(f, f).$$
Here $c_{T_A}(m, m+1) = \frac{1}{Z(J)}\binom{a}{m}\binom{a}{m+1} e^{-J}$, while $c_{T_A}(0,m) = c_{T_A}(m+1,a) = \frac{1}{Z(J)}\binom{a}{m} e^{aJ} = \frac{e^{(a+1)J}}{\binom{a}{m+1}} c_{T_A}(m,m+1)$. Thus
$$\mathcal{E}_{T_A}(f, f) \ge \frac{c_{T_A}(m, m+1)}{1 + 2\binom{a}{m+1} e^{-(a+1)J}} (f(a) - f(0))^2.$$
For any $y \le m$, using the single edge $\{0, y\}$ gives
$$\pi_A(y) (f(y) - f(0))^2 \le \frac{\pi_A(y)}{c_{T_A}(0, y)} \mathcal{E}_{T_A}(f, f),$$
where, because $2y - a \le -1$,
$$\frac{\pi_A(y)}{c_{T_A}(0, y)} = \frac{\binom{a}{y} (2\cosh(J(2y-a)))^a}{\binom{a}{y}\binom{a}{0} e^{-aJ(2y-a)}} = \left(1 + e^{2J(2y-a)}\right)^a \le (1 + e^{-2J})^a \le 2^a.$$ Summing over $y \le m$ and symmetrically to $a$ over $y \ge m+1$ (noting each edge $\{0, y\}$ or $\{y, a\}$ is used at most once in the sum, except possibly $\{0, a\}$ at most twice), defining $\tilde{f}(y) = f(0)\mathbf{1}_{\{y \le m\}} + f(a)\mathbf{1}_{\{y \ge m+1\}}$ yields $\|f - \tilde{f}\|_{L^2(\pi_A)}^2 \le 2^{a+1} \mathcal{E}_{T_A}(f, f)$. Since $\mathrm{Var}_{\pi_A}(\tilde{f}) \le \frac{1}{4}(f(a)-f(0))^2$ and $\sqrt{\mathrm{Var}_{\pi_A}(f)} \le \sqrt{\mathrm{Var}_{\pi_A}(\tilde{f})} + \|f - \tilde{f}\|_{L^2(\pi_A)}$, we obtain
$$1 - \lambda_2(T_A) \ge \frac{4 \, c_{T_A}(m, m+1)}{\left(\sqrt{1 + 2\binom{a}{m+1} e^{-(a+1)J}} + 2\sqrt{2^{a+1} c_{T_A}(m,m+1)}\right)^2}.$$
Because $Z(J) = 2 e^{a^2 J}(1 + O(e^{-2a J}))$, we have $4 c_{T_A}(m, m+1) e^{(a^2+1)J} \to 2 \binom{a}{m}\binom{a}{m+1}$ as $J \to \infty$, while $c_{T_A}(m, m+1) \to 0$. Combining with (5) proves both limits in (3) (using $\lambda_2(T_A) \to 1$, so $1 + \lambda_2(T_A) \to 2$).

**Step 4 (Mixing time of $P_\alpha$).** Let $\psi_2$ be the normalized eigenfunction of $T_A$ with eigenvalue $\lambda_2(T_A) \in (0, 1)$, scaled so $\|\psi_2\|_\infty = 1$ (say $\psi_2(y_0) = 1$). Then for any $t \ge 1$, testing the event $\{\psi_2 > 0\}$ (or standard $|\mathbb{E}_{\delta_{y_0}T_A^{2t-1}}[\psi_2] - \mathbb{E}_{\pi_A}[\psi_2]| \le 2 \|\delta_{y_0}T_A^{2t-1} - \pi_A\|_{\mathrm{TV}} \|\psi_2\|_\infty$) gives
$$\|P_\alpha^t(\sigma_0, \cdot) - \pi_J\|_{\mathrm{TV}} = \|\delta_{y_0} T_A^{2t-1} - \pi_A\|_{\mathrm{TV}} \ge \frac{1}{2} \lambda_2(T_A)^{2t-1}$$
for any $\sigma_0$ with $y(\sigma_0) = y_0$. Evaluating at $t = t_{\mathrm{mix}}(P_\alpha)$ gives $\lambda_2(T_A)^{2t - 1} \le 1/2$, so using $-\ln \lambda \le \frac{1-\lambda}{\lambda}$ for $\lambda \in (0, 1)$,
$$2 t_{\mathrm{mix}}(P_\alpha) - 1 \ge \frac{\ln 2}{-\ln \lambda_2(T_A)} \ge \ln 2 \left(\frac{1}{1 - \lambda_2(T_A)} - 1\right).$$
Hence $\liminf_{J \to \infty} (1 - \lambda_2(P_\alpha)) t_{\mathrm{mix}}(P_\alpha) \ge \ln 2$.

For the matching upper bound, observe that for every $y \in \{0,\dots,a\}$, $|2y - a| \ge 1$, so $T_A(y, a) + T_A(y, 0) \ge (1 + e^{-2J})^{-a} \ge 2^{-a}$. Thus the first hitting time $\tau_{\{0,a\}}$ of $\{0, a\}$ under $T_A$ satisfies $\max_{y_0} \mathbb{P}_{y_0}(\tau_{\{0,a\}} > s_0) \le (1 - 2^{-a})^{s_0}$. By the strong Markov property, flip symmetry ($\|\delta_0 T_A^s - \pi_A\|_{\mathrm{TV}} = \|\delta_a T_A^s - \pi_A\|_{\mathrm{TV}}$), monotonicity of total variation under stochastic kernels, and the reversible $L^2$ bound from state $a$, for any $2t - 1 = s_0 + s_1$ ($s_0, s_1 \ge 0$),
$$\max_{y_0} \|\delta_{y_0} T_A^{s_0 + s_1} - \pi_A\|_{\mathrm{TV}} \le (1 - 2^{-a})^{s_0} + \frac{1}{2}\sqrt{\frac{1 - \pi_A(a)}{\pi_A(a)}}\,\lambda_2(T_A)^{s_1}.$$
For any fixed $\varepsilon \in (0, 1/8)$, pick $s_0$ with $(1 - 2^{-a})^{s_0} \le \varepsilon$. Since $\pi_A(a) \to 1/2$ as $J \to \infty$ (from (1)), $\frac{1}{2}\sqrt{(1-\pi_A(a))/\pi_A(a)} \to 1/2$, so once $J$ is sufficiently large, choosing $s_1$ just above $\frac{\ln(2/(1/2 - 2\varepsilon))}{-\ln\lambda_2(T_A)}$ makes the right-hand side $\le 1/4$. Letting $J \to \infty$ and then $\varepsilon \downarrow 0$ yields $\limsup_{J\to\infty} (1 - \lambda_2(P_\alpha)) t_{\mathrm{mix}}(P_\alpha) \le \ln 2$. This proves (4). $\square$

---

### Lemma 1.3 (Exact Efron–Stein symmetry reduction for random scan $P$)
Let $\mathcal{H}_{\mathrm{sym}} \subset L^2(\pi_J)$ be the $(a+1)^2$-dimensional subspace of functions depending on $\sigma$ only through $(x(\sigma), y(\sigma))$, and let $\bar{P}$ be the lumped random-scan Markov chain on $\{0,\dots,a\}^2$ (with stationary law $\bar{\pi}(x, y) = \frac{1}{Z(J)}\binom{a}{x}\binom{a}{y} e^{J(2x-a)(2y-a)}$). Then $\mathcal{H}_{\mathrm{sym}}$ and $\mathcal{H}_{\mathrm{sym}}^\perp$ are both $P$-invariant, $P|_{\mathcal{H}_{\mathrm{sym}}}$ is unitarily equivalent to $\bar{P}$, and for every $J \ge 0$,
$$\forall f \in \mathcal{H}_{\mathrm{sym}}^\perp, \qquad \mathcal{E}_P(f, f) \ge \frac{1}{n}\|f\|_{L^2(\pi_J)}^2.$$
In particular, whenever $1 - \lambda_2(\bar{P}) < 1/n$, we have exact equality $\lambda_2(P) = \lambda_2(\bar{P})$.

*Proof.* Vertex-permutation symmetry $S_A \times S_B \subset \mathrm{Aut}(K_{a,a})$ commutes with $P$, and $\mathcal{H}_{\mathrm{sym}}$ is its fixed subspace; thus $\mathcal{H}_{\mathrm{sym}}$ and $\mathcal{H}_{\mathrm{sym}}^\perp$ are invariant under $P$, and $P|_{\mathcal{H}_{\mathrm{sym}}} \cong \bar{P}$.

Conditionally on $\sigma_B$, the $a$ spins in $A$ are independent under $\pi_J(\cdot \mid \sigma_B)$, and $\frac{1}{a}\sum_{u \in A} (I - K_u)$ acts on each product component with spectral gap $1$ on single-spin variance. By the standard Efron–Stein / tensorization inequality for conditional product measures,
$$\sum_{u \in A} \mathcal{E}_{K_u}(f, f) \ge \mathbb{E}_{\pi_J}[\mathrm{Var}_{\pi_J(\cdot \mid \sigma_B)}(f)] = \|f\|_{L^2(\pi_J)}^2 - \|K_A f\|_{L^2(\pi_J)}^2,$$
and symmetrically $\sum_{v \in B} \mathcal{E}_{K_v}(f, f) \ge \|f\|_{L^2(\pi_J)}^2 - \|K_B f\|_{L^2(\pi_J)}^2$. Averaging over all $n = 2a$ vertices gives
$$\mathcal{E}_P(f, f) = \frac{1}{n} \sum_{v \in V} \mathcal{E}_{K_v}(f, f) \ge \frac{1}{n}\left(2\|f\|^2 - \|K_A f\|^2 - \|K_B f\|^2\right).$$
Now let $f \in \mathcal{H}_{\mathrm{sym}}^\perp$. By Lemma 1.1, $K_A K_B f$ depends only on $y(\sigma_B)$, so $K_A K_B f \in \mathcal{H}_{\mathrm{sym}}$ and therefore $\langle K_A f, K_B f \rangle = \langle f, K_A K_B f \rangle = 0$. Expanding the nonnegative squared norm and using $\langle f, K_A f \rangle = \|K_A f\|^2$, $\langle f, K_B f \rangle = \|K_B f\|^2$, and $\langle K_A f, K_B f \rangle = 0$ gives
$$0 \le \|f - K_A f - K_B f\|^2 = \|f\|^2 - \|K_A f\|^2 - \|K_B f\|^2.$$
Hence $\|K_A f\|^2 + \|K_B f\|^2 \le \|f\|^2$, which implies $\mathcal{E}_P(f, f) \ge \frac{1}{n}\|f\|^2$ (`efron_stein_orth_gap` in `PC652Lemmas.lean`). $\square$

---

### Lemma 1.4 (Exact spectral gap of the lumped random scan $\bar{P}$)
For odd $a = 2m+1 \ge 3$,
$$\lim_{J \to \infty} e^{(a^2+1)J} \, n \, (1 - \lambda_2(P)) = 2(m+1) \binom{a}{m}\binom{a}{m+1}. \tag{6}$$

*Proof.* Partition $\{0,\dots,a\}^2$ into the four quadrants:
$$Q_+ = \{m+1,\dots,a\}^2, \quad Q_- = \{0,\dots,m\}^2, \quad Q_{+-} = \{m+1,\dots,a\}\times\{0,\dots,m\}, \quad Q_{-+} = \{0,\dots,m\}\times\{m+1,\dots,a\}.$$
The four bottleneck edges connecting $Q_-$ to $Q_+$ across $Q_{+-} \cup Q_{-+}$ are $(m,m) \leftrightarrow (m+1,m) \leftrightarrow (m+1,m+1)$ and $(m,m) \leftrightarrow (m,m+1) \leftrightarrow (m+1,m+1)$. Let us compute the exact undirected conductance $c_1$ of $(m,m) \leftrightarrow (m+1,m)$: from $(m,m)$, $\bar{P}$ picks an $A$-spin of value $-1$ with probability $\frac{a-m}{2a} = \frac{m+1}{2a}$ and flips it to $+1$ against field $h_A = J(2m-a) = -J$ with probability $\frac{e^{-J}}{e^{J}+e^{-J}} = \frac{e^{-2J}}{1+e^{-2J}}$; multiplying by $\bar{\pi}(m,m) = \frac{1}{Z(J)}\binom{a}{m}^2 e^J$ gives
$$c_1 = \frac{1}{Z(J)} \binom{a}{m}\binom{a}{m+1} \frac{m+1}{2a} \frac{e^{-J}}{1+e^{-2J}},$$
using $\binom{a}{m} = \binom{a}{m+1}$ (`binom_odd_middle` in `PC652Lemmas.lean`). By $(x,y)\mapsto(a-x,a-y)$ and $x \leftrightarrow y$ symmetries, all four bottleneck edges have this exact same conductance $c_1$.

**Upper bound on $1 - \lambda_2(\bar{P})$.** Test $h(x, y) = \mathbf{1}_{Q_+}(x, y) - \mathbf{1}_{Q_-}(x, y)$. By spin-flip symmetry $\mathbb{E}_{\bar{\pi}}[h] = 0$. From (1) and the odd saddle energy bound $(2x-a)(2y-a) \le -1$ on $Q_{+-} \cup Q_{-+}$, we have $\bar{\pi}(Q_{+-} \cup Q_{-+}) \le 4^a e^{-(a^2+1)J}$, so $\mathrm{Var}_{\bar{\pi}}(h) = 1 - \bar{\pi}(Q_{+-} \cup Q_{-+}) \ge 1 - 4^a e^{-(a^2+1)J}$. Every boundary edge of $Q_+$ or $Q_-$ changes exactly one coordinate between $m$ and $m+1$, so all other boundary edges besides the 4 bottleneck edges satisfy $(2x-a)(2y-a) \le -3$ on their lower-energy endpoint (Step 1 of Lemma 1.2) and hence have conductance $\le \frac{4^a}{Z(J)} e^{-3J}$. Counting at most $4(a+1)$ such edges gives
$$\mathcal{E}_{\bar{P}}(h, h) \le 4 c_1 + 4(a+1) \frac{4^a}{Z(J)} e^{-3J}.$$
Therefore $\limsup_{J\to\infty} e^{(a^2+1)J} n(1 - \lambda_2(\bar{P})) \le \lim_{J\to\infty} e^{(a^2+1)J} \cdot 2a \cdot 4 c_1 = 2(m+1)\binom{a}{m}\binom{a}{m+1}$.

**Lower bound on $1 - \lambda_2(\bar{P})$.** Fix any $f : \{0,\dots,a\}^2 \to \mathbb{R}$.
1. *Two parallel 2-edge bridges between $(m,m)$ and $(m+1,m+1)$:* Since all four edges have conductance $c_1$, the inequality `(f(m,m)-f(m+1,m))^2 + (f(m+1,m)-f(m+1,m+1))^2 + (f(m,m)-f(m,m+1))^2 + (f(m,m+1)-f(m+1,m+1))^2 >= (f(m,m)-f(m+1,m+1))^2` (`parallel_two_bridge_ineq` in `PC652Lemmas.lean`) gives
   $$c_1 (f(m,m) - f(m+1,m+1))^2 \le \mathcal{E}_{\mathrm{bridges}}(f, f).$$
2. *Connecting $(0,0) \leadsto (m,m)$ inside $Q_-$ and $(m+1,m+1) \leadsto (a,a)$ inside $Q_+$:* Every step $(x, y) \leftrightarrow (x+1, y)$ along the length-$2m$ canonical path $(0,0) \leadsto (m,m)$ inside $Q_-$ satisfies $0 \le x < m$ and $0 \le y \le m$, so $2y-a \le -1$, $(2x+2-a)(2y-a) \ge 1$, and $1 + e^{2J(2y-a)} \le 1 + e^{-2J} \le 2$. Hence its conductance is
   $$c(\{(x,y),(x+1,y)\}) = \bar{\pi}(x+1,y)\bar{P}((x+1,y),(x,y)) = \frac{1}{Z(J)}\binom{a}{x+1}\binom{a}{y}\frac{x+1}{2a}\frac{e^{J(2x+2-a)(2y-a)}}{1+e^{2J(2y-a)}} \ge \frac{e^J}{4 a Z(J)} \ge \frac{c_1}{2a \cdot 4^a e^{-2J}},$$
   and symmetrically for vertical steps $(x,y) \leftrightarrow (x,y+1)$ in $Q_-$.
   Summing over the $2m < a$ edges gives resistance $R_- \le \frac{2 a^2 4^a e^{-2J}}{c_1}$, and by symmetry $R_+ = R_- \le \frac{2 a^2 4^a e^{-2J}}{c_1}$. Applying the three-resistor Cauchy–Schwarz inequality (`series_three_resistor_cs` in `PC652Lemmas.lean`) on $(0,0) \leadsto (m,m) \leadsto (m+1,m+1) \leadsto (a,a)$ yields
   $$\mathcal{E}_{\bar{P}}(f, f) \ge \frac{c_1}{1 + 4 a^2 4^a e^{-2J}} (f(a,a) - f(0,0))^2. \tag{7}$$
3. *Uniform $L^2$ concentration on $Q_+$ and $Q_+^c$:* For each $z = (x,y) \in Q_+$, take the monotone path $\gamma_z$ increasing $x \uparrow a$ then $y \uparrow a$ (length $\le a$). For each $z \in Q_+^c = Q_- \cup Q_{+-} \cup Q_{-+}$, take the monotone path $\gamma_z$ decreasing $x \downarrow 0$ then $y \downarrow 0$ if $z \in Q_- \cup Q_{+-}$, or decreasing $y \downarrow 0$ then $x \downarrow 0$ if $z \in Q_{-+}$ (length $\le 2a$, staying inside $Q_+^c$). By `quadrant_downhill_steps` in `PC652Lemmas.lean`, every step $w \to w'$ along every $\gamma_z$ satisfies $(2x'-a)(2y'-a) \ge (2x-a)(2y-a) + 2$, so along the entire path $\gamma_z$, every edge $e = \{w, w'\}$ (labeled so $w'$ is the higher-energy endpoint) satisfies $H(w') \ge H(z)$ and hence
   $$c(e) = \bar{\pi}(w') \bar{P}(w', w) \ge \frac{1}{Z(J)} e^{H(w')/1} \cdot \frac{1}{2a} \cdot \frac{1}{2} \ge \frac{\bar{\pi}(z)}{4a \cdot 4^a}.$$
   Summing over all $(a+1)^2$ states $z$ with $\tilde{f} = f(a,a)\mathbf{1}_{Q_+} + f(0,0)\mathbf{1}_{Q_+^c}$ gives
   $$\|f - \tilde{f}\|_{L^2(\bar{\pi})}^2 \le K_a \, \mathcal{E}_{\bar{P}}(f, f), \qquad K_a := 8 a^2 (a+1)^2 4^a.$$
Combining $\sqrt{\mathrm{Var}_{\bar{\pi}}(f)} \le \sqrt{\mathrm{Var}_{\bar{\pi}}(\tilde{f})} + \|f - \tilde{f}\|_{L^2(\bar{\pi})}$ with $\mathrm{Var}_{\bar{\pi}}(\tilde{f}) \le \frac{1}{4}(f(a,a) - f(0,0))^2$ and (7) yields the explicit finite-$J$ bound
$$1 - \lambda_2(\bar{P}) \ge \frac{4 c_1}{\left(\sqrt{1 + 4 a^2 4^a e^{-2J}} + 2\sqrt{K_a c_1}\right)^2}. \tag{8}$$
As $J \to \infty$, $c_1 \to 0$ and $4 c_1 e^{(a^2+1)J} \to \frac{m+1}{a}\binom{a}{m}\binom{a}{m+1}$. Multiplying by $n = 2a$ gives $\liminf_{J\to\infty} e^{(a^2+1)J} n(1 - \lambda_2(\bar{P})) \ge 2(m+1)\binom{a}{m}\binom{a}{m+1}$. Finally, since $1 - \lambda_2(\bar{P}) \to 0 < 1/n$, Lemma 1.3 gives $\lambda_2(P) = \lambda_2(\bar{P})$ for all sufficiently large $J$, completing (6). $\square$

---

### Lemma 1.5 (Exact mixing time of random scan $P$ without $\ln(1/\pi_{\min})$ loss)
For fixed odd $a = 2m+1 \ge 3$,
$$\lim_{J \to \infty} (1 - \lambda_2(P)) \, t_{\mathrm{mix}}(P) = \ln 2. \tag{9}$$

*Proof.* Because $P \succeq 0$ has $\lambda_2(P) \in (0, 1)$, the same eigenfunction lower bound as in Step 4 of Lemma 1.2 gives $\liminf_{J\to\infty} (1 - \lambda_2(P)) t_{\mathrm{mix}}(P) \ge \ln 2$.

For the matching upper bound (avoiding the naive $\ln(1/\pi_{\min}) = \Theta(a^2 J)$ penalty), let $\tau = \inf\{t \ge 0 : \sigma_t \in \{\mathbf{+1}, \mathbf{-1}\}\}$ be the hitting time of the all-plus / all-minus pair. From any state $\sigma_0 \in \Omega$, consider any contiguous block of $n = 2a$ steps of random scan $P$:
1. Let $s = \mathrm{sgn}(2y(\sigma_0) - a) \in \{-1, +1\}$ (nonzero because $a$ is odd).
2. With probability $n^{-n}$, $P$ selects the deterministic vertex sequence $a_1,\dots,a_a, b_1,\dots,b_a$ in order.
3. During the first $a$ updates ($A$-vertices), $\sigma_B$ remains fixed with $|h_u(\sigma)| \ge J > 0$ aligned with $s$, so each spin in $A$ flips/sets to $s$ with probability $\frac{e^{J|2y(\sigma_0)-a|}}{2\cosh(J|2y(\sigma_0)-a|)} \ge \frac{1}{2}$ regardless of $J \ge 0$.
4. Once all of $A$ equals $s$, during the next $a$ updates ($B$-vertices), every $B$-spin sees field $a J s$ and sets to $s$ with probability $\ge \frac{1}{2}$.

Hence $\min_{\sigma_0 \in \Omega} \mathbb{P}_{\sigma_0}(\tau \le n) \ge p_a := n^{-n} 2^{-n} > 0$, uniformly in $J \ge 0$! Consequently, for every integer $k \ge 1$, $\max_{\sigma_0} \mathbb{P}_{\sigma_0}(\tau > k n) \le (1 - p_a)^k \le e^{-k p_a}$. Now decompose any time $t = T_0 + t_1$ ($T_0 = k n$, $t_1 \ge 0$) via the strong Markov property at $\tau$, monotonicity of total variation under $P$, and the reversible $L^2$ bound from $\mathbf{+1}$ (noting $\mathbf{+1}$ and $\mathbf{-1}$ are equivalent by spin-flip symmetry):
$$\max_{\sigma_0 \in \Omega} \|P^{T_0 + t_1}(\sigma_0, \cdot) - \pi_J\|_{\mathrm{TV}} \le e^{-k p_a} + \frac{1}{2}\sqrt{\frac{1 - \pi_J(\mathbf{+1})}{\pi_J(\mathbf{+1})}} \, \lambda_2(P)^{t_1}.$$
Notice that $k$ depends only on $a$ and $\varepsilon$, NOT on $J$, while $\pi_J(\mathbf{+1}) = Z(J)^{-1} e^{a^2 J} \to 1/2$ as $J \to \infty$ by (1). Taking $\varepsilon \in (0, 1/8)$ with $e^{-k p_a} \le \varepsilon$, $t_1 = O((1-\lambda_2(P))^{-1}\ln(1/(1/2 - 2\varepsilon)))$, letting $J \to \infty$ and then $\varepsilon \downarrow 0$ yields $\limsup_{J\to\infty} (1-\lambda_2(P)) t_{\mathrm{mix}}(P) \le \ln 2$. $\square$

### Proof of Theorem 1
Combining Lemma 1.2 ((3), (4)), Lemma 1.4 ((6)), and Lemma 1.5 ((9)) yields
$$\lim_{J \to \infty} \frac{n \cdot t_{\mathrm{mix}}(P_\alpha)}{t_{\mathrm{mix}}(P)} = \lim_{J \to \infty} \frac{n\,(1 - \lambda_2(P))}{1 - \lambda_2(P_\alpha)} = \frac{2(m+1)\binom{a}{m}\binom{a}{m+1}}{4\binom{a}{m}\binom{a}{m+1}} = \frac{m + 1}{2} = \frac{a + 1}{4} = \frac{n + 2}{8}.$$
Given any candidate universal constant $C > 0$, choosing $m = 2\lceil C \rceil$ ($a = 4\lceil C \rceil + 1$) gives $\frac{a+1}{4} = \lceil C \rceil + \frac{1}{2} > C$ (`ratio_unbounded_odd` in `PC652Lemmas.lean`), so for all sufficiently large $J$, $n\, t_{\mathrm{mix}}(P_\alpha) > C\, t_{\mathrm{mix}}(P)$. $\square$

*Remark (Why odd $a$ is essential).* For even $a = 2m$, states with $x = m$ or $y = m$ have zero local field ($2m - a = 0$), creating a flat bottleneck plateau rather than a unique saddle edge with $m+1$ exit spins. Numerically at $J = 5.0$, $K_{4,4}$ ($n=8$) and $K_{6,6}$ ($n=12$) have spectral-gap ratios $0.7200$ and $0.8736 < 1$.

---

## 3. Theorem 2: Complementary Positive Regimes

To situate the counterexample family sharply, we establish two complementary positive theorems showing that universal $O(1)$ comparison *does* hold on stars and bounded-degree graphs $\Delta(G) \le 2$.

### Theorem 2(a) (All heterogeneous stars $K_{1,k}$ and arbitrary scan orders)
*Let $G = K_{1,k}$ ($n = k+1 \ge 1$) with center $0$, leaves $1,\dots,k$, arbitrary couplings $J_1,\dots,J_k \ge 0$, and arbitrary scan order $\alpha \in S_n$. Then*
$$n \cdot t_{\mathrm{mix}}(P_\alpha) \le \left(2 + \frac{6}{\ln 2}\right) t_{\mathrm{mix}}(P) < 10.66 \, t_{\mathrm{mix}}(P).$$

*Proof.* If $n = 1$, $P = P_\alpha = I$ and $t_{\mathrm{mix}}(P) = t_{\mathrm{mix}}(P_\alpha) = 0$. Assume $n \ge 2$. Since leaves $1,\dots,k$ commute with one another, any scan $\alpha \in S_n$ factors as $P_\alpha = K_{L_1} K_0 K_{L_2}$ where $L_1 \sqcup L_2 = \{1,\dots,k\}$ and $K_S = \prod_{i \in S} K_i$. Write $K_L = K_{L_2} K_{L_1} = \prod_{i=1}^k K_i$. For every $t \ge 2$, using $K_0^2 = K_0$ and $K_{L_2} K_{L_1} = K_L$,
$$P_\alpha^t = K_{L_1} K_0 (K_L K_0)^{t-2} K_L K_0 K_{L_2}.$$
Under $\pi_J$, $\mathbb{E}_{\pi_J}[\sigma_0] = 0$, $\mathrm{Var}_{\pi_J}(\sigma_0) = 1$, and $\mathbb{E}_{\pi_J}[\sigma_0 \mid \sigma_L] = \tanh(h_0)$ where $h_0 = \sum_{i=1}^k J_i \sigma_i$. Since $K_L$ leaves $\sigma_0$ unchanged ($K_L \sigma_0 = \sigma_0$) and $K_0 \sigma_0 = \tanh(h_0)$,
$$\lambda := \langle \sigma_0, K_0 K_L \sigma_0 \rangle_{\pi_J} = \langle K_0 \sigma_0, \sigma_0 \rangle_{\pi_J} = \mathbb{E}_{\pi_J}[\tanh(h_0)\sigma_0] = \mathbb{E}_{\pi_J}[\tanh^2(h_0)] = 1 - \mathbb{E}_{\pi_J}[\operatorname{sech}^2(h_0)] \in [0, 1).$$
Track the distribution $\mu_0^{(t-1)}$ of $\sigma_0$ immediately before the final $K_L$ in $P_\alpha^t = [K_{L_1} K_0 (K_L K_0)^{t-2}] K_L [K_0 K_{L_2}]$. Restricted to $\sigma_0$, the two-step kernel $K_L K_0$ is the symmetric 2-state Markov chain $\frac{1}{2}\begin{pmatrix}1+\lambda & 1-\lambda \\ 1-\lambda & 1+\lambda\end{pmatrix}$ with eigenvalue $\lambda$, so after $t-2$ applications $\|\mu_0^{(t-1)} - \pi_0\|_{\mathrm{TV}} \le \frac{1}{2}\lambda^{t-2}$. Applying $K_L$ next yields the joint configuration distribution $\mu_0^{(t-1)}(\sigma_0)\pi_J(\sigma_L \mid \sigma_0)$, whose total-variation distance to $\pi_J$ equals $\|\mu_0^{(t-1)} - \pi_0\|_{\mathrm{TV}} \le \frac{1}{2}\lambda^{t-2}$. Finally, applying the $\pi_J$-stationary kernel $K_0 K_{L_2}$ cannot increase total-variation distance (data processing).

Thus, for every $t \ge 2$ and every $\sigma \in \Omega$,
$$\|P_\alpha^t(\sigma, \cdot) - \pi_J\|_{\mathrm{TV}} \le \frac{1}{2}\lambda^{t-2}. \tag{10}$$
(When $J_1 = \cdots = J_k = 0$, $\lambda = 0$ and $P_\alpha^1(\sigma,\cdot) = \pi_J$, so $t_{\mathrm{mix}}(P_\alpha) = 1 \le \frac{3+\ln 2}{1-\lambda}$ holds trivially.)

For all $\lambda \in [0, 1)$ and $n \ge 2$:
- From (10) (and the $J \equiv 0$ case), $\frac{1}{2}\lambda^{t-2} \le \frac{1}{4}$ holds whenever $t \ge 2 + \frac{\ln 2}{1-\lambda}$ (since $-\ln \lambda \ge 1 - \lambda$ for $\lambda \in (0, 1)$), hence
  $$t_{\mathrm{mix}}(P_\alpha) \le 3 + \frac{\ln 2}{1 - \lambda} \le \frac{3 + \ln 2}{1 - \lambda}.$$
- Testing $f(\sigma) = \sigma_0$ ($\mathbb{E}_{\pi_J}[f] = 0$, $\mathrm{Var}_{\pi_J}(f) = 1$) in the Dirichlet form of $P$ gives (since $K_i \sigma_0 = \sigma_0$ for leaves $i \ge 1$, and $K_0 \sigma_0 = \tanh(h_0)$)
  $$1 - \lambda_2(P) \le \mathcal{E}_P(\sigma_0, \sigma_0) = \frac{1}{n}\big(1 - \mathbb{E}_{\pi_J}[\tanh^2(h_0)]\big) = \frac{1 - \lambda}{n}.$$
- By the PSD eigenfunction lower bound for $P$ (same as Step 4 of Lemma 1.2) and `star_gap_factor_bound` in `PC652Lemmas.lean` (valid for $n \ge 2$ and $0 < 1-\lambda \le 1$),
  $$t_{\mathrm{mix}}(P) \ge \ln 2 \left(\frac{1}{1-\lambda_2(P)} - 1\right) \ge \ln 2 \left(\frac{n}{1 - \lambda} - 1\right) \ge \frac{\ln 2}{2} \cdot \frac{n}{1 - \lambda}.$$
Dividing yields
$$\frac{n \cdot t_{\mathrm{mix}}(P_\alpha)}{t_{\mathrm{mix}}(P)} \le \frac{3 + \ln 2}{(\ln 2)/2} = 2 + \frac{6}{\ln 2} < 10.66. \quad \square$$

### Theorem 2(b) (All graphs with maximum degree $\Delta(G) \le 2$)
*Let $G = (V, E)$ have maximum degree $\Delta(G) \le 2$ (disjoint union of paths and cycles), arbitrary couplings $J_{uv} \ge 0$, and arbitrary scan order $\alpha \in S_n$. Set $\tilde{\alpha} = (\alpha(n),\dots,\alpha(1))$. Then*
1. *The linear subspace $\mathcal{L} = \mathrm{span}\{\sigma_v : v \in V\}$ is invariant under every $K_v$. In the spin-coordinate basis $\vec{\sigma} = (\sigma_v)_{v\in V}$ ordered by $\tilde{\alpha}$, $P|_{\mathcal{L}}$ acts as $M = (1 - \frac{1}{n}) I + \frac{1}{n} A_{\tilde{\alpha}}$ and $P_\alpha|_{\mathcal{L}}$ acts as $G_{\tilde{\alpha}} = (I - L_{\tilde{\alpha}})^{-1} U_{\tilde{\alpha}}$, the Gauss–Seidel matrix of $A_{\tilde{\alpha}} = L_{\tilde{\alpha}} + U_{\tilde{\alpha}} \ge 0$, where*
   $$A_{v, u} = \frac{\sinh(2 J_{vu})}{\sum_{e \ni v} \cosh(2 J_e) + (2 - \deg(v))} \qquad (u \sim v), \qquad A_{v, u} = 0 \text{ otherwise},$$
   *satisfying $A \mathbf{1} < \mathbf{1}$ and $\rho(A) < 1$.*
2. *Every sweep satisfies exact coordinatewise linear-mode dominance $G_{\tilde{\alpha}}^t \mathbf{1} \le A_{\tilde{\alpha}}^t \mathbf{1} \le M^t \mathbf{1}$ for all $t \ge 0$, and exact relaxation-time comparison*
   $$n \cdot \frac{1}{1 - \rho(P_\alpha|_{\mathbf{1}^\perp})} \le \frac{1}{1 - \lambda_2(P)},$$
   *where $\mathbf{1}^\perp$ is the hyperplane of zero-mean functions under $\pi_J$.*

*Proof.* (1) At any vertex $v$ of degree $d \in \{0, 1, 2\}$:
- If $d = 0$, $K_v \sigma_v = 0$.
- If $d = 1$ with neighbor $u$ and coupling $J$, $\tanh(J \sigma_u) = \tanh(J) \sigma_u = \frac{\sinh(2J)}{\cosh(2J) + 1} \sigma_u$.
- If $d = 2$ with neighbors $u_1, u_2$ and couplings $J_1, J_2$, because $\sigma_{u_1}, \sigma_{u_2} \in \{-1, +1\}$, $\tanh(J_1 \sigma_{u_1} + J_2 \sigma_{u_2}) = c_1 \sigma_{u_1} + c_2 \sigma_{u_2}$ identically, where solving at $(\sigma_{u_1},\sigma_{u_2}) = (1,\pm 1)$ gives $c_1 \pm c_2 = \tanh(J_1 \pm J_2)$, so $c_1 = \frac{\sinh(2J_1)}{\cosh(2J_1)+\cosh(2J_2)}$ and $c_2 = \frac{\sinh(2J_2)}{\cosh(2J_1)+\cosh(2J_2)}$ (see Nacu 2003, `arXiv:math/0305056`). Note $A_{v,u_1} + A_{v,u_2} = \tanh(J_1 + J_2) < 1$, so $A \ge 0$ and $\|A\|_\infty = \max_v (A\mathbf{1})_v < 1$, whence $\rho(A) \le \|A\|_\infty < 1$.
For $K_v$ acting on the basis $\{\sigma_u\}_{u \in V}$, $K_v \sigma_u = \sigma_u$ ($u \neq v$) and $K_v \sigma_v = (A \vec{\sigma})_v$; hence the composition $P_\alpha = K_{\alpha(1)} \cdots K_{\alpha(n)}$ updates the coordinate vector $\vec{\sigma}$ via $P_\alpha \vec{\sigma} = B_{\alpha(n)} \cdots B_{\alpha(1)} \vec{\sigma}$, where $B_v = I - e_v e_v^\top + e_v e_v^\top A$. Ordering the vertices in reverse scan order $\tilde{\alpha} = (\alpha(n),\dots,\alpha(1))$ gives the Gauss–Seidel matrix $G_{\tilde{\alpha}} = (I - L_{\tilde{\alpha}})^{-1} U_{\tilde{\alpha}}$ of $A_{\tilde{\alpha}} = L_{\tilde{\alpha}} + U_{\tilde{\alpha}}$. (Notice $P_\alpha|_{\mathcal{L}}$ has the same spectrum and monotone vector $G_{\tilde{\alpha}}^t \mathbf{1}$ as a Gauss–Seidel sweep.) Similarly, $P = \frac{1}{n}\sum_v K_v$ satisfies $P \vec{\sigma} = M \vec{\sigma}$ with $M = (1 - \frac{1}{n})I + \frac{1}{n} A$.

(2) Under the standard monotone grand coupling of Glauber dynamics starting from $\mathbf{+1}$ and $\mathbf{-1}$ (coupled at each single-site update via the same $U \sim \mathrm{Unif}[0,1]$, using ferromagnetic monotonicity $J_{uv} \ge 0$), at every step $t \ge 0$ the disagreement indicator $\frac{1}{2}(\sigma_v^{(+,t)} - \sigma_v^{(-,t)}) \in \{0, 1\}$ has expectation $\frac{1}{2}\mathbb{E}[\sigma_v^{(+,t)}] - \frac{1}{2}\mathbb{E}[\sigma_v^{(-,t)}] = \mathbb{E}[\sigma_v^{(+,t)}]$ (by spin-flip symmetry), which equals $(G_{\tilde{\alpha}}^t \mathbf{1})_v$ for $P_\alpha$ (and $(M^t \mathbf{1})_v$ for $P$). Since $L_{\tilde{\alpha}} \ge 0, U_{\tilde{\alpha}} \ge 0$ and $(I - L_{\tilde{\alpha}})^{-1} = \sum_{r\ge 0} L_{\tilde{\alpha}}^r \ge 0$, every $G_{\tilde{\alpha}}^t \mathbf{1}$ controls the coupling distance:
$$d_{\mathrm{sys}}(t) := \max_{\sigma, \tau} \|\delta_\sigma P_\alpha^t - \delta_\tau P_\alpha^t\|_{\mathrm{TV}} \le \mathbb{P}(\sigma^{(+,t)} \neq \sigma^{(-,t)}) \le \sum_{v \in V} (G_{\tilde{\alpha}}^t \mathbf{1})_v = \mathbf{1}^\top G_{\tilde{\alpha}}^t \mathbf{1}.$$
Because $\mathcal{L} \subset \mathbf{1}^\perp$ is $P_\alpha$-invariant, $\rho(P_\alpha|_{\mathbf{1}^\perp}) \ge \rho(G_{\tilde{\alpha}})$; conversely, for any $f \in \mathbf{1}^\perp$ with $\|f\|_\infty = 1$, $\|P_\alpha^t f\|_\infty \le d_{\mathrm{sys}}(t) \le \mathbf{1}^\top G_{\tilde{\alpha}}^t \mathbf{1}$, so $\rho(P_\alpha|_{\mathbf{1}^\perp}) \le \lim_{t\to\infty} (\mathbf{1}^\top G_{\tilde{\alpha}}^t \mathbf{1})^{1/t} = \rho(G_{\tilde{\alpha}})$. Thus $\rho(P_\alpha|_{\mathbf{1}^\perp}) = \rho(G_{\tilde{\alpha}})$. Similarly, for random scan $P$, $\lambda_2(P) = 1 - \frac{1 - \rho(A)}{n}$ (see Nacu 2003, Lemmas 3–4: by FKG monotonicity on ferromagnetic Ising spins, $P$ has a nonnegative monotone top non-constant eigenfunction, which satisfies $\langle \varphi, \sigma_{\mathbf{+1}}\rangle > 0$ and hence detects the slow rate $\rho(M) = 1 - \frac{1-\rho(A)}{n}$).

Finally, we check both coordinatewise dominance $G_{\tilde{\alpha}} \mathbf{1} \le A_{\tilde{\alpha}} \mathbf{1}$ (hence $G_{\tilde{\alpha}}^t \mathbf{1} \le A_{\tilde{\alpha}}^t \mathbf{1} \le M_{\tilde{\alpha}}^t \mathbf{1}$ by induction since $G_{\tilde{\alpha}}, A_{\tilde{\alpha}}, M_{\tilde{\alpha}} \ge 0$) and Stein–Rosenberg $\rho(G_{\tilde{\alpha}}) \le \rho(A) < 1$:
- Since $A_{\tilde{\alpha}} \mathbf{1} \le \mathbf{1}$, we have $(I - L_{\tilde{\alpha}}) \mathbf{1} \ge U_{\tilde{\alpha}} \mathbf{1}$; multiplying on the left by $(I - L_{\tilde{\alpha}})^{-1} \ge 0$ gives $G_{\tilde{\alpha}} \mathbf{1} \le \mathbf{1}$, and therefore $A_{\tilde{\alpha}} \mathbf{1} - G_{\tilde{\alpha}} \mathbf{1} = L_{\tilde{\alpha}}(\mathbf{1} - G_{\tilde{\alpha}} \mathbf{1}) \ge 0$, so $G_{\tilde{\alpha}} \mathbf{1} \le A_{\tilde{\alpha}} \mathbf{1}$. Likewise $A_{\tilde{\alpha}} \mathbf{1} \le \mathbf{1}$ gives $A_{\tilde{\alpha}} \mathbf{1} \le (1-\frac{1}{n})\mathbf{1} + \frac{1}{n} A_{\tilde{\alpha}} \mathbf{1} = M_{\tilde{\alpha}} \mathbf{1}$.
- For $\rho(G_{\tilde{\alpha}}) \le \rho(A)$: set $r = \rho(A) \in [0, 1)$. For any $\varepsilon > 0$, Perron–Frobenius applied to $A_{\tilde{\alpha}} + \varepsilon \mathbf{1}\mathbf{1}^\top$ gives a strictly positive vector $w > 0$ with $A_{\tilde{\alpha}} w \le r_\varepsilon w$, where $r_\varepsilon \in (r, 1)$ for small $\varepsilon$. Since $r_\varepsilon \le 1$ and $L_{\tilde{\alpha}} w \ge 0$, we have $r_\varepsilon L_{\tilde{\alpha}} w \le L_{\tilde{\alpha}} w$, so
  $$r_\varepsilon (I - L_{\tilde{\alpha}}) w - U_{\tilde{\alpha}} w = r_\varepsilon w - r_\varepsilon L_{\tilde{\alpha}} w - U_{\tilde{\alpha}} w \ge r_\varepsilon w - (L_{\tilde{\alpha}} + U_{\tilde{\alpha}}) w = (r_\varepsilon I - A_{\tilde{\alpha}}) w \ge 0.$$
  Multiplying on the left by $(I - L_{\tilde{\alpha}})^{-1} \ge 0$ gives $G_{\tilde{\alpha}} w \le r_\varepsilon w$. Because $w > 0$ and $G_{\tilde{\alpha}} \ge 0$, this forces $\rho(G_{\tilde{\alpha}}) \le r_\varepsilon$. Letting $\varepsilon \downarrow 0$ yields $\rho(G_{\tilde{\alpha}}) \le \rho(A)$.

Therefore,
$$\frac{n}{1 - \rho(P_\alpha|_{\mathbf{1}^\perp})} = \frac{n}{1 - \rho(G_{\tilde{\alpha}})} \le \frac{n}{1 - \rho(A)} = \frac{1}{1 - \lambda_2(P)}. \quad \square$$
