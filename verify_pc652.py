"""
Verification script for PC-652:
  Constant mixing-time comparison for deterministic and random Ising scans.

Verifies:
  1. Exact 2^(2a)-state vs lumped reductions (Lemma 1.1 & Lemma 1.3) on K_{3,3}.
  2. High-precision (mpmath) exact spectral gaps, exact integer TV mixing times,
     and explicit finite-J inequalities (Theorem 1, Lemmas 1.2 & 1.4) on odd K_{a,a}
     (and even K_{4,4}, K_{6,6} for contrast).
  3. Theorem 2(a): Universal bound n * t_mix(P_alpha) <= (2 + 6/ln 2) * t_mix(P)
     on heterogeneous stars K_{1,k} across scan orders.
  4. Theorem 2(b): Linear-mode Gauss-Seidel dominance and exact relaxation-time
     comparison on heterogeneous paths and cycles (Delta(G) <= 2).
"""

from itertools import product
from math import comb
import time
import numpy as np
import mpmath as mp


def build_full_glauber(n, edges, J_map):
    """Build single-site heat-bath projections K_v (2^n x 2^n) and pi_J."""
    N = 1 << n
    states = np.array(list(product([-1, 1], repeat=n)), dtype=np.float64)
    energies = np.zeros(N, dtype=np.float64)
    adj = {v: [] for v in range(n)}
    for u, v in edges:
        Juv = J_map[(min(u, v), max(u, v))]
        adj[u].append((v, Juv))
        adj[v].append((u, Juv))
        energies += Juv * states[:, u] * states[:, v]
    energies -= np.max(energies)
    weights = np.exp(energies)
    pi = weights / np.sum(weights)

    Ks = []
    for v in range(n):
        K = np.zeros((N, N), dtype=np.float64)
        h = np.zeros(N, dtype=np.float64)
        for u, Juv in adj[v]:
            h += Juv * states[:, u]
        p_plus = 1.0 / (1.0 + np.exp(-2.0 * h))
        flip_mask = 1 << (n - 1 - v)
        for i in range(N):
            j = i ^ flip_mask
            if states[i, v] == 1.0:
                K[i, i] = p_plus[i]
                K[i, j] = 1.0 - p_plus[i]
            else:
                K[i, j] = p_plus[i]
                K[i, i] = 1.0 - p_plus[i]
        Ks.append(K)
    return states, pi, Ks


def build_TA_mp(a, J):
    """Return pi_A and symmetric similarity matrix S_A = D^{1/2} T_A D^{-1/2} in mpmath."""
    log_piA = [mp.log(comb(a, y)) + a * mp.log(2 * mp.cosh(J * (2 * y - a))) for y in range(a + 1)]
    mA = max(log_piA)
    piA = [mp.exp(lp - mA) for lp in log_piA]
    ZA = sum(piA)
    piA = [p / ZA for p in piA]

    SA = mp.zeros(a + 1, a + 1)
    TA = mp.zeros(a + 1, a + 1)
    for y in range(a + 1):
        for x in range(a + 1):
            log_num = mp.mpf("0.5") * (mp.log(comb(a, y)) + mp.log(comb(a, x))) + J * (2 * y - a) * (2 * x - a)
            log_den = mp.mpf("0.5") * (
                a * mp.log(2 * mp.cosh(J * (2 * y - a))) + a * mp.log(2 * mp.cosh(J * (2 * x - a)))
            )
            SA[y, x] = mp.exp(log_num - log_den)
            TA[y, x] = comb(a, x) * mp.exp(J * (2 * x - a) * (2 * y - a) - a * mp.log(2 * mp.cosh(J * (2 * y - a))))
    return piA, SA, TA


def build_lumped_random_mp(a, J):
    """Return piP and symmetric normalized Laplacian L_r = I - D^{1/2} Pbar D^{-1/2} in mpmath."""
    n = 2 * a
    M = (a + 1) * (a + 1)

    def idx(x, y):
        return x * (a + 1) + y

    log_pi = [
        mp.log(comb(a, x)) + mp.log(comb(a, y)) + J * (2 * x - a) * (2 * y - a)
        for x in range(a + 1)
        for y in range(a + 1)
    ]
    mP = max(log_pi)
    piP = [mp.exp(lp - mP) for lp in log_pi]
    ZP = sum(piP)
    piP = [p / ZP for p in piP]

    L_r = mp.zeros(M, M)
    for x in range(a + 1):
        for y in range(a + 1):
            s = idx(x, y)
            hA = J * (2 * y - a)
            pA_p = 1 / (1 + mp.exp(-2 * hA))
            pA_m = 1 / (1 + mp.exp(2 * hA))
            hB = J * (2 * x - a)
            pB_p = 1 / (1 + mp.exp(-2 * hB))
            pB_m = 1 / (1 + mp.exp(2 * hB))
            diag = mp.mpf(0)
            if x > 0:
                rd = mp.mpf(x) / n * pA_m
                ru = mp.mpf(a - (x - 1)) / n * pA_p
                diag += rd
                L_r[s, idx(x - 1, y)] = -mp.sqrt(rd * ru)
            if x < a:
                ru = mp.mpf(a - x) / n * pA_p
                rd = mp.mpf(x + 1) / n * pA_m
                diag += ru
                L_r[s, idx(x + 1, y)] = -mp.sqrt(ru * rd)
            if y > 0:
                rd = mp.mpf(y) / n * pB_m
                ru = mp.mpf(a - (y - 1)) / n * pB_p
                diag += rd
                L_r[s, idx(x, y - 1)] = -mp.sqrt(rd * ru)
            if y < a:
                ru = mp.mpf(a - y) / n * pB_p
                rd = mp.mpf(y + 1) / n * pB_m
                diag += ru
                L_r[s, idx(x, y + 1)] = -mp.sqrt(ru * rd)
            L_r[s, s] = diag
    return piP, L_r, ZP * mp.exp(mP)


def inverse_iter_gap(L_r, piP, steps=6):
    """Deflated inverse iteration for the smallest nonzero eigenvalue of L_r."""
    M = L_r.rows
    v0 = mp.matrix([mp.sqrt(p) for p in piP])
    # Deflate ground state v0 (shift eigenvalue 0 -> 1)
    A = L_r.copy()
    for i in range(M):
        for j in range(M):
            A[i, j] += v0[i] * v0[j]

    # Initial vector close to sign(Q_+) - sign(Q_-) orthogonal to v0
    w = mp.matrix([v0[i] if i >= M // 2 else -v0[i] for i in range(M)])
    dot0 = sum(w[i] * v0[i] for i in range(M))
    for i in range(M):
        w[i] -= dot0 * v0[i]
    norm_w = mp.sqrt(sum(w[i] ** 2 for i in range(M)))
    w = w / norm_w

    rayleigh = mp.mpf(0)
    for _ in range(steps):
        z = mp.lu_solve(A, w)
        dot0 = sum(z[i] * v0[i] for i in range(M))
        for i in range(M):
            z[i] -= dot0 * v0[i]
        norm_z = mp.sqrt(sum(z[i] ** 2 for i in range(M)))
        w = z / norm_z
        Lw = L_r * w
        rayleigh = sum(w[i] * Lw[i] for i in range(M))
    return rayleigh


def check_1_full_64_state_K33():
    print("=== Check 1: Full 64-state vs reduced chains on K_{3,3} ===")
    a = 3
    n = 6
    edges = [(i, 3 + j) for i in range(a) for j in range(a)]
    for J_val in [0.5, 1.0]:
        J_map = {e: J_val for e in edges}
        states, pi, Ks = build_full_glauber(n, edges, J_map)
        KA = Ks[0] @ Ks[1] @ Ks[2]
        KB = Ks[3] @ Ks[4] @ Ks[5]
        P_alpha = KA @ KB
        P_rand = sum(Ks) / n

        mp.mp.dps = 50
        piA_mp, SA_mp, TA_mp = build_TA_mp(a, mp.mpf(J_val))
        TA = np.array([[float(TA_mp[i, j]) for j in range(a + 1)] for i in range(a + 1)])
        piA = np.array([float(x) for x in piA_mp])

        # Verify Lemma 1.1 TV identity for ALL 64 states and t in {1, 2, 3, 5}
        x_counts = np.sum(states[:, :3] == 1, axis=1).astype(int)
        y_counts = np.sum(states[:, 3:] == 1, axis=1).astype(int)
        max_tv_err = 0.0
        for t in [1, 2, 3, 5]:
            Pt = np.linalg.matrix_power(P_alpha, t)
            TA_pow = np.linalg.matrix_power(TA, 2 * t - 1)
            for s in range(1 << n):
                tv_full = 0.5 * np.sum(np.abs(Pt[s] - pi))
                tv_red = 0.5 * np.sum(np.abs(TA_pow[y_counts[s]] - piA))
                max_tv_err = max(max_tv_err, abs(tv_full - tv_red))
        assert max_tv_err < 1e-13, f"TV mismatch {max_tv_err}"

        # Verify spectrum: lambda_2(P_alpha) == lambda_2(TA)^2 and TA > 0
        eigs_TA = np.sort(np.linalg.eigvalsh(np.array([[float(SA_mp[i, j]) for j in range(a + 1)] for i in range(a + 1)])))[::-1]
        assert np.min(eigs_TA) > 0, "TA not strictly positive definite"
        eigs_Pa = np.sort(np.abs(np.linalg.eigvals(P_alpha)))[::-1]
        gap_err_alpha = abs((1.0 - eigs_Pa[1]) - (1.0 - eigs_TA[1] ** 2))
        assert gap_err_alpha < 1e-13, f"P_alpha gap mismatch {gap_err_alpha}"

        # Verify Lemma 1.3: H_sym and H_sym^perp decomposition for random scan P
        basis_vecs = []
        for x in range(a + 1):
            for y in range(a + 1):
                mask = (x_counts == x) & (y_counts == y)
                v = np.where(mask, np.sqrt(pi), 0.0)
                v /= np.linalg.norm(v)
                basis_vecs.append(v)
        Q_sym = np.column_stack(basis_vecs)  # 64 x 16 orthonormal in R^{64}
        # Symmetrize P in L^2(pi)
        sqrt_pi = np.sqrt(pi)
        S_P = (sqrt_pi[:, None] * P_rand) / sqrt_pi[None, :]
        L_sym = np.eye(16) - Q_sym.T @ S_P @ Q_sym
        eigs_sym = np.sort(np.linalg.eigvalsh(L_sym))
        # Orthogonal complement projector
        Proj_perp = np.eye(1 << n) - Q_sym @ Q_sym.T
        # Rayleigh on H_sym^perp via eigenvalues of Proj_perp (I - S_P) Proj_perp + Q_sym Q_sym^T
        L_perp_test = Proj_perp @ (np.eye(1 << n) - S_P) @ Proj_perp + Q_sym @ Q_sym.T
        min_perp_gap = np.min(np.linalg.eigvalsh(L_perp_test))
        eigs_S_P = np.sort(np.linalg.eigvalsh(np.eye(1 << n) - S_P))
        assert abs(eigs_S_P[1] - eigs_sym[1]) < 1e-13, "Lumped gap != full gap"
        assert min_perp_gap >= 1.0 / n - 1e-13, f"H_sym^perp gap {min_perp_gap} < 1/{n}"

        print(
            f"  J={J_val}: max_TV_err={max_tv_err:.2e}, TA_min_eig={np.min(eigs_TA):.4e}, "
            f"gap_sym={eigs_sym[1]:.6f}, min_gap_perp={min_perp_gap:.6f} (>= 1/6={1/6:.6f}) [PASS]"
        )


def check_2_kaa_mpmath():
    print("\n=== Check 2: High-precision K_{a,a} spectral gaps & exact integer t_mix ===")
    # Part A: Spectral gap ratios at J = 5.0 (odd a=3,5,7 and even a=4,6) and K_{9,9} at J=3.0
    print("  [Part A] Spectral gap ratios n*(1 - lam2(P)) / (1 - lam2(P_alpha)):")
    gap_cases = [
        (3, "5.0", 90, True),
        (4, "5.0", 95, False),
        (5, "5.0", 110, True),
        (6, "5.0", 120, False),
        (7, "5.0", 140, True),
        (9, "3.0", 150, True),
    ]
    for a, J_str, dps, is_odd in gap_cases:
        mp.mp.dps = dps
        J = mp.mpf(J_str)
        n = 2 * a
        piA, SA, _ = build_TA_mp(a, J)
        E_A, _ = mp.eigsy(SA)
        lam2_TA = E_A[a - 1]
        gap_sys = 1 - lam2_TA * lam2_TA

        piP, L_r, Z = build_lumped_random_mp(a, J)
        gap_rand = inverse_iter_gap(L_r, piP, steps=6)
        if a <= 5:
            E_r, _ = mp.eigsy(L_r)
            assert abs(gap_rand - E_r[1]) < mp.mpf("1e-50"), "Inverse iteration mismatch"

        ratio = (n * gap_rand) / gap_sys

        if is_odd:
            m = (a - 1) // 2
            # Verify explicit Lemma 1.2 Eq. (5) upper bound on 1 - lam2(TA)
            rhs_ta_ub = 2 * comb(a, m) * comb(a, m + 1) * mp.exp(-(a * a + 1) * J) + 2 * (4 ** a) * mp.exp(
                -(a * a + 3) * J
            )
            assert (1 - lam2_TA) <= rhs_ta_ub * (1 + mp.mpf("1e-30")), "Lemma 1.2 Eq (5) failed"

            # Verify explicit Lemma 1.4 Eq. (8) lower bound on 1 - lam2(Pbar)
            c1 = (
                comb(a, m)
                * comb(a, m + 1)
                * mp.mpf(m + 1)
                / (2 * a * Z)
                * mp.exp(-J)
                / (1 + mp.exp(-2 * J))
            )
            Ka = 8 * (a ** 2) * ((a + 1) ** 2) * (4 ** a)
            denom = mp.sqrt(1 + 4 * (a ** 2) * (4 ** a) * mp.exp(-2 * J)) + 2 * mp.sqrt(Ka * c1)
            rhs_rand_lb = (4 * c1) / (denom ** 2)
            assert gap_rand >= rhs_rand_lb * (1 - mp.mpf("1e-30")), "Lemma 1.4 Eq (8) failed"
            lim_str = f"{(a+1)/4:.4f}"
        else:
            lim_str = "(even)"

        print(
            f"    K_{{{a},{a}}} (n={n}), J={J_str}: n*gap_rand/gap_sys = {mp.nstr(ratio, 9)} "
            f"(limit={lim_str}) [PASS]"
        )

    # Part B: Exact integer TV mixing times using exact (2t-1) exponent
    print("  [Part B] Exact integer total-variation mixing times t_mix(P) and t_mix(P_alpha):")
    tmix_cases = [
        (3, "1.0", 50),
        (3, "2.0", 55),
        (5, "1.0", 55),
        (5, "2.0", 65),
        (7, "1.0", 65),
    ]
    for a, J_str, dps in tmix_cases:
        mp.mp.dps = dps
        J = mp.mpf(J_str)
        n = 2 * a
        piA, SA, _ = build_TA_mp(a, J)
        E_A, Q_A = mp.eigsy(SA)
        lam_A = [E_A[a - i] for i in range(a + 1)]
        gap_sys = 1 - lam_A[1] * lam_A[1]

        def tv_sys(t):
            # Exact Lemma 1.1: ||P_alpha^t(sigma_0,.) - pi_J||_TV = ||delta_{a} T_A^{2t-1} - pi_A||_TV
            s = mp.mpf(0)
            exp_pow = 2 * t - 1
            for x in range(a + 1):
                diff = mp.mpf(0)
                for j in range(1, a + 1):
                    if lam_A[j] > 0:
                        diff += mp.exp(exp_pow * mp.log(lam_A[j])) * Q_A[a, a - j] * Q_A[x, a - j]
                diff *= mp.sqrt(piA[x] / piA[a])
                s += abs(diff)
            return mp.mpf("0.5") * s

        t_est_s = int(mp.ceil(mp.log(2) / (-2 * mp.log(lam_A[1]))))
        lo, hi = max(1, t_est_s - 20), max(2, t_est_s + 20)
        while tv_sys(hi) > mp.mpf("0.25"):
            hi *= 2
        while lo > 1 and tv_sys(lo) <= mp.mpf("0.25"):
            lo = max(1, lo // 2)
        while lo < hi:
            mid = (lo + hi) // 2
            if tv_sys(mid) <= mp.mpf("0.25"):
                hi = mid
            else:
                lo = mid + 1
        tmix_s = lo
        # Verify Lemma 1.2 finite-J lower bound on t_mix(P_alpha)
        lb_s = mp.log(2) / (2 * (1 - lam_A[1])) + (1 - mp.log(2)) / 2
        assert tmix_s >= lb_s - mp.mpf("1e-20"), f"t_mix_s {tmix_s} < lb {lb_s}"

        piP, L_r, _ = build_lumped_random_mp(a, J)
        E_r, Q_r = mp.eigsy(L_r)
        M = (a + 1) * (a + 1)
        lam_r = [1 - E_r[j] for j in range(M)]
        top = M - 1

        def tv_rand(t):
            s = mp.mpf(0)
            for z in range(M):
                diff = mp.mpf(0)
                for j in range(1, M):
                    if lam_r[j] > 0:
                        diff += mp.exp(t * mp.log(lam_r[j])) * Q_r[top, j] * Q_r[z, j]
                diff *= mp.sqrt(piP[z] / piP[top])
                s += abs(diff)
            return mp.mpf("0.5") * s

        t_est_r = int(mp.ceil(mp.log(2) / (-mp.log(lam_r[1]))))
        lo, hi = max(1, t_est_r - 30), max(2, t_est_r + 30)
        while tv_rand(hi) > mp.mpf("0.25"):
            hi *= 2
        while lo > 1 and tv_rand(lo) <= mp.mpf("0.25"):
            lo = max(1, lo // 2)
        while lo < hi:
            mid = (lo + hi) // 2
            if tv_rand(mid) <= mp.mpf("0.25"):
                hi = mid
            else:
                lo = mid + 1
        tmix_r = lo
        ratio_tmix = mp.mpf(n * tmix_s) / mp.mpf(tmix_r)
        ratio_gap = (n * E_r[1]) / gap_sys

        if a >= 5 and float(J_str) >= 1.0:
            assert ratio_tmix > 1.0, f"Expected ratio > 1 on K_{{{a},{a}}}"

        print(
            f"    K_{{{a},{a}}} (n={n}), J={J_str}: t_mix(P)={tmix_r}, t_mix(P_a)={tmix_s}, "
            f"n*t_mix(P_a)/t_mix(P)={mp.nstr(ratio_tmix, 8)} (gap_ratio={mp.nstr(ratio_gap, 8)}, lim={(a+1)/4}) [PASS]"
        )


def exact_tmix_full(Q, pi):
    """Exact worst-case TV mixing time for small stochastic matrix Q."""
    tv0 = 0.5 * np.max(np.sum(np.abs(np.eye(len(pi)) - pi[None, :]), axis=1))
    if tv0 <= 0.25 + 1e-14:
        return 0
    Qk = np.eye(len(pi))
    for t in range(1, 50000):
        Qk = Qk @ Q
        tv = 0.5 * np.max(np.sum(np.abs(Qk - pi[None, :]), axis=1))
        if tv <= 0.25 + 1e-14:
            return t
    raise RuntimeError("Exceeded max t in exact_tmix_full")


def check_3_stars():
    print("\n=== Check 3: Theorem 2(a) on heterogeneous stars K_{1,k} ===")
    C_bound = 2.0 + 6.0 / np.log(2.0)
    rng = np.random.default_rng(42)
    max_ratio = 0.0
    configs = [
        (1, [0.0], [0, 1]),
        (1, [1.2], [0, 1]),
        (2, [0.0, 0.0], [1, 0, 2]),
        (2, [0.4, 1.5], [0, 1, 2]),
        (3, [0.3, 0.9, 1.4], [1, 0, 2, 3]),
        (3, [1.8, 1.8, 1.8], [1, 2, 3, 0]),
        (4, [float(x) for x in rng.uniform(0.1, 2.0, size=4)], [2, 0, 1, 3, 4]),
        (5, [float(x) for x in rng.uniform(0.2, 1.7, size=5)], [1, 3, 5, 0, 2, 4]),
    ]
    for k, Js, order in configs:
        n = k + 1
        edges = [(0, i) for i in range(1, n)]
        J_map = {(0, i): Js[i - 1] for i in range(1, n)}
        states, pi, Ks = build_full_glauber(n, edges, J_map)
        P_rand = sum(Ks) / n
        P_alpha = np.eye(1 << n)
        for v in order:
            P_alpha = P_alpha @ Ks[v]

        h0 = np.sum(states[:, 1:] * np.array(Js)[None, :], axis=1)
        lam_exact = 1.0 - float(np.sum(pi / (np.cosh(h0) ** 2)))
        eigs_P = np.sort(np.linalg.eigvals(P_rand).real)[::-1]
        assert (1.0 - eigs_P[1]) <= (1.0 - lam_exact) / n + 1e-13

        # Verify Eq (10) decay for t = 2..8
        Qt = P_alpha @ P_alpha
        for t in range(2, 8):
            tv_max = 0.5 * np.max(np.sum(np.abs(Qt - pi[None, :]), axis=1))
            assert tv_max <= 0.5 * (lam_exact ** (t - 2)) + 1e-13
            Qt = Qt @ P_alpha

        tr = exact_tmix_full(P_rand, pi)
        ts = exact_tmix_full(P_alpha, pi)
        ratio = (n * ts) / tr
        max_ratio = max(max_ratio, ratio)
        assert ratio <= C_bound + 1e-12, f"Star ratio {ratio} > {C_bound}"
        print(
            f"  K_{{1,{k}}} (n={n}), Js={[round(x,2) for x in Js]}: "
            f"t_mix(P)={tr}, t_mix(P_a)={ts}, ratio={ratio:.4f} (< {C_bound:.4f}) [PASS]"
        )
    print(f"  Max observed star ratio: {max_ratio:.4f} <= {C_bound:.4f}")


def check_4_degree_le_2():
    print("\n=== Check 4: Theorem 2(b) on heterogeneous paths and cycles (Delta <= 2) ===")
    cases = [
        ("P_3", 3, [(0, 1), (1, 2)], [0.4, 1.3], [0, 1, 2]),
        ("P_4", 4, [(0, 1), (1, 2), (2, 3)], [0.3, 0.9, 1.4], [0, 2, 1, 3]),
        ("P_5", 5, [(0, 1), (1, 2), (2, 3), (3, 4)], [0.2, 1.1, 0.6, 1.5], [4, 2, 0, 1, 3]),
        ("C_3", 3, [(0, 1), (1, 2), (0, 2)], [0.5, 0.9, 1.2], [0, 2, 1]),
        ("C_4", 4, [(0, 1), (1, 2), (2, 3), (0, 3)], [0.4, 0.7, 1.1, 0.8], [0, 2, 1, 3]),
        ("C_5", 5, [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)], [0.3, 0.5, 0.7, 0.9, 1.1], [0, 2, 4, 1, 3]),
        ("C_6", 6, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (0, 5)], [0.8] * 6, [0, 2, 4, 1, 3, 5]),
    ]
    for name, n, edges, J_list, order in cases:
        J_map = {(min(u, v), max(u, v)): w for (u, v), w in zip(edges, J_list)}
        _, pi, Ks = build_full_glauber(n, edges, J_map)
        P_rand = sum(Ks) / n
        P_alpha = np.eye(1 << n)
        for v in order:
            P_alpha = P_alpha @ Ks[v]

        # Build exact Jacobi matrix A
        A = np.zeros((n, n))
        nbrs = {v: [] for v in range(n)}
        for (u, v), Juv in J_map.items():
            nbrs[u].append((v, Juv))
            nbrs[v].append((u, Juv))
        for v in range(n):
            deg = len(nbrs[v])
            denom = sum(np.cosh(2 * Juv) for _, Juv in nbrs[v]) + (2 - deg)
            for u, Juv in nbrs[v]:
                A[v, u] = np.sinh(2 * Juv) / denom

        rev_ord = list(reversed(order))
        A_tilde = A[np.ix_(rev_ord, rev_ord)]
        L_tilde = np.tril(A_tilde, -1)
        U_tilde = np.triu(A_tilde, 1)
        G_tilde = np.linalg.solve(np.eye(n) - L_tilde, U_tilde)
        M_tilde = (1.0 - 1.0 / n) * np.eye(n) + (1.0 / n) * A_tilde

        rho_A = max(abs(np.linalg.eigvals(A)))
        rho_G = max(abs(np.linalg.eigvals(G_tilde)))
        lam2_P = np.sort(np.linalg.eigvals(P_rand).real)[-2]
        rho_Pa_perp = np.sort(np.abs(np.linalg.eigvals(P_alpha)))[-2]

        assert abs(lam2_P - (1.0 - (1.0 - rho_A) / n)) < 1e-12
        assert abs(rho_Pa_perp - rho_G) < 1e-12

        # Coordinatewise dominance G_tilde^t 1 <= A_tilde^t 1 <= M_tilde^t 1
        ones = np.ones(n)
        vg, va, vm = ones.copy(), ones.copy(), ones.copy()
        for _ in range(10):
            vg = G_tilde @ vg
            va = A_tilde @ va
            vm = M_tilde @ vm
            assert np.all(vg <= va + 1e-14)
            assert np.all(va <= vm + 1e-14)

        trel_rand = 1.0 / (1.0 - lam2_P)
        trel_sys = 1.0 / (1.0 - rho_Pa_perp)
        assert n * trel_sys <= trel_rand + 1e-11
        print(
            f"  {name} (n={n}): rho(A)={rho_A:.6f}, rho(G)={rho_G:.6f}, "
            f"n*t_rel(P_a)={n*trel_sys:.4f} <= t_rel(P)={trel_rand:.4f} [PASS]"
        )


def main():
    t0 = time.perf_counter()
    check_1_full_64_state_K33()
    check_2_kaa_mpmath()
    check_3_stars()
    check_4_degree_le_2()
    dt = time.perf_counter() - t0
    print(f"\nALL PC-652 VERIFICATION CHECKS PASSED in {dt:.2f}s.")


if __name__ == "__main__":
    main()
