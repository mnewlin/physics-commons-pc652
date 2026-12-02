/-
  PC652Lemmas.lean — Standalone Lean 4 formalization of core algebraic,
  combinatorial, and spectral-resistance lemmas for Physics Commons PC-652.

  Zero external dependencies (pure Lean 4 core).
  Covers:
    1. Odd-bipartite saddle energy bounds (strict gap at (m, m+1)).
    2. Strictly uphill canonical-path steps across all four quadrants.
    3. Symmetry of binomial coefficients and binom (2m+1) m = binom (2m+1) (m+1).
    4. Parallel two-bridge and three-resistor Cauchy-Schwarz inequalities.
    5. Efron-Stein orthogonal subspace gap lemma.
    6. Unboundedness of (a + 1)/4 = (n + 2)/8 over odd a = 2m + 1.
    7. Star spectral-gap denominator bound for Theorem 2(a).
-/

section PC652Lemmas

private theorem int_sq_nonneg (x : Int) : 0 <= x * x := by
  cases Int.le_total 0 x with
  | inl h => exact Int.mul_nonneg h h
  | inr h =>
    have hneg : (-x) * (-x) = x * x := Int.neg_mul_neg x x
    rw [← hneg]
    exact Int.mul_nonneg (by omega) (by omega)

private theorem prod_shifted_eq (u v : Int) :
    u * v = (u - 1) * (v - 1) + (u - 1) + (v - 1) + 1 := by
  simp only [Int.sub_mul, Int.mul_sub, Int.one_mul, Int.mul_one]
  omega

/--
1. Odd-saddle energy upper bound:
For a = 2*m + 1, any pair (x, y) with 0 <= x <= m and m + 1 <= y satisfies
  (2*x - a)*(2*y - a) <= -1.
-/
theorem odd_saddle_energy_le (m x y : Nat) (hx : x <= m) (hy : m + 1 <= y) :
    (2 * (x : Int) - (2 * (m : Int) + 1)) * (2 * (y : Int) - (2 * (m : Int) + 1)) <= -1 := by
  let u : Int := (2 * (m : Int) + 1) - 2 * (x : Int)
  let v : Int := 2 * (y : Int) - (2 * (m : Int) + 1)
  have hu : 1 <= u := by omega
  have hv : 1 <= v := by omega
  have hneg : (2 * (x : Int) - (2 * (m : Int) + 1)) = -u := by omega
  have hposv : (2 * (y : Int) - (2 * (m : Int) + 1)) = v := rfl
  have huv_id := prod_shifted_eq u v
  have hnonneg : 0 <= (u - 1) * (v - 1) := Int.mul_nonneg (by omega) (by omega)
  rw [hneg, hposv, Int.neg_mul]
  omega

/--
2. Characterization of the unique saddle bottleneck (m, m+1):
Under 0 <= x <= m and m + 1 <= y, equality (2*x - a)*(2*y - a) = -1 holds iff x = m /\ y = m + 1.
-/
theorem odd_saddle_energy_eq_iff (m x y : Nat) (hx : x <= m) (hy : m + 1 <= y) :
    ((2 * (x : Int) - (2 * (m : Int) + 1)) * (2 * (y : Int) - (2 * (m : Int) + 1)) = -1) ↔
      (x = m ∧ y = m + 1) := by
  let u : Int := (2 * (m : Int) + 1) - 2 * (x : Int)
  let v : Int := 2 * (y : Int) - (2 * (m : Int) + 1)
  have hneg : (2 * (x : Int) - (2 * (m : Int) + 1)) = -u := by omega
  have hposv : (2 * (y : Int) - (2 * (m : Int) + 1)) = v := rfl
  have huv_id := prod_shifted_eq u v
  have hnonneg : 0 <= (u - 1) * (v - 1) := Int.mul_nonneg (by omega) (by omega)
  constructor
  · intro heq
    rw [hneg, hposv, Int.neg_mul] at heq
    omega
  · rintro ⟨rfl, rfl⟩
    have hu1 : u = 1 := by omega
    have hv1 : v = 1 := by omega
    rw [hneg, hposv, Int.neg_mul, hu1, hv1]
    decide

/--
3. Strict energy drop away from the unique saddle (m, m+1):
Any other cross-quadrant pair satisfies (2*x - a)*(2*y - a) <= -3.
-/
theorem odd_saddle_energy_strict (m x y : Nat) (hx : x <= m) (hy : m + 1 <= y)
    (hne : ¬(x = m ∧ y = m + 1)) :
    (2 * (x : Int) - (2 * (m : Int) + 1)) * (2 * (y : Int) - (2 * (m : Int) + 1)) <= -3 := by
  let u : Int := (2 * (m : Int) + 1) - 2 * (x : Int)
  let v : Int := 2 * (y : Int) - (2 * (m : Int) + 1)
  have hneg : (2 * (x : Int) - (2 * (m : Int) + 1)) = -u := by omega
  have hposv : (2 * (y : Int) - (2 * (m : Int) + 1)) = v := rfl
  have huv_id := prod_shifted_eq u v
  have hnonneg : 0 <= (u - 1) * (v - 1) := Int.mul_nonneg (by omega) (by omega)
  have hcases : (u >= 3) ∨ (v >= 3) := by omega
  rw [hneg, hposv, Int.neg_mul]
  rcases hcases with hu3 | hv3 <;> omega

/--
4. Strictly uphill canonical-path steps across all four quadrants (Delta(uv) >= 2).
-/
theorem q_plus_x_step (m x y : Nat) (hy : m + 1 <= y) :
    (2 * ((x + 1 : Nat) : Int) - (2 * (m : Int) + 1)) * (2 * (y : Int) - (2 * (m : Int) + 1)) -
      (2 * (x : Int) - (2 * (m : Int) + 1)) * (2 * (y : Int) - (2 * (m : Int) + 1)) >= 2 := by
  have hlin : (2 * ((x + 1 : Nat) : Int) - (2 * (m : Int) + 1)) =
      (2 * (x : Int) - (2 * (m : Int) + 1)) + 2 := by omega
  rw [hlin, Int.add_mul]
  omega

theorem q_plus_y_step (m x y : Nat) (hx : m + 1 <= x) :
    (2 * (x : Int) - (2 * (m : Int) + 1)) * (2 * ((y + 1 : Nat) : Int) - (2 * (m : Int) + 1)) -
      (2 * (x : Int) - (2 * (m : Int) + 1)) * (2 * (y : Int) - (2 * (m : Int) + 1)) >= 2 := by
  have hlin : (2 * ((y + 1 : Nat) : Int) - (2 * (m : Int) + 1)) =
      (2 * (y : Int) - (2 * (m : Int) + 1)) + 2 := by omega
  rw [hlin, Int.mul_add]
  omega

theorem q_minus_or_pm_x_step (m x y : Nat) (hx : 1 <= x) (hy : y <= m) :
    (2 * ((x - 1 : Nat) : Int) - (2 * (m : Int) + 1)) * (2 * (y : Int) - (2 * (m : Int) + 1)) -
      (2 * (x : Int) - (2 * (m : Int) + 1)) * (2 * (y : Int) - (2 * (m : Int) + 1)) >= 2 := by
  have hlin : (2 * ((x - 1 : Nat) : Int) - (2 * (m : Int) + 1)) =
      (2 * (x : Int) - (2 * (m : Int) + 1)) - 2 := by omega
  rw [hlin, Int.sub_mul]
  omega

theorem q_minus_or_mp_y_step (m x y : Nat) (hx : x <= m) (hy : 1 <= y) :
    (2 * (x : Int) - (2 * (m : Int) + 1)) * (2 * ((y - 1 : Nat) : Int) - (2 * (m : Int) + 1)) -
      (2 * (x : Int) - (2 * (m : Int) + 1)) * (2 * (y : Int) - (2 * (m : Int) + 1)) >= 2 := by
  have hlin : (2 * ((y - 1 : Nat) : Int) - (2 * (m : Int) + 1)) =
      (2 * (y : Int) - (2 * (m : Int) + 1)) - 2 := by omega
  rw [hlin, Int.mul_sub]
  omega

/--
5. Binomial coefficients, symmetry, and middle equality binom (2*m + 1) m = binom (2*m + 1) (m + 1).
-/
def binom : Nat -> Nat -> Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => binom n k + binom n (k + 1)

def fact : Nat -> Nat
  | 0 => 1
  | n + 1 => (n + 1) * fact n

private theorem fact_pos (n : Nat) : 0 < fact n := by
  induction n with
  | zero => decide
  | succ n ih => exact Nat.mul_pos (Nat.succ_pos n) ih

private theorem binom_gt_zero (n k : Nat) (h : n < k) : binom n k = 0 := by
  induction n generalizing k with
  | zero =>
    cases k with
    | zero => omega
    | succ k' => rfl
  | succ n ih =>
    cases k with
    | zero => omega
    | succ k' =>
      simp only [binom]
      rw [ih k' (by omega), ih (k' + 1) (by omega)]

private theorem fact_binom_eq (n k : Nat) (hk : k <= n) :
    fact k * fact (n - k) * binom n k = fact n := by
  induction n generalizing k with
  | zero =>
    have : k = 0 := by omega
    subst this
    decide
  | succ n ih =>
    cases k with
    | zero =>
      simp [binom, fact]
    | succ k =>
      have hk_le : k <= n := by omega
      by_cases hkn : k = n
      · subst hkn
        have hgt : binom k (k + 1) = 0 := binom_gt_zero k (k + 1) (by omega)
        simp only [binom, hgt, Nat.add_zero, Nat.sub_self, fact, Nat.mul_one]
        have hprev := ih k (Nat.le_refl k)
        simp only [Nat.sub_self, fact, Nat.mul_one] at hprev
        calc
          (k + 1) * fact k * binom k k = (k + 1) * (fact k * binom k k) := Nat.mul_assoc _ _ _
          _ = (k + 1) * fact k := by rw [hprev]
      · have hk1_le : k + 1 <= n := by omega
        have ih1 := ih k hk_le
        have ih2 := ih (k + 1) hk1_le
        have hsub1 : n - k = (n - (k + 1)) + 1 := by omega
        have hfact_s : fact (n + 1 - (k + 1)) = fact (n - k) := by rw [Nat.succ_sub_succ]
        have hfact_sub : fact (n - k) = (n - k) * fact (n - (k + 1)) := by
          rw [hsub1]
          rfl
        have hfact_k : fact (k + 1) = (k + 1) * fact k := rfl
        calc
          fact (k + 1) * fact (n + 1 - (k + 1)) * binom (n + 1) (k + 1)
              = (k + 1) * fact k * fact (n - k) * (binom n k + binom n (k + 1)) := by
                rw [hfact_s, hfact_k]; rfl
          _ = (k + 1) * (fact k * fact (n - k) * binom n k) +
              (n - k) * (fact (k + 1) * fact (n - (k + 1)) * binom n (k + 1)) := by
                rw [Nat.mul_add]
                congr 1
                · ac_rfl
                · rw [hfact_k, hfact_sub]
                  ac_rfl
          _ = (k + 1) * fact n + (n - k) * fact n := by rw [ih1, ih2]
          _ = (k + 1 + (n - k)) * fact n := by rw [← Nat.add_mul]
          _ = (n + 1) * fact n := by congr 1; omega
          _ = fact (n + 1) := rfl

theorem binom_symm (n k : Nat) (hk : k <= n) : binom n k = binom n (n - k) := by
  have h1 := fact_binom_eq n k hk
  have h2 := fact_binom_eq n (n - k) (Nat.sub_le n k)
  have hsub : n - (n - k) = k := Nat.sub_sub_self hk
  rw [hsub] at h2
  have hpos : 0 < fact k * fact (n - k) := Nat.mul_pos (fact_pos k) (fact_pos (n - k))
  have hmul : fact k * fact (n - k) * binom n k = fact k * fact (n - k) * binom n (n - k) := by
    rw [h1]
    calc
      fact n = fact (n - k) * fact k * binom n (n - k) := h2.symm
      _ = fact k * fact (n - k) * binom n (n - k) := by ac_rfl
  exact Nat.eq_of_mul_eq_mul_left hpos hmul

theorem binom_odd_middle (m : Nat) : binom (2 * m + 1) m = binom (2 * m + 1) (m + 1) := by
  have h := binom_symm (2 * m + 1) m (by omega)
  have hsub : 2 * m + 1 - m = m + 1 := by omega
  rw [hsub] at h
  exact h

/--
6. Parallel two-bridge inequality:
For the two symmetric 2-edge bottleneck bridges between (m, m) and (m+1, m+1),
  bridge1 + bridge2 >= (f_m - f_{m+1})^2.
-/
theorem parallel_two_bridge_ineq (f_m f_pm f_mp f_m1 : Int) :
    ((f_m - f_pm) * (f_m - f_pm) + (f_pm - f_m1) * (f_pm - f_m1)) +
      ((f_m - f_mp) * (f_m - f_mp) + (f_mp - f_m1) * (f_mp - f_m1)) >=
      (f_m - f_m1) * (f_m - f_m1) := by
  have h_bridge (a b c : Int) :
      2 * ((a - b) * (a - b) + (b - c) * (b - c)) =
        (a - c) * (a - c) + (a - 2 * b + c) * (a - 2 * b + c) := by
    simp only [Int.sub_mul, Int.mul_sub, Int.add_mul, Int.mul_add]
    have h1 : b * a = a * b := Int.mul_comm b a
    have h2 : c * a = a * c := Int.mul_comm c a
    have h3 : c * b = b * c := Int.mul_comm c b
    have e1 : a * (2 * b) = 2 * (a * b) := by ac_rfl
    have e2 : (2 * b) * a = 2 * (a * b) := by ac_rfl
    have e3 : (2 * b) * c = 2 * (b * c) := by ac_rfl
    have e4 : c * (2 * b) = 2 * (b * c) := by ac_rfl
    have e5 : (2 * b) * (2 * b) = 4 * (b * b) := by
      have hh : (2 * b) * (2 * b) = (2 * 2) * (b * b) := by ac_rfl
      rw [hh]
      rfl
    omega
  have hb1 := h_bridge f_m f_pm f_m1
  have hb2 := h_bridge f_m f_mp f_m1
  have hsq1 : 0 <= (f_m - 2 * f_pm + f_m1) * (f_m - 2 * f_pm + f_m1) := int_sq_nonneg _
  have hsq2 : 0 <= (f_m - 2 * f_mp + f_m1) * (f_m - 2 * f_mp + f_m1) := int_sq_nonneg _
  omega

/--
7. Three-resistor series Cauchy-Schwarz inequality:
For resistances r1, r2, r3 >= 0 and potential drops d1, d2, d3,
  (r1 + r2 + r3)*(r2*r3*d1^2 + r1*r3*d2^2 + r1*r2*d3^2) >= r1*r2*r3*(d1 + d2 + d3)^2.
-/
theorem series_three_resistor_cs (r1 r2 r3 d1 d2 d3 : Int)
    (hr1 : 0 <= r1) (hr2 : 0 <= r2) (hr3 : 0 <= r3) :
    (r1 + r2 + r3) * (r2 * r3 * (d1 * d1) + r1 * r3 * (d2 * d2) + r1 * r2 * (d3 * d3)) >=
      r1 * r2 * r3 * ((d1 + d2 + d3) * (d1 + d2 + d3)) := by
  have h_id :
      (r1 + r2 + r3) * (r2 * r3 * (d1 * d1) + r1 * r3 * (d2 * d2) + r1 * r2 * (d3 * d3)) -
        r1 * r2 * r3 * ((d1 + d2 + d3) * (d1 + d2 + d3)) =
      r3 * ((r2 * d1 - r1 * d2) * (r2 * d1 - r1 * d2)) +
        r2 * ((r3 * d1 - r1 * d3) * (r3 * d1 - r1 * d3)) +
        r1 * ((r3 * d2 - r2 * d3) * (r3 * d2 - r2 * d3)) := by
    simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]
    have t1 : r3 * (r2 * d1 * (r2 * d1)) = r3 * (r2 * r2 * (d1 * d1)) := by ac_rfl
    have t2 : r3 * (r1 * d2 * (r1 * d2)) = r3 * (r1 * r1 * (d2 * d2)) := by ac_rfl
    have t3 : r2 * (r3 * d1 * (r3 * d1)) = r2 * (r3 * r3 * (d1 * d1)) := by ac_rfl
    have t4 : r2 * (r1 * d3 * (r1 * d3)) = r2 * (r1 * r1 * (d3 * d3)) := by ac_rfl
    have t5 : r1 * (r3 * d2 * (r3 * d2)) = r1 * (r3 * r3 * (d2 * d2)) := by ac_rfl
    have t6 : r1 * (r2 * d3 * (r2 * d3)) = r1 * (r2 * r2 * (d3 * d3)) := by ac_rfl
    have x1 : r3 * (r2 * d1 * (r1 * d2)) = r1 * r2 * r3 * (d1 * d2) := by ac_rfl
    have x2 : r3 * (r1 * d2 * (r2 * d1)) = r1 * r2 * r3 * (d2 * d1) := by ac_rfl
    have x3 : r2 * (r3 * d1 * (r1 * d3)) = r1 * r2 * r3 * (d1 * d3) := by ac_rfl
    have x4 : r2 * (r1 * d3 * (r3 * d1)) = r1 * r2 * r3 * (d3 * d1) := by ac_rfl
    have x5 : r1 * (r3 * d2 * (r2 * d3)) = r1 * r2 * r3 * (d2 * d3) := by ac_rfl
    have x6 : r1 * (r2 * d3 * (r3 * d2)) = r1 * r2 * r3 * (d3 * d2) := by ac_rfl
    have l1 : r1 * (r2 * r3 * (d1 * d1)) = r1 * r2 * r3 * (d1 * d1) := by ac_rfl
    have l2 : r1 * (r1 * r3 * (d2 * d2)) = r3 * (r1 * r1 * (d2 * d2)) := by ac_rfl
    have l3 : r1 * (r1 * r2 * (d3 * d3)) = r2 * (r1 * r1 * (d3 * d3)) := by ac_rfl
    have l4 : r2 * (r2 * r3 * (d1 * d1)) = r3 * (r2 * r2 * (d1 * d1)) := by ac_rfl
    have l5 : r2 * (r1 * r3 * (d2 * d2)) = r1 * r2 * r3 * (d2 * d2) := by ac_rfl
    have l6 : r2 * (r1 * r2 * (d3 * d3)) = r1 * (r2 * r2 * (d3 * d3)) := by ac_rfl
    have l7 : r3 * (r2 * r3 * (d1 * d1)) = r2 * (r3 * r3 * (d1 * d1)) := by ac_rfl
    have l8 : r3 * (r1 * r3 * (d2 * d2)) = r1 * (r3 * r3 * (d2 * d2)) := by ac_rfl
    have l9 : r3 * (r1 * r2 * (d3 * d3)) = r1 * r2 * r3 * (d3 * d3) := by ac_rfl
    omega
  have hn1 : 0 <= r3 * ((r2 * d1 - r1 * d2) * (r2 * d1 - r1 * d2)) :=
    Int.mul_nonneg hr3 (int_sq_nonneg _)
  have hn2 : 0 <= r2 * ((r3 * d1 - r1 * d3) * (r3 * d1 - r1 * d3)) :=
    Int.mul_nonneg hr2 (int_sq_nonneg _)
  have hn3 : 0 <= r1 * ((r3 * d2 - r2 * d3) * (r3 * d2 - r2 * d3)) :=
    Int.mul_nonneg hr1 (int_sq_nonneg _)
  omega

/--
8. Efron-Stein orthogonal subspace gap lemma (Lemma 1.3):
When ||K_A f||^2 + ||K_B f||^2 <= ||f||^2, the lower bound gives 2||f||^2 - ||K_A f||^2 - ||K_B f||^2 >= ||f||^2.
-/
theorem efron_stein_orth_gap (f2 fA2 fB2 : Int) (h : fA2 + fB2 <= f2) :
    2 * f2 - fA2 - fB2 >= f2 := by
  omega

/--
9. Asymptotic unboundedness of the separation ratio (a + 1)/4 = (n + 2)/8:
For every candidate constant C : Nat, choosing m = 2*C (so a = 2*m + 1 = 4*C + 1
and n = 2*a = 8*C + 2) gives a + 1 > 4 * C and n + 2 > 8 * C.
-/
theorem ratio_unbounded_odd (C : Nat) :
    let m := 2 * C
    let a := 2 * m + 1
    let n := 2 * a
    (a + 1 > 4 * C) ∧ (n + 2 > 8 * C) := by
  omega

/--
10. Star spectral-gap denominator bound for Theorem 2(a):
For n >= 2 and 0 < gamma <= D (representing 1 - lambda = gamma / D in (0, 1]),
  n * D / gamma - 1 >= n * D / (2 * gamma), cleared of denominators: 2*(n*D - gamma) >= n*D.
-/
theorem star_gap_factor_bound (n gamma D : Int) (hn : 2 <= n) (hpos : 0 < gamma) (hle : gamma <= D) :
    2 * (n * D - gamma) >= n * D := by
  have h1 : 2 <= n := hn
  have h2 : n * D >= 2 * D := by
    have : 0 <= (n - 2) * D := Int.mul_nonneg (by omega) (by omega)
    rw [Int.sub_mul] at this
    omega
  omega

end PC652Lemmas
