import Mathlib.Analysis.Complex.Exponential
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Scalar and finite-dimensional estimates for the massless sinh–Gordon dynamics

The analytic inputs are hypotheses here. These lemmas do not construct a stochastic process.
-/

namespace SinhGordon

/-- Lower bound on the mean density from the constant mode. -/
theorem constantMode (a variance μ m γ : ℝ) (ha : 0 < a) (hμ : 0 < μ)
    (hm : 0 ≤ m) (hγ : 0 < γ)
    (hdual : a ^ 2 ≤ variance * μ * m * a) (hgap : γ * variance ≤ a) :
    γ / μ ≤ m := by
  apply (div_le_iff₀ hμ).mpr
  apply le_of_mul_le_mul_right _ (pow_pos ha 2)
  calc
    γ * a ^ 2 ≤ γ * (variance * μ * m * a) := mul_le_mul_of_nonneg_left hdual hγ.le
    _ = γ * variance * (μ * m * a) := by ring
    _ ≤ a * (μ * m * a) := mul_le_mul_of_nonneg_right hgap (by positivity)
    _ = m * μ * a ^ 2 := by ring

/-- Coercivity after separating the spatial mean and the centered component.
Here D is the diffusion energy and V the energy from killing. -/
theorem jointCoercivity (γ m C D V r u : ℝ) (hγ : 0 < γ) (hm : 0 < m)
    (hC : 0 ≤ C) (hD : 0 ≤ D) (hV : 0 ≤ V) (hr : 0 ≤ r)
    (hgap : γ * u ^ 2 ≤ D)
    (hmean : m * r ^ 2 ≤ Real.sqrt m * r * Real.sqrt V + C * r * Real.sqrt (D + u ^ 2)) :
    r ^ 2 + u ^ 2 ≤
      (1 / γ + 2 / m + 2 * C ^ 2 * (1 + 1 / γ) / m ^ 2) * (D + V) := by
  have hu : u ^ 2 ≤ (1 / γ) * (D + V) := by
    rw [div_mul_eq_mul_div, one_mul]
    exact (le_div_iff₀ hγ).mpr (by linarith)
  have he : D + u ^ 2 ≤ (1 + 1 / γ) * (D + V) := by linarith
  have hmr : m * r ≤ Real.sqrt m * Real.sqrt V + C * Real.sqrt (D + u ^ 2) := by
    rcases hr.eq_or_lt with e | hp
    · rw [← e, mul_zero]
      positivity
    · apply le_of_mul_le_mul_right _ hp
      linarith
  have hsq :
      m ^ 2 * r ^ 2 ≤ 2 * (m * V) + 2 * (C ^ 2 * (D + u ^ 2)) := by
    have h := pow_le_pow_left₀ (by positivity : 0 ≤ m * r) hmr 2
    calc
      m ^ 2 * r ^ 2 = (m * r) ^ 2 := (mul_pow _ _ _).symm
      _ ≤ _ := h
      _ ≤ 2 * (Real.sqrt m * Real.sqrt V) ^ 2 +
            2 * (C * Real.sqrt (D + u ^ 2)) ^ 2 := by
              linarith [sq_nonneg (Real.sqrt m * Real.sqrt V - C * Real.sqrt (D + u ^ 2))]
      _ = _ := by
        rw [mul_pow, mul_pow C, Real.sq_sqrt hm.le, Real.sq_sqrt hV,
            Real.sq_sqrt (by positivity : 0 ≤ D + u ^ 2)]
  have hr2 : r ^ 2 ≤ (2 / m + 2 * C ^ 2 * (1 + 1 / γ) / m ^ 2) * (D + V) := by
    apply le_of_mul_le_mul_left _ (pow_pos hm 2)
    calc
      m ^ 2 * r ^ 2 ≤ _ := hsq
      _ ≤ 2 * (m * (D + V)) + 2 * (C ^ 2 * ((1 + 1 / γ) * (D + V))) := by
          linarith [mul_le_mul_of_nonneg_left he (sq_nonneg C), mul_nonneg hm.le hD]
      _ = _ := by field_simp
  linarith

/-- The finite symmetric Schur estimate with a uniform row sum bound. -/
theorem schur {ι : Type} (s : Finset ι) (K : ι → ι → ℝ) (x : ι → ℝ) (B : ℝ)
    (hk : ∀ i j, 0 ≤ K i j) (hs : ∀ i j, K i j = K j i)
    (hb : ∀ i ∈ s, ∑ j ∈ s, K i j ≤ B) :
    ∑ i ∈ s, ∑ j ∈ s, K i j * x i * x j ≤ B * ∑ i ∈ s, (x i) ^ 2 := by
  have row : ∑ i ∈ s, ∑ j ∈ s, K i j * (x i) ^ 2 ≤ B * ∑ i ∈ s, (x i) ^ 2 := by
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun i hi => ?_
    rw [← Finset.sum_mul]
    exact mul_le_mul_of_nonneg_right (hb i hi) (sq_nonneg _)
  have col : ∑ i ∈ s, ∑ j ∈ s, K j i * (x j) ^ 2 ≤ B * ∑ i ∈ s, (x i) ^ 2 := by
    rw [Finset.sum_comm]
    exact row
  have combined : 2 * (∑ i ∈ s, ∑ j ∈ s, K i j * x i * x j) ≤
      (∑ i ∈ s, ∑ j ∈ s, K i j * (x i) ^ 2) +
      (∑ i ∈ s, ∑ j ∈ s, K j i * (x j) ^ 2) := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun i _ => ?_
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_le_sum fun j _ => ?_
    rw [hs j i]
    linarith [mul_nonneg (hk i j) (sq_nonneg (x i - x j))]
  linarith

/-- A telescoping estimate for the dyadic trace argument. -/
theorem dyadicTrace (F : ℕ → ℝ) (A q : ℝ) (hA : 0 ≤ A) (hq : 0 ≤ q)
    (hq' : q < 1) (h : ∀ j, F (j + 1) - F j ≤ A * q ^ j) (n : ℕ) :
    F n ≤ F 0 + A / (1 - q) := by
  have hpos : 0 < 1 - q := sub_pos.mpr hq'
  have ht : ∀ k, (F k - F 0) * (1 - q) ≤ A * (1 - q ^ k) := by
    intro k
    induction k with
    | zero => simp
    | succ j ih =>
      rw [pow_succ]
      linarith [mul_le_mul_of_nonneg_right (h j) hpos.le]
  have hfinal : F n - F 0 ≤ A / (1 - q) := by
    apply (le_div_iff₀ hpos).mpr
    linarith [ht n, mul_nonneg hA (pow_nonneg hq n)]
  linarith

/-- The positive-side reaction bound after identifying the two exponential traces.
Exchanging the signs of the traces gives the estimate for the negative side. -/
theorem reactionBound (c β x P M : ℝ) (hc : 0 ≤ c) (hβ : 0 ≤ β)
    (hx : 0 ≤ x) (hP : 0 ≤ P) (hM : 0 ≤ M) :
    -c * (Real.exp (β * x) - 1) * P + c * (Real.exp (-(β * x)) - 1) * M ≤
    -c * β * x * P := by
  have hp : β * x ≤ Real.exp (β * x) - 1 := by linarith [Real.add_one_le_exp (β * x)]
  have hn : Real.exp (-(β * x)) ≤ 1 := Real.exp_le_one_iff.mpr (neg_nonpos.mpr (by positivity))
  linarith [mul_le_mul_of_nonneg_left hp (mul_nonneg hc hP),
    mul_le_mul_of_nonneg_left hn (mul_nonneg hc hM)]

#print axioms dyadicTrace
#print axioms reactionBound
#print axioms schur
#print axioms constantMode
#print axioms jointCoercivity

end SinhGordon

