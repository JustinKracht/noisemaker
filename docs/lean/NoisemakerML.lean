import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Exact population ML calculations in Noisemaker

In `scale_direction()` the eigenvalues of the whitened error direction are
`eigenvalue i`. The factors `1 + t * eigenvalue i` must all be positive.
This file checks the real-valued scalar problem after that spectral reduction.
-/

open scoped BigOperators
open Set

namespace Noisemaker

noncomputable def rayDiscrepancy {ι : Type*} [Fintype ι] (eigenvalue : ι → ℝ)
    (t : ℝ) : ℝ :=
  ∑ i, (t * eigenvalue i - Real.log (1 + t * eigenvalue i))

theorem rayDiscrepancy_zero {ι : Type*} [Fintype ι] (eigenvalue : ι → ℝ) :
    rayDiscrepancy eigenvalue 0 = 0 := by
  simp [rayDiscrepancy]

theorem rayDiscrepancy_derivative {ι : Type*} [Fintype ι] (eigenvalue : ι → ℝ)
    (t : ℝ) (h : ∀ i, 0 < 1 + t * eigenvalue i) :
    HasDerivAt (rayDiscrepancy eigenvalue)
      (∑ i, t * eigenvalue i ^ 2 / (1 + t * eigenvalue i)) t := by
  unfold rayDiscrepancy
  refine HasDerivAt.fun_sum (u := Finset.univ) (fun i _ ↦ ?_)
  have linear : HasDerivAt (fun x : ℝ ↦ x * eigenvalue i) (eigenvalue i) t :=
    (hasDerivAt_id t).mul_const (eigenvalue i) |>.congr_deriv (one_mul _)
  have term := linear.sub ((linear.const_add 1).log (h i).ne')
  refine term.congr_deriv ?_
  apply (eq_div_iff (h i).ne').mpr
  rw [sub_mul, div_mul_cancel₀ _ (h i).ne']
  ring

private theorem admissible_between {ι : Type*} {eigenvalue : ι → ℝ} {t b : ℝ}
    (ht : 0 ≤ t) (htb : t ≤ b) (hb : ∀ i, 0 < 1 + b * eigenvalue i) :
    ∀ i, 0 < 1 + t * eigenvalue i := by
  intro i
  by_cases hi : 0 ≤ eigenvalue i
  · have := mul_nonneg ht hi
    linarith
  · have := mul_le_mul_of_nonpos_right htb (le_of_lt (lt_of_not_ge hi))
    linarith [hb i]

private theorem rayDiscrepancy_continuousOn {ι : Type*} [Fintype ι]
    (eigenvalue : ι → ℝ) {a b : ℝ} (ha : 0 ≤ a)
    (hb : ∀ i, 0 < 1 + b * eigenvalue i) :
    ContinuousOn (rayDiscrepancy eigenvalue) (Icc a b) := by
  intro t ht
  exact (rayDiscrepancy_derivative eigenvalue t
    (admissible_between (ha.trans ht.1) ht.2 hb)).continuousAt.continuousWithinAt

/-- Discrepancy strictly increases along any nonzero admissible positive ray. -/
theorem rayDiscrepancy_lt {ι : Type*} [Fintype ι] (eigenvalue : ι → ℝ)
    (hnz : ∃ i, eigenvalue i ≠ 0) {a b : ℝ} (ha : 0 ≤ a)
    (hab : a < b) (hb : ∀ i, 0 < 1 + b * eigenvalue i) :
    rayDiscrepancy eigenvalue a < rayDiscrepancy eigenvalue b := by
  have monotone : StrictMonoOn (rayDiscrepancy eigenvalue) (Icc a b) := by
    refine strictMonoOn_of_deriv_pos (convex_Icc a b)
      (rayDiscrepancy_continuousOn eigenvalue ha hb) ?_
    intro t ht
    rw [interior_Icc] at ht
    have ht_pos : 0 < t := ha.trans_lt ht.1
    have ht_admissible := admissible_between ht_pos.le ht.2.le hb
    rw [(rayDiscrepancy_derivative eigenvalue t ht_admissible).deriv]
    obtain ⟨i, hi⟩ := hnz
    refine Finset.sum_pos' (fun j _ ↦ ?_) ⟨i, Finset.mem_univ i, ?_⟩
    · exact div_nonneg (mul_nonneg ht_pos.le (sq_nonneg _)) (ht_admissible j).le
    · exact div_pos (mul_pos ht_pos (sq_pos_of_ne_zero hi)) (ht_admissible i)
  exact monotone (left_mem_Icc.mpr hab.le) (right_mem_Icc.mpr hab.le) hab

/-- A negative eigenvalue gives a finite positive-definite boundary. For any
positive target, the exact discrepancy equation has one admissible positive root. -/
theorem existsUnique_positive_scale {ι : Type*} [Fintype ι] (eigenvalue : ι → ℝ)
    (hnegative : ∃ i, eigenvalue i < 0) {target : ℝ} (htarget : 0 < target) :
    ∃! t : ℝ, 0 < t ∧ (∀ i, 0 < 1 + t * eigenvalue i) ∧
      rayDiscrepancy eigenvalue t = target := by
  classical
  obtain ⟨j, hj⟩ := hnegative
  obtain ⟨m, _, hmin⟩ := Finset.exists_min_image Finset.univ eigenvalue
    ⟨j, Finset.mem_univ j⟩
  have hm : eigenvalue m < 0 := (hmin j (Finset.mem_univ j)).trans_lt hj
  let q := Real.exp (-target - 2)
  have hq_pos : 0 < q := Real.exp_pos _
  have hq_lt : q < 1 := Real.exp_lt_one_iff.mpr (by linarith)
  let b := (q - 1) / eigenvalue m
  have hb_pos : 0 < b := div_pos_of_neg_of_neg (sub_neg.mpr hq_lt) hm
  have hbm : 1 + b * eigenvalue m = q := by
    dsimp only [b]
    rw [div_mul_cancel₀ _ hm.ne]
    ring
  have hb : ∀ i, 0 < 1 + b * eigenvalue i := by
    intro i
    have := mul_le_mul_of_nonneg_left (hmin i (Finset.mem_univ i)) hb_pos.le
    linarith
  have hb_large : target < rayDiscrepancy eigenvalue b := by
    have hlog : Real.log q = -target - 2 := Real.log_exp _
    have hterm : target < b * eigenvalue m - Real.log (1 + b * eigenvalue m) := by
      rw [hbm, hlog]
      linarith
    have hsum : b * eigenvalue m - Real.log (1 + b * eigenvalue m) ≤
        rayDiscrepancy eigenvalue b := by
      unfold rayDiscrepancy
      exact Finset.single_le_sum
        (fun i _ ↦ sub_nonneg.mpr (Real.log_one_add_le_self (by linarith [hb i])))
        (Finset.mem_univ m)
    exact hterm.trans_le hsum
  have htarget_mem : target ∈ Icc (rayDiscrepancy eigenvalue 0)
      (rayDiscrepancy eigenvalue b) := by
    rw [rayDiscrepancy_zero]
    exact ⟨htarget.le, hb_large.le⟩
  obtain ⟨t, ht, ht_value⟩ := intermediate_value_Icc hb_pos.le
    (rayDiscrepancy_continuousOn eigenvalue le_rfl hb) htarget_mem
  have ht_pos : 0 < t := lt_of_le_of_ne ht.1 (by
    intro hz
    rw [← hz, rayDiscrepancy_zero] at ht_value
    exact htarget.ne' ht_value.symm)
  have ht_admissible := admissible_between ht.1 ht.2 hb
  refine ⟨t, ⟨ht_pos, ht_admissible, ht_value⟩, ?_⟩
  intro u ⟨hu_pos, hu_admissible, hu_value⟩
  rcases lt_trichotomy u t with h | h | h
  · have := rayDiscrepancy_lt eigenvalue ⟨j, hj.ne⟩ hu_pos.le h ht_admissible
    linarith
  · exact h
  · have := rayDiscrepancy_lt eigenvalue ⟨j, hj.ne⟩ ht_pos.le h hu_admissible
    linarith

/-- A nonzero traceless projected direction has a negative eigenvalue, so the
unique admissible scale exists at every positive fixed population RMSEA. -/
theorem existsUnique_projected_rmsea_scale {ι : Type*} [Fintype ι]
    (eigenvalue : ι → ℝ) (htrace : ∑ i, eigenvalue i = 0)
    (hnz : ∃ i, eigenvalue i ≠ 0) {df r : ℝ} (hdf : 0 < df) (hr : 0 < r) :
    ∃! t : ℝ, 0 < t ∧ (∀ i, 0 < 1 + t * eigenvalue i) ∧
      Real.sqrt (rayDiscrepancy eigenvalue t / df) = r := by
  have hnegative : ∃ i, eigenvalue i < 0 := by
    by_contra! hall
    obtain ⟨i, hi⟩ := hnz
    have hsum : 0 < ∑ j, eigenvalue j :=
      Finset.sum_pos' (fun j _ ↦ hall j) ⟨i, Finset.mem_univ i, lt_of_le_of_ne (hall i) (Ne.symm hi)⟩
    exact (ne_of_gt hsum) htrace
  have htarget : 0 < df * r ^ 2 := mul_pos hdf (sq_pos_of_ne_zero hr.ne')
  obtain ⟨t, ⟨ht, ht_admissible, ht_target⟩, ht_unique⟩ :=
    existsUnique_positive_scale eigenvalue hnegative htarget
  have hbridge (u : ℝ) :
      rayDiscrepancy eigenvalue u = df * r ^ 2 ↔
        Real.sqrt (rayDiscrepancy eigenvalue u / df) = r := by
    constructor
    · intro hu
      rw [hu, mul_div_cancel_left₀ _ hdf.ne', Real.sqrt_sq hr.le]
    · intro hu
      have hnonneg : 0 ≤ rayDiscrepancy eigenvalue u / df := by
        by_contra! h
        rw [Real.sqrt_eq_zero_of_nonpos h.le] at hu
        linarith
      have hsq := Real.sq_sqrt hnonneg
      rw [hu] at hsq
      rw [eq_div_iff hdf.ne'] at hsq
      linarith only [hsq, mul_comm (r ^ 2) df]
  refine ⟨t, ⟨ht, ht_admissible, (hbridge t).mp ht_target⟩, ?_⟩
  intro u ⟨hu, hu_admissible, hu_target⟩
  exact ht_unique u ⟨hu, hu_admissible, (hbridge u).mpr hu_target⟩

/-- Under zero trace, the baseline discrepancy is the original baseline plus
the achieved target discrepancy. Cancel the degrees of freedom in CFI. -/
theorem projected_cfi (df κ r : ℝ) (hdf : 0 < df) (hκ : 0 < κ) :
    1 - (df * r ^ 2) / (df * κ + df * r ^ 2) = κ / (κ + r ^ 2) := by
  have hden : 0 < κ + r ^ 2 := lt_of_lt_of_le hκ (le_add_of_nonneg_right (sq_nonneg r))
  rw [← mul_add]
  field_simp [hdf.ne', hden.ne']
  ring

/-- A minimum CFI on the projected reference curve is equivalent to an upper
bound on squared RMSEA. Taking square roots gives the cutoff in fit_space(). -/
theorem projected_cfi_cutoff (κ r c : ℝ) (hκ : 0 < κ) (hc : 0 < c) :
    c ≤ κ / (κ + r ^ 2) ↔ r ^ 2 ≤ κ * (1 - c) / c := by
  have hden : 0 < κ + r ^ 2 := lt_of_lt_of_le hκ (le_add_of_nonneg_right (sq_nonneg r))
  rw [le_div_iff₀ hden, le_div_iff₀ hc]
  constructor <;> intro h <;> nlinarith only [h]

/-- The largest nonnegative RMSEA passing a CFI minimum on the reference curve. -/
theorem projected_rmsea_cutoff (κ r c : ℝ) (hκ : 0 < κ) (hr : 0 ≤ r)
    (hc : 0 < c) (hc_one : c ≤ 1) :
    c ≤ κ / (κ + r ^ 2) ↔ r ≤ Real.sqrt (κ * (1 - c) / c) := by
  rw [Real.le_sqrt hr (div_nonneg (mul_nonneg hκ.le (sub_nonneg.mpr hc_one)) hc.le)]
  exact projected_cfi_cutoff κ r c hκ hc

/-- At fixed discrepancy and positive independence discrepancy, CFI decreases
with the trace term. This converts trace extrema into CFI endpoints. -/
theorem fixed_cfi_antitone_in_trace {f baseline trace₁ trace₂ : ℝ} (hf : 0 ≤ f)
    (htrace : trace₁ ≤ trace₂) (hbase : 0 < f + baseline - trace₂) :
    1 - f / (f + baseline - trace₂) ≤ 1 - f / (f + baseline - trace₁) := by
  have hden : f + baseline - trace₂ ≤ f + baseline - trace₁ := by linarith
  have hfrac := div_le_div_of_nonneg_left hf hbase hden
  linarith

/-- Sufficiency of the trace extremum certificate in fit_space(). The gap
identity is obtained from the candidate precision equation and the unit
diagonal constraint. Here z contains the eigenvalues of the other feasible
matrix whitened by the candidate, each shifted by minus one. -/
theorem trace_extremum_certificate {ι : Type*} [Fintype ι] (z : ι → ℝ)
    (hz : ∀ i, -1 < z i) {a traceChange discrepancy target : ℝ}
    (hgap : discrepancy - target =
      (1 - a) * traceChange + ∑ i, (z i - Real.log (1 + z i)))
    (hfeasible : discrepancy ≤ target) :
    (1 < a → 0 ≤ traceChange) ∧ (a < 1 → traceChange ≤ 0) := by
  have hsum : 0 ≤ ∑ i, (z i - Real.log (1 + z i)) :=
    Finset.sum_nonneg (fun i _ ↦ sub_nonneg.mpr (Real.log_one_add_le_self (hz i)))
  have hproduct : (1 - a) * traceChange ≤ 0 := by linarith
  constructor
  · intro ha
    by_contra! h
    exact (not_lt_of_ge hproduct) (mul_pos_of_neg_of_neg (by linarith) h)
  · intro ha
    by_contra! h
    exact (not_lt_of_ge hproduct) (mul_pos (by linarith) h)

#print axioms existsUnique_projected_rmsea_scale
#print axioms projected_cfi
#print axioms projected_rmsea_cutoff
#print axioms fixed_cfi_antitone_in_trace
#print axioms trace_extremum_certificate

end Noisemaker
