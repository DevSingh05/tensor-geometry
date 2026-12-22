import Mathlib

/-!
# Rates of conversion into matrix multiplication

This file accompanies the paper "The rate of conversion of W-tensors into matrix multiplication"
(papers/01-w-rate). It formalises the general bound of Proposition 3.1 and Corollary 4.1.

Tensors are abstracted as a monoid `Ten` (tensor product as multiplication) carrying an
asymptotic-degeneration relation `le`. The facts from Strassen's theory of the asymptotic
spectrum that the paper uses are recorded as fields of `Setting`; they are hypotheses, not
axioms. From them we prove

* `rate_le`   : every achievable rate is at most `log₂ R̃(T) / ω`;
* `rate_ge`   : rates arbitrarily close to `log₂ Q̃(T) / ω` are achievable;
* `W_bounds`  : with `R̃ = 2`, `Q̃ = 2^(log₂ 3 - 2/3)` and `ω = 9/4`,
                `0.408 < (4/9)·h(1/3) ≤ r ≤ 4/9`, where `r` is the supremum of achievable rates.

The improved lower bound `r(W) ≥ 0.4261` of Theorem 5.2 uses the Coppersmith–Winograd laser
method, which is not formalised here; its numerical part is certified in
`papers/01-w-rate/compute/certify.py`.
-/

open Real

namespace TensorGeometry.WRate

/-- The inputs. `le S T` means that `S` is an asymptotic degeneration of `T`;
`mm N` is the matrix multiplication tensor `⟨N,N,N⟩`, `unit m` the unit tensor `⟨m⟩`,
`Rt` and `Qt` asymptotic rank and asymptotic subrank. -/
structure Setting (Ten : Type*) [Monoid Ten] where
  le : Ten → Ten → Prop
  le_trans : ∀ {A B C : Ten}, le A B → le B C → le A C
  mm : ℕ → Ten
  unit : ℕ → Ten
  ω : ℝ
  Rt : Ten → ℝ
  Qt : Ten → ℝ
  ω_pos : 0 < ω
  /-- `R̃(T^n) = R̃(T)^n` -/
  Rt_pow : ∀ (T : Ten) (n : ℕ), Rt (T ^ n) = Rt T ^ n
  /-- `Q̃(T^n) = Q̃(T)^n` -/
  Qt_pow : ∀ (T : Ten) (n : ℕ), Qt (T ^ n) = Qt T ^ n
  /-- `R̃(⟨N,N,N⟩) = N^ω` and `R̃` is monotone under asymptotic degeneration -/
  rank_mono : ∀ (N : ℕ) (X : Ten), le (mm N) X → (N : ℝ) ^ ω ≤ Rt X
  /-- consequence of the definition of `Q̃`: `⟨m⟩ ≲ X` whenever `m ≤ Q̃(X)` -/
  sub_unit : ∀ (m : ℕ) (X : Ten), (m : ℝ) ≤ Qt X → le (unit m) X
  /-- consequence of `R̃(⟨N,N,N⟩) = N^ω`: `⟨N,N,N⟩ ≲ ⟨m⟩` once `N^ω ≤ m` -/
  unit_mm : ∀ (m N : ℕ), (N : ℝ) ^ ω ≤ m → le (mm N) (unit m)

variable {Ten : Type*} [Monoid Ten] (S : Setting Ten)

/-- The rates `log₂ N / n` witnessed by `⟨N,N,N⟩ ≲ T^n`. -/
def rates (T : Ten) : Set ℝ :=
  {x | ∃ n N : ℕ, 0 < n ∧ 0 < N ∧ S.le (S.mm N) (T ^ n) ∧ x = logb 2 N / n}

/-- The conversion rate `r(T)`. -/
noncomputable def rate (T : Ten) : ℝ := sSup (rates S T)

theorem rate_le (T : Ten) :
    ∀ x ∈ rates S T, x ≤ logb 2 (S.Rt T) / S.ω := by
  rintro x ⟨n, N, hn, hN, hle, rfl⟩
  have h1 := S.rank_mono N (T ^ n) hle
  rw [S.Rt_pow] at h1
  have hNpos : (0 : ℝ) < N := by exact_mod_cast hN
  have hlog : logb 2 ((N : ℝ) ^ S.ω) ≤ logb 2 (S.Rt T ^ n) :=
    logb_le_logb_of_le (by norm_num) (rpow_pos_of_pos hNpos _) h1
  rw [logb_rpow_eq_mul_logb_of_pos hNpos, logb_pow] at hlog
  have hnpos : (0 : ℝ) < n := by exact_mod_cast hn
  rw [div_le_div_iff₀ hnpos S.ω_pos]
  nlinarith [hlog]

lemma half_le_floor {x : ℝ} (hx : 1 ≤ x) : x / 2 ≤ (⌊x⌋₊ : ℝ) := by
  rcases lt_or_ge x 2 with h | h
  · have : (1 : ℝ) ≤ ⌊x⌋₊ := by exact_mod_cast Nat.one_le_floor_iff x |>.mpr hx
    linarith
  · have := Nat.lt_floor_add_one x
    linarith

theorem rate_ge (T : Ten) (hQ : 1 < S.Qt T) (δ : ℝ) (hδ : 0 < δ) :
    ∃ x ∈ rates S T, logb 2 (S.Qt T) / S.ω - δ ≤ x := by
  have hω := S.ω_pos
  obtain ⟨n, hn⟩ := exists_nat_gt ((1 / S.ω + 1) / δ)
  have hnpos' : (0 : ℝ) < n := lt_trans (by positivity) hn
  have hnpos : 0 < n := by exact_mod_cast hnpos'
  set q : ℝ := S.Qt T ^ n with hq
  have hq1 : 1 ≤ q := one_le_pow₀ hQ.le
  set m : ℕ := ⌊q⌋₊ with hm
  have hm1 : (1 : ℝ) ≤ m := by exact_mod_cast Nat.one_le_floor_iff q |>.mpr hq1
  have hmq : (m : ℝ) ≤ q := Nat.floor_le (by linarith)
  set y : ℝ := (m : ℝ) ^ (1 / S.ω) with hy
  have hy1 : 1 ≤ y := one_le_rpow hm1 (by positivity)
  set N : ℕ := ⌊y⌋₊ with hN
  have hN1 : (1 : ℝ) ≤ N := by exact_mod_cast Nat.one_le_floor_iff y |>.mpr hy1
  have hNy : (N : ℝ) ≤ y := Nat.floor_le (by linarith)
  -- the degeneration chain ⟨N,N,N⟩ ≲ ⟨m⟩ ≲ T^n
  have h_unit : S.le (S.unit m) (T ^ n) := S.sub_unit m _ (by rw [S.Qt_pow]; exact hmq)
  have h_mm : S.le (S.mm N) (S.unit m) := by
    apply S.unit_mm
    calc (N : ℝ) ^ S.ω ≤ y ^ S.ω := rpow_le_rpow (by linarith) hNy hω.le
      _ = m := by rw [hy, ← rpow_mul (by linarith), one_div_mul_cancel hω.ne', rpow_one]
  have hNpos : 0 < N := by exact_mod_cast (show (0:ℝ) < N by linarith)
  refine ⟨logb 2 N / n, ⟨n, N, hnpos, hNpos, S.le_trans h_mm h_unit, rfl⟩, ?_⟩
  -- estimate log₂ N from below
  have hb : (1 : ℝ) < 2 := by norm_num
  have e1 : logb 2 (y / 2) ≤ logb 2 N :=
    logb_le_logb_of_le hb (by linarith) (half_le_floor hy1)
  have e2 : logb 2 (q / 2) ≤ logb 2 m :=
    logb_le_logb_of_le hb (by linarith) (half_le_floor hq1)
  have hy' : logb 2 (y / 2) = (1 / S.ω) * logb 2 m - 1 := by
    rw [logb_div (by linarith) (by norm_num), logb_self_eq_one hb, hy,
      logb_rpow_eq_mul_logb_of_pos (by linarith)]
  have hq' : logb 2 (q / 2) = n * logb 2 (S.Qt T) - 1 := by
    rw [logb_div (by linarith) (by norm_num), logb_self_eq_one hb, hq, logb_pow]
  have key : (n * logb 2 (S.Qt T) - 1) / S.ω - 1 ≤ logb 2 N := by
    have : (1 / S.ω) * (n * logb 2 (S.Qt T) - 1) ≤ (1 / S.ω) * logb 2 m :=
      mul_le_mul_of_nonneg_left (by linarith) (by positivity)
    rw [div_eq_inv_mul] ; rw [one_div] at this hy'
    linarith
  -- divide by n
  have hδn : (1 / S.ω + 1) / n < δ := by
    rw [div_lt_iff₀ hnpos']; rw [div_lt_iff₀ hδ] at hn; linarith
  rw [le_div_iff₀ hnpos']
  have : (logb 2 (S.Qt T) / S.ω - δ) * n ≤ logb 2 (S.Qt T) / S.ω * n - (1 / S.ω + 1) := by
    have := (div_lt_iff₀ hnpos').mp hδn
    nlinarith
  have h3 : (n * logb 2 (S.Qt T) - 1) / S.ω - 1
      = logb 2 (S.Qt T) / S.ω * n - (1 / S.ω + 1) := by
    field_simp
    ring
  linarith

/-- Two-sided bound on the conversion rate. -/
theorem rate_bounds (T : Ten) (hQ : 1 < S.Qt T) :
    logb 2 (S.Qt T) / S.ω ≤ rate S T ∧ rate S T ≤ logb 2 (S.Rt T) / S.ω := by
  have hbdd : BddAbove (rates S T) := ⟨_, rate_le S T⟩
  obtain ⟨x0, hx0, -⟩ := rate_ge S T hQ 1 one_pos
  constructor
  · refine le_of_forall_sub_le fun δ hδ => ?_
    obtain ⟨x, hx, hle⟩ := rate_ge S T hQ δ hδ
    exact hle.trans (le_csSup hbdd hx)
  · exact csSup_le ⟨x0, hx0⟩ (rate_le S T)

/-! ## The W-tensor -/

lemma logb_two_three_gt : (84 : ℝ) / 53 < logb 2 3 := by
  rw [lt_logb_iff_rpow_lt (by norm_num) (by norm_num)]
  have h : ((2 : ℝ) ^ ((84 : ℝ) / 53)) ^ (53 : ℕ) < (3 : ℝ) ^ (53 : ℕ) := by
    rw [← rpow_natCast, ← rpow_mul (by norm_num)]
    norm_num
  exact lt_of_pow_lt_pow_left₀ 53 (by norm_num) h

lemma logb_two_three_lt : logb 2 3 < (5 : ℝ) / 3 := by
  rw [logb_lt_iff_lt_rpow (by norm_num) (by norm_num)]
  have h : (3 : ℝ) ^ (3 : ℕ) < ((2 : ℝ) ^ ((5 : ℝ) / 3)) ^ (3 : ℕ) := by
    rw [← rpow_natCast ((2 : ℝ) ^ _), ← rpow_mul (by norm_num)]
    norm_num
  exact lt_of_pow_lt_pow_left₀ 3 (by positivity) h

/-- `h(1/3) = log₂ 3 - 2/3`, the binary entropy at `1/3`. -/
noncomputable def h13 : ℝ := logb 2 3 - 2 / 3

/-- **Corollary.** For the W-tensor (`R̃(W) = 2`, `Q̃(W) = 2^{h(1/3)}`) and `ω = 9/4`:
`0.408 < (4/9)·h(1/3) ≤ r(W) ≤ 4/9`. -/
theorem W_bounds (W : Ten) (hω : S.ω = 9 / 4) (hR : S.Rt W = 2)
    (hQ : S.Qt W = (2 : ℝ) ^ h13) :
    (0.408 : ℝ) < 4 / 9 * h13 ∧ 4 / 9 * h13 ≤ rate S W ∧ rate S W ≤ 4 / 9 := by
  have hh : (84 : ℝ) / 53 - 2 / 3 < h13 := by unfold h13; linarith [logb_two_three_gt]
  have hQ1 : 1 < S.Qt W := by
    rw [hQ]; exact one_lt_rpow (by norm_num) (by linarith)
  obtain ⟨lo, hi⟩ := rate_bounds S W hQ1
  rw [hQ, logb_rpow (by norm_num) (by norm_num), hω] at lo
  rw [hR, logb_self_eq_one (by norm_num), hω] at hi
  refine ⟨by linarith, by linarith [lo], by linarith [hi]⟩

end TensorGeometry.WRate
