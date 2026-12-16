import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

namespace Strain
open Set

def form (aa bb ab ac bc cos sin : ℝ) :=
  2 * ((aa*cos + ab*sin)^2 + (ab*cos + bb*sin)^2 + (ac*cos + bc*sin)^2 -
    (aa*cos^2 + 2*ab*cos*sin + bb*sin^2)^2)

theorem projection (aa bb ab ac bc cos sin : ℝ) (unit : cos^2+sin^2 = 1) :
    form aa bb ab ac bc cos sin =
      2*((ab*(cos^2-sin^2)+(bb-aa)*sin*cos)^2+(ac*cos+bc*sin)^2) := by
  unfold form
  linear_combination -2*((aa*cos+ab*sin)^2+(ab*cos+bb*sin)^2)*unit

theorem circle (aa bb cc ab ac bc root : ℝ) (hr : root^2 = 1/2) :
    (form aa bb ab ac bc 1 0 + form aa bb ab ac bc 0 1 +
     form aa bb ab ac bc root root + form aa bb ab ac bc root (-root))/4 =
    (aa^2+bb^2+cc^2+2*(ab^2+ac^2+bc^2))/2 - ((aa+bb)^2+2*cc^2)/4 := by
  unfold form
  ring_nf
  simp only [show root^4 = 1/4 by rw [show (4:ℕ) = 2*2 by decide, pow_mul, hr]; norm_num, hr]
  ring

theorem cubic (first second third : ℝ) (hz : first+second+third = 0) :
    6*(first^3+second^3+third^3)^2 ≤ (first^2+second^2+third^2)^3 := by
  rw [show third = -(first+second) by linarith]
  nlinarith only [sq_nonneg ((first-second)*(2*first+second)*(first+2*second))]

theorem production (enst rootD stretch sob piVal : ℝ)
    (hs : sob^6 * (27*piVal^4) = 2)
    (h : 729*stretch^4 ≤ 64*sob^6*enst^3*rootD^12) :
    19683*piVal^4*stretch^4 ≤ 128*enst^3*rootD^12 := by
  nlinarith only [mul_le_mul_of_nonneg_left h (show 0 ≤ 27*piVal^4 by positivity),
    congrArg (fun value : ℝ => 64*value*enst^3*rootD^12) hs]

theorem optimize (vis rootD rate enst piVal : ℝ) (hv : 0 < vis) (hp : 0 < piVal)
    (hd : 0 ≤ rootD) (he : 0 ≤ enst)
    (h : 19683*piVal^4*(rate+2*vis*rootD^4)^4 ≤ 128*enst^3*rootD^12) :
    11664*piVal^4*vis^3*rate ≤ enst^3 := by
  by_cases zero : rootD = 0
  · subst rootD
    simp at h
    have hr : rate ≤ 0 := by
      by_contra! bad
      exact (not_lt_of_ge h) (by positivity)
    exact (mul_nonpos_of_nonneg_of_nonpos (by positivity) hr).trans (by positivity)
  have pos : 0 < rootD := lt_of_le_of_ne hd (Ne.symm zero)
  have aux : 2048*vis^3*rootD^12*rate ≤ 27*(rate+2*vis*rootD^4)^4 := by
    nlinarith only [sq_nonneg ((3*rate-2*vis*rootD^4)*(3*rate+14*vis*rootD^4)),
      sq_nonneg ((3*rate-2*vis*rootD^4)*vis*rootD^4)]
  apply le_of_mul_le_mul_right _ (show 0 < 128*rootD^12 by positivity)
  nlinarith only [h, mul_le_mul_of_nonneg_left aux (show 0 ≤ 729*piVal^4 by positivity)]

theorem barrier (energy enst : ℝ → ℝ) (vis coeff time : ℝ)
    (ht : 0 ≤ time)
    (hE : ∀ point ∈ Icc 0 time, 0 < enst point)
    (hK : 0 ≤ energy time)
    (hcont : ContinuousOn (fun point => coeff / enst point - energy point) (Icc 0 time))
    (data : ∀ point ∈ Ioo 0 time, ∃ rate : ℝ,
      HasDerivAt energy (-2*vis*enst point) point ∧ HasDerivAt enst rate point ∧
      coeff*rate ≤ 2*vis*(enst point)^3)
    (small : energy 0 * enst 0 < coeff) :
    0 < coeff / enst 0 - energy 0 ∧
    enst time ≤ coeff / (coeff / enst 0 - energy 0) := by
  have start := hE 0 ⟨le_rfl, ht⟩
  have finish := hE time ⟨ht, le_rfl⟩
  have gap : 0 < coeff / enst 0 - energy 0 := sub_pos.mpr ((lt_div_iff₀ start).mpr small)
  have derivData : ∀ point ∈ interior (Icc (0:ℝ) time), ∃ slope : ℝ,
      HasDerivAt (fun arg => coeff / enst arg - energy arg) slope point ∧ 0 ≤ slope := by
    rw [interior_Icc]
    intro point inside
    obtain ⟨rate, kin, ens, bound⟩ := data point inside
    have pos := hE point (Ioo_subset_Icc_self inside)
    refine ⟨_, ((hasDerivAt_const point coeff).fun_div ens pos.ne').sub kin, ?_⟩
    apply sub_nonneg.mpr
    rw [le_div_iff₀ (by positivity)]
    nlinarith only [bound]
  have mono := monotoneOn_of_deriv_nonneg (convex_Icc (0:ℝ) time) hcont
    (fun point inside => (derivData point inside).choose_spec.1.differentiableAt.differentiableWithinAt)
    (fun point inside => by
      obtain ⟨slope, diff, sign⟩ := derivData point inside
      rw [diff.deriv]; exact sign)
  have step : coeff / enst 0 - energy 0 ≤ coeff / enst time - energy time :=
    mono ⟨le_rfl, ht⟩ ⟨ht, le_rfl⟩ ht
  exact ⟨gap, (le_div_iff₀ gap).mpr (by rw [mul_comm]; exact (le_div_iff₀ finish).mp (by linarith))⟩

theorem fromStrain (energy enst : ℝ → ℝ) (vis sob time : ℝ)
    (hv : 0 < vis) (ht : 0 ≤ time) (hs : sob^6 * (27*Real.pi^4) = 2)
    (hE : ∀ point ∈ Icc 0 time, 0 < enst point) (hK : 0 ≤ energy time)
    (hcont : ContinuousOn (fun point => 23328*Real.pi^4*vis^4 / enst point - energy point)
      (Icc 0 time))
    (data : ∀ point ∈ Ioo 0 time, ∃ rootD stretch sixth : ℝ,
      0 ≤ rootD ∧ HasDerivAt energy (-2*vis*enst point) point ∧
      HasDerivAt enst (stretch-2*vis*rootD^4) point ∧
      729*stretch^4 ≤ 64*(enst point)^3*sixth ∧ sixth ≤ sob^6*rootD^12)
    (small : energy 0 * enst 0 < 23328*Real.pi^4*vis^4) :
    enst time ≤ 23328*Real.pi^4*vis^4 / (23328*Real.pi^4*vis^4 / enst 0 - energy 0) := by
  refine (barrier energy enst vis _ time ht hE hK hcont ?_ small).2
  intro point inside
  obtain ⟨rootD, stretch, sixth, hd, kin, ens, bound, sobolev⟩ := data point inside
  have pos := hE point (Ioo_subset_Icc_self inside)
  refine ⟨_, kin, ens, ?_⟩
  have prod := production (enst point) rootD stretch sob Real.pi hs (by
    exact bound.trans (by
      convert mul_le_mul_of_nonneg_left sobolev (show 0 ≤ 64*(enst point)^3 by positivity) using 1
      ring))
  have opt := optimize vis rootD (stretch-2*vis*rootD^4) (enst point) Real.pi hv Real.pi_pos hd pos.le
    (by rw [sub_add_cancel]; exact prod)
  nlinarith only [mul_le_mul_of_nonneg_left opt hv.le]

theorem gain : (23328:ℝ) / 6912 = 27/8 ∧ (27:ℝ)/8 > (183/100:ℝ)^2 := by norm_num

#print axioms projection
#print axioms circle
#print axioms cubic
#print axioms production
#print axioms optimize
#print axioms barrier
#print axioms fromStrain
#print axioms gain
end Strain
