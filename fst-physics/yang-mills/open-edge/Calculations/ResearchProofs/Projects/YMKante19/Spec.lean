import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Algebra.Order.Field
import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Tactic.Linarith

/-! A quantitative crossing comparison for two labelled spectral sectors. -/
noncomputable section
namespace YMKante19

def Target : Prop :=
  ∀ (d r e u : ℝ) (A B L H : ℝ → ℝ),
    0 < d → 0 < r → d*r^2 = 49 → 0 ≤ e → e ≤ 1/3 → 0 ≤ u →
    ContinuousOn A (Set.Icc 0 r) → ContinuousOn B (Set.Icc 0 r) →
    (∀ z ∈ Set.Icc (0 : ℝ) r, |B z - A z - (3/2 - d*z^2/21)| ≤ e) →
    (∀ z ∈ Set.Icc (0 : ℝ) r,
      min (A z) (B z) - u ≤ L z ∧ L z ≤ H z ∧ H z ≤ max (A z) (B z) + u) →
    ∃ z ∈ Set.Ioo (0 : ℝ) r,
      A z = B z ∧ |d*z^2 - 63/2| ≤ 21*e ∧ 0 ≤ H z - L z ∧ H z - L z ≤ 2*u

end YMKante19
