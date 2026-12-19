import ResearchProofs.Projects.YMKante19.Spec

/-! Locating a crossing with a uniform position error and a norm error. -/
noncomputable section
namespace YMKante19

theorem bound : Target := by
  intro d r e u A B L H _hd hr hscale _he he' _hu hA hB herr hbound
  have left := (abs_le.mp (herr 0 ⟨le_rfl, hr.le⟩)).1
  have right := (abs_le.mp (herr r ⟨hr.le, le_rfl⟩)).2
  simp only [zero_pow (by decide : (2 : ℕ) ≠ 0), mul_zero, zero_div, sub_zero] at left
  have hmid : (0 : ℝ) ∈ Set.Ioo ((B - A) r) ((B - A) 0) := by
    change B r - A r < 0 ∧ 0 < B 0 - A 0
    constructor <;> linarith
  obtain ⟨z, hz, hzero⟩ := intermediate_value_Ioo' hr.le (hB.sub hA) hmid
  change B z - A z = 0 at hzero
  have heq : A z = B z := (sub_eq_zero.mp hzero).symm
  have hclosed := Set.Ioo_subset_Icc_self hz
  obtain ⟨hp, hq⟩ := abs_le.mp (herr z hclosed)
  obtain ⟨hlo, hord, hhi⟩ := hbound z hclosed
  rw [heq, min_self] at hlo
  rw [heq, max_self] at hhi
  refine ⟨z, hz, heq, abs_le.mpr ⟨?_, ?_⟩, sub_nonneg.mpr hord, ?_⟩ <;> linarith

end YMKante19
