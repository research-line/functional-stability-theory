import Std

/-! Local algebra and record compression for the Selmer prime walk.
    The finite arithmetic inputs and the estimates are not formalized. -/
namespace WalkStep
open Lean.Grind

section Block
variable {R : Type} [CommRing R]

-- J with J₁₂ = 1.  No inverse of d or h is used.
theorem solveBlock (d h a b t z : R) (hz : t*h = d*z) :
    ∃ x y : R, d*y = -(t*(h*a)) ∧ -(d*x) = -(t*(h*b)) ∧
                  h*a*x + h*b*y = 0 := by
  refine ⟨z*b, -(z*a), ?_, ?_, ?_⟩
  · calc
      _ = -((d*z)*a) := by grind
      _ = _ := by rw [← hz]; grind
  · calc
      _ = -((d*z)*b) := by grind
      _ = _ := by rw [← hz]; grind
  · grind
end Block

section Fibres
variable {V W R : Type} [IntModule V] [IntModule W] [CommRing R]

def Allowed (M : V → W) (u : V → R) :=
  {t : R // ∀ x : V, M x = 0 → t * u x = 0}

def Neutral (M : V → W) (u : V → R) :=
  {x : V // M x = 0 ∧ u x = 0}

def Border (M : V → W) (u : V → R) (c : R → W) :=
  {b : R × V // M b.2 = -(c b.1) ∧ u b.2 = 0}

-- A bijection of sets.  Arbitrary choices of sections suffice.
theorem split (M : V → W) (u : V → R) (c : R → W)
    (ma : ∀ x y, M (x+y) = M x + M y)
    (ms : ∀ x y, M (x-y) = M x - M y)
    (ua : ∀ x y, u (x+y) = u x + u y)
    (us : ∀ x y, u (x-y) = u x - u y)
    (necessary : ∀ t x, M x = -(c t) → ∀ y, M y = 0 → t * u y = 0)
    (sectionAt : Allowed M u → V)
    (sol : ∀ t, M (sectionAt t) = -(c t.val) ∧ u (sectionAt t) = 0) :
    ∃ f : Allowed M u × Neutral M u → Border M u c,
    ∃ g : Border M u c → Allowed M u × Neutral M u,
       (∀ a, g (f a) = a) ∧ (∀ b, f (g b) = b) := by
  let f : Allowed M u × Neutral M u → Border M u c :=
    fun a => ⟨(a.1.val, sectionAt a.1 + a.2.val), by
      change M (sectionAt a.1 + a.2.val) = -(c a.1.val) ∧ u (sectionAt a.1 + a.2.val) = 0
      rw [ma, ua, (sol a.1).1, (sol a.1).2, a.2.property.1, a.2.property.2]
      grind⟩
  let init : Border M u c → Allowed M u :=
    fun b => ⟨b.val.1, necessary _ _ b.property.1⟩
  let g : Border M u c → Allowed M u × Neutral M u :=
    fun b => (init b, ⟨b.val.2 - sectionAt (init b), by
      rw [ms, us, b.property.1, b.property.2, (sol (init b)).1, (sol (init b)).2]
      change -(c b.val.1) - -(c b.val.1) = 0 ∧ (0:R) - 0 = 0
      grind⟩)
  refine ⟨f, g, ?_, ?_⟩
  · intro a
    apply Prod.ext
    · rfl
    · apply Subtype.ext
      change sectionAt a.1 + a.2.val - sectionAt a.1 = a.2.val
      grind
  · intro b
    apply Subtype.ext
    apply Prod.ext
    · rfl
    · change sectionAt (init b) + (b.val.2 - sectionAt (init b)) = b.val.2
      grind
end Fibres

-- Input pairs (length, valuation) in decreasing order of length.
abbrev Letters := List (Nat × Nat)

def ordered : Letters → Prop
  | [] => True
  | x :: xs => (∀ y ∈ xs, y.1 ≤ x.1) ∧ ordered xs

def profile (a : Nat) : Letters → Nat
  | [] => 0
  | x :: xs => max (min a x.1 - x.2) (profile a xs)

def minima (b : Nat) : Letters → Letters
  | [] => []
  | x :: xs => (x.1, min b x.2) :: minima (min b x.2) xs

theorem running (a : Nat) (xs : Letters) (h : ordered xs)
    (b old : Nat) (prior : ∀ y ∈ xs, min a y.1 - b ≤ old) :
    max old (profile a (minima b xs)) = max old (profile a xs) := by
  induction xs generalizing b old with
  | nil => rfl
  | cons x xs ih =>
    rw [ordered] at h
    have hh := prior x (by simp)
    have rest : ∀ y ∈ xs, min a y.1 - min b x.2 ≤ max old (min a x.1 - x.2) := by
      intro y hy
      have hy1 := h.1 y hy
      have hy2 := prior y (by simp [hy])
      omega
    have r := ih h.2 (min b x.2) (max old (min a x.1 - x.2)) rest
    rw [minima, profile, profile]
    simp only
    omega

theorem compressed (a : Nat) (xs : Letters) (h : ordered xs) :
    profile a (minima a xs) = profile a xs := by
  have r := running a xs h a 0 (by intro y hy; omega)
  omega

#print axioms solveBlock
#print axioms split
#print axioms compressed
end WalkStep
