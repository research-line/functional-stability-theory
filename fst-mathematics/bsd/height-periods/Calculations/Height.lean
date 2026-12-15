import Std
open Lean.Grind
namespace Height
variable {K : Type} [CommRing K]

def det2 (a b c d : K) := a*d - b*c

theorem update (a b c d t x y : K) :
    det2 (a+t*x*x) (b+t*x*y) (c+t*x*y) (d+t*y*y)
    = det2 a b c d + t * (a*y*y+d*x*x-(b+c)*x*y) := by
  unfold det2
  grind

theorem border (a b c d w u v q r : K) :
    det2 (w*a - q*u) (w*b - q*v) (w*c - r*u) (w*d - r*v)
    = w*(a*det2 d r v w - b*det2 c r u w + q*det2 c d u v) := by
  unfold det2
  grind


/-- The measured commutator is symmetric in the two matrix indices. -/
theorem commutator (a b c d u v x y : K) :
    det2 a b x y - det2 u v c d = det2 c d u v - det2 x y a b := by
  unfold det2
  grind

/-- Symmetry for two translated coordinates forces the common slope
and compatible intercepts. -/
theorem intercepts (q r u v m : K)
    (h : ∀ x y : K, (q + m*x)*(v + y) = (r + m*y)*(u + x)) :
    q = m*u ∧ r = m*v := by
  have p := h 0 0
  have s := h 1 0
  have t := h 0 1
  grind

/-- A fixed power of Omega or of the Tate period can be distributed
among d minors exactly under the stated CM inequalities. -/
theorem feasible (a b d : Int) (hd : 0 ≤ d) :
    (0 ≤ a ∧ d ≤ a + b) ↔
    ∃ k l m n : Int, 0 ≤ k ∧ 0 ≤ l ∧ 0 ≤ m ∧ 0 ≤ n ∧
        k ≤ d ∧ a = (d-k) + l + n ∧ b = k + m - n := by
  constructor
  · intro h
    by_cases h0 : b < 0
    · exact ⟨0, a+b-d, 0, -b, by omega⟩
    · by_cases h1 : b < d
      · exact ⟨b, a+b-d, 0, 0, by omega⟩
      · exact ⟨d, a, b-d, 0, by omega⟩
  · rintro ⟨k,l,m,n,h⟩
    omega

/-- The larger of the two lower bounds equals the constructive cost. -/
theorem dimension (a b j : Int) :
    max (a+b+j) (a+j) = a + max b 0 + j := by omega

#print axioms update
#print axioms border
#print axioms commutator
#print axioms intercepts
#print axioms feasible
#print axioms dimension
end Height
