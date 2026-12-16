import Std
/- The conditional image-interval lemma. The integer variables here are
   the half-sizes after subtracting the specified corank contribution.
   Each edge imposes x(i) >= x(j) + r, so both sides of any observation
   are allowed. The optional end inequality can be switched off with E=0. -/
namespace Lift

abbrev Seq := Nat → Int
abbrev Edges := Nat → Nat → Int → Prop

structure Good (J : Nat) (E : Int) (H : Seq) (edges : Edges) (x : Seq) : Prop where
  start : x 0 = 0
  bounds : ∀ i, i ≤ J → 0 ≤ x i ∧ x i ≤ H i
  rise : ∀ i, i < J → x i ≤ x (i+1)
  concave : ∀ i, i+2 ≤ J → x i + x (i+2) ≤ 2*x (i+1)
  terminal : min E (x (J-1)+1) ≤ x J
  data : ∀ i j r, edges i j r → x j + r ≤ x i

def cut (x y : Seq) (m : Int) : Seq := fun i => min (x i) (y i+m)

theorem cutGood {J E H edges x y} (hx : Good J E H edges x)
    (hy : Good J E H edges y) (m : Int) (hm : 0 ≤ m) :
    Good J E H edges (cut x y m) := by
  constructor
  · have h := hx.start
    have k := hy.start
    unfold cut
    omega
  · intro i hi
    have h := hx.bounds i hi
    have k := hy.bounds i hi
    unfold cut
    omega
  · intro i hi
    have h := hx.rise i hi
    have k := hy.rise i hi
    unfold cut
    omega
  · intro i hi
    have h := hx.concave i hi
    have k := hy.concave i hi
    unfold cut
    omega
  · have h := hx.terminal
    have k := hy.terminal
    unfold cut
    omega
  · intro i j r hr
    have h := hx.data i j r hr
    have k := hy.data i j r hr
    unfold cut
    omega

/-- An interpolation formula for any two feasible integer vectors.
    No search or connectedness hypothesis is needed. -/
theorem fill {J E H edges x y} (hx : Good J E H edges x)
    (hy : Good J E H edges y) (a b : Nat) (t : Int)
    (lo : x b - x a ≤ t) (hi : t ≤ y b - y a) :
    ∃ z, Good J E H edges z ∧ z b - z a = t := by
  by_cases h : x b ≤ y a + t
  · refine ⟨_, cutGood hy hx (t + y a - x b) (by omega), ?_⟩
    unfold cut
    omega
  · refine ⟨_, cutGood hx hy (x b - y a - t) (by omega), ?_⟩
    unfold cut
    omega

theorem endRule (e u v : Int) (h : v ≤ e) :
    min e (u+1) ≤ v ↔ (v = e ∨ u < v) := by omega

theorem cutStep (x y : Seq) (i : Nat) (m : Int) :
    cut x y (m+1) i - cut x y m i = 0 ∨
    cut x y (m+1) i - cut x y m i = 1 := by
  unfold cut
  omega

theorem clip (b a e : Int) (h : 0 ≤ a) :
    min b e - min (b-a) e = min a (max 0 (e-(b-a))) := by omega

theorem transfer (x y a : Int) (k : x ≤ y) :
    max 0 (x-a) + max 0 (y-a) ≤ max 0 (x-1-a) + max 0 (y+1-a) ∧
    min a (x-1) + min a (y+1) ≤ min a x + min a y := by omega

theorem rounded (c i l u : Int) :
    (l ≤ c+2*i ∧ c+2*i ≤ u) ↔ (-((c-l)/2) ≤ i ∧ i ≤ (u-c)/2) := by omega

#print axioms cutGood
#print axioms fill
#print axioms endRule
#print axioms cutStep
#print axioms clip
#print axioms transfer
#print axioms rounded
end Lift
