import Std

/-! Algebra behind two-prime replacements. The ring may have zero divisors.
    In Z/p^j (p odd), `perturb` says that twice a unit plus an element
    of (e,f) is a unit. We apply it only when e and f are in pR. -/
namespace OneDegree
open Lean.Grind
variable {R : Type} [CommRing R]

theorem sameRoot (x y z : R) (h : x^2 = y^2)
    (inv : (x+y)*z = 1) : x = y := by
  calc
    x = x - (x^2-y^2)*z := by rw [h]; grind
    _ = x - (x-y)*((x+y)*z) := by grind
    _ = y := by rw [inv]; grind

def RadicalPair (e f : R) : Prop :=
  ∀ x y : R, ∃ z : R, (1+e*x+f*y)*z = 1

theorem perturbUnit (d e f : R) (half : 2*d = 1) (rad : RadicalPair e f)
    (a b x y : R) (ab : a*b = 1) :
    ∃ z : R, (2*a+e*x+f*y)*z = 1 := by
  obtain ⟨z, hz⟩ := rad (x*b*d) (y*b*d)
  refine ⟨b*d*z, ?_⟩
  calc
    _ = ((2*d)*(a*b)+e*(x*b*d)+f*(y*b*d))*z := by grind
    _ = 1 := by rw [half, ab]; grind

theorem recover (t u e f d : R)
    (rad : RadicalPair e f)
    (half : 2*d = 1)
    (ht : ∃ t' : R, t*t' = 1)
    (hv : ∃ v' : R, (1-t-e)*v' = 1)
    (hA : t^2 = u^2) (hF : (1-t-e)^2 = (1-u-f)^2) :
    t = u ∧ e = f := by
  have perturb := perturbUnit d e f half rad
  obtain ⟨ti, hit⟩ := ht
  obtain ⟨vi, hiv⟩ := hv
  have diff : 2*(u-t) = e*(2-2*t-e)+f*(2*u+f-2) := by grind
  have shift : t+u = 2*t+e*((2-2*t-e)*d)+f*((2*u+f-2)*d) := by
    calc
      t+u = 2*t+(2*d)*(u-t) := by rw [half]; grind
      _ = 2*t+2*(u-t)*d := by grind
      _ = _ := by rw [diff]; grind
  obtain ⟨z, hz⟩ := perturb t ti ((2-2*t-e)*d) ((2*u+f-2)*d) hit
  rw [← shift] at hz
  have eq := sameRoot t u z hA hz
  subst u
  obtain ⟨w, hw⟩ := perturb (1-t-e) vi 1 (-1) hiv
  have add : ((1-t-e)+(1-t-f))*w = 1 := by grind
  have h := sameRoot (1-t-e) (1-t-f) w hF add
  exact ⟨rfl, by grind⟩

theorem quotient (c r h b b' w z : R)
    (entry : r = c*b) (factor : c*b' = c*h)
    (i : b'*w=1) (k : h*z=1) : r*w=r*z := by
  calc
    r*w = r*w*(h*z) := by rw [k]; grind
    _ = c*h*(b*w*z) := by rw [entry]; grind
    _ = r*z*(b'*w) := by rw [← factor,entry]; grind
    _ = r*z := by rw [i]; grind

#print axioms recover
#print axioms quotient
end OneDegree
