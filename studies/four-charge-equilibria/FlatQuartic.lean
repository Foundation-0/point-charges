/- The quartic obstruction at every real unit singular direction of the
   four-source flat cubic. See MAXWELL.md for the geometric reduction. -/
open Lean.Grind Std

namespace FourCharges

variable {R : Type} [CommRing R]

/-- In the node equations, the inverse squared radius is 5z² - 2Sz - 2.
    The summand below contributes to eight times the quartic coefficient. -/
def quartic8 (s z : R) : R :=
  let d := 5 * z^2 - 2 * s * z - 2
  35 * z^4 - 30 * d * z^2 + 3 * d^2

def mean (f : R → R) : List (R × R) → R
  | [] => 0
  | (t, z) :: xs => t * f z + mean f xs

def residual (s z : R) := 5 * z^2 - 5 - 3 * s * z

private theorem expansion (s : R) (xs : List (R × R)) :
    5 * mean (quartic8 s) xs + 8 * mean (fun z => (residual s z)^2) xs =
      (132 * s^2 - 400) * mean (fun z => z^2) xs +
      360 * s * mean id xs + 260 * mean (fun _ => 1) xs -
      48 * s * mean (fun z => 5 * z^3) xs := by
  induction xs with
  | nil => simp only [mean]; grind only
  | cons a xs ih =>
    obtain ⟨t, z⟩ := a
    simp only [mean, id_eq]
    unfold quartic8 residual at *
    grind only

variable [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

private theorem positiveAverage (s : R) (xs : List (R × R))
    (hp : ∀ a ∈ xs, 0 ≤ a.1) :
    0 ≤ mean (fun z => (residual s z)^2) xs := by
  induction xs with
  | nil => exact Std.le_refl _
  | cons a xs ih =>
    obtain ⟨t,z⟩ := a
    have ht : 0 ≤ t := hp (t,z) (by simp)
    have h := OrderedRing.mul_nonneg ht (OrderedRing.sq_nonneg (a := residual s z))
    have hh := ih (fun a ha => hp a (by simp [ha]))
    simp only [mean]
    grind only

/-- The weighted node equations force a strictly negative quartic. -/
theorem flatNodeQuartic (s : R) (xs : List (R × R))
    (hp : ∀ a ∈ xs, 0 ≤ a.1)
    (h0 : mean (fun _ => 1) xs = 1)
    (h1 : mean id xs = 0)
    (h2 : mean (fun z => z^2) xs = 1)
    (h3 : mean (fun z => 5 * z^3) xs = 3 * s) :
    5 * mean (quartic8 s) xs ≤ -140 - 12 * s^2 ∧ mean (quartic8 s) xs < 0 := by
  have eq := expansion s xs
  rw [h0, h1, h2, h3] at eq
  have h := positiveAverage s xs hp
  have hs := OrderedRing.sq_nonneg (a := s)
  grind only

end FourCharges

#print axioms FourCharges.flatNodeQuartic
