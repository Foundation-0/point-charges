import Init

/-!
A common upper half-plane chart sends a chosen side to the vertical geodesic.
For k axis points the positive determinant numerator uses the elementary
symmetric functions of the negative endpoint magnitudes. The first nontrivial
case below has upper endpoints b+d and b and lower magnitudes i and j.
All scalar variables may be cleared of denominators by common rescaling.
-/
namespace HypAtiyahSutcliffe

def numerator (a b i j : Nat) := a*b + (a*(i+j) + i*j)
def denominator (a b i j : Nat) := (a+i)*(b+j)

private theorem dist (a b c : Nat) : (a+b)*c = a*c+b*c := by
  rw [Nat.mul_comm, Nat.mul_add, Nat.mul_comm c a, Nat.mul_comm c b]

theorem gap (b d i j : Nat) :
    numerator (b+d) b i j = denominator (b+d) b i j + i*d := by
  unfold numerator denominator
  rw [dist (b+d) i, Nat.mul_add (b+d) b, Nat.mul_add i b, Nat.mul_add (b+d) i,
      Nat.mul_comm (b+d) i, Nat.mul_add i b d]
  rw [Nat.add_assoc, Nat.add_assoc, Nat.add_assoc, Nat.add_assoc]
  rw [Nat.add_left_comm (i*b) (i*d), Nat.add_left_comm (i*d),
      Nat.add_left_comm (i*b), Nat.add_comm (i*d)]
  rw [Nat.add_left_comm (i*b) ((b+d)*j), Nat.add_assoc ((b+d)*j)]

theorem threePointC3 (b d i j : Nat) :
    denominator (b+d) b i j ≤ numerator (b+d) b i j := by
  rw [gap]
  exact Nat.le_add_right _ _

theorem strictGap (b d i j : Nat) (hi : 0<i) (hd : 0<d) :
    denominator (b+d) b i j < numerator (b+d) b i j := by
  rw [gap]
  exact Nat.lt_add_of_pos_right (Nat.mul_pos hi hd)

theorem axisEquality (b i j : Nat) :
    numerator b b i j = denominator b b i j := gap b 0 i j

/-- The common denominator after deleting each of four vertices contains
each edge twice. Keep the six edge magnitudes symbolic. -/
private theorem ma (a b c : Nat) : (a*b)*c = a*(b*c) := by
  induction c with
  | zero => rfl
  | succ c ih => rw [Nat.mul_succ, ih, Nat.mul_succ b, Nat.mul_add]

private theorem swap (x y z : Nat) : x*(y*z) = y*(x*z) := by
  rw [← ma, Nat.mul_comm x y, ma]

private theorem pair (a b c d : Nat) : a*b*(c*d) = a*c*(b*d) := by
  rw [ma, swap b, ← ma]

theorem edgeCancellation (a b c d e f : Nat) :
    ((a*b)*c)*((a*d)*e)*(((b*d)*f)*((c*e)*f)) =
    ((a*b)*c*((d*e)*f))*((a*b)*c*((d*e)*f)) := by
  -- Faces abc, ade, bdf, cef in edge order 12,13,23,14,24,34.
  let X := b*c*(d*e)
  rw [ma a b c, ma a d e, pair a (b*c) a (d*e), pair (b*d) f, pair b d c e]
  change a*a*X*(X*(f*f)) = (a*(b*c)*(d*e*f))*(a*(b*c)*(d*e*f))
  rw [ma (a*a) X, ← ma X X, ← ma (a*a) (X*X), pair a a X X, pair (a*X) (a*X) f f]
  have h : a*X*f = a*(b*c)*(d*e*f) := by
    unfold X
    rw [← ma a (b*c), ma (a*(b*c))]
  rw [h]

theorem coefficientStep (a b c d : Nat) (h : a ≤ b) (g : c ≤ d) :
    a*c ≤ b*d := Nat.le_trans (Nat.mul_le_mul_right _ h) (Nat.mul_le_mul_left _ g)

/-- Homogenized transfer for a negative coefficient, x = a / d in [0,2].
The two sides are magnitudes. Multiplication by the omitted minus sign
reverses the inequality. -/
theorem transfer (c a d k : Nat) (h : a ≤ 2*d) :
    c*a^(k+1) ≤ (2*c)*a^k*d := by
  rw [Nat.pow_succ, ← ma, ma 2 c, Nat.mul_comm 2 (c*a^k), ma (c*a^k)]
  exact Nat.mul_le_mul_left _ h

/-- A nonnegative linear combination of nonnegative monomial gaps.
The extra term tracks any common subpolynomial. -/
inductive Dominates : Nat → Nat → Prop
  | same (x : Nat) : Dominates x x
  | term {a b c d v : Nat} (rest : Dominates a b) (coef : c ≤ d) :
      Dominates (a+c*v) (b+d*v)

theorem evalPositive {a b : Nat} (cert : Dominates a b) : a ≤ b := by
  induction cert with
  | same => exact Nat.le_refl _
  | term _ h ih => exact Nat.add_le_add ih (Nat.mul_le_mul_right _ h)

/-- The only difficult branch of the quadratic sign test has h0 = -k.
After clearing denominators it says that s^2*X*Y + s*k*Y
exceeds s*k*X + k^2, with s = h1. -/
theorem quadraticBranch (s k X Y : Nat)
    (h : s*k*X + k*k < s*s*(X*Y) + s*k*Y) : k < s*Y := by
  have eq₁ : s*k*X + k*k = k*(s*X+k) := by
    rw [Nat.mul_add, ← ma k s, Nat.mul_comm k s]
  have eq₂ : s*s*(X*Y) + s*k*Y = s*Y*(s*X+k) := by
    rw [Nat.mul_add, Nat.mul_comm X Y, pair s s Y X, ma s k, Nat.mul_comm k Y, ← ma s Y k]
  rw [eq₁, eq₂] at h
  exact Nat.lt_of_not_le (fun bad => Nat.not_le_of_lt h (Nat.mul_le_mul_right _ bad))

#print axioms gap
#print axioms threePointC3
#print axioms strictGap
#print axioms axisEquality
#print axioms edgeCancellation
#print axioms coefficientStep
#print axioms transfer
#print axioms evalPositive
#print axioms quadraticBranch
end HypAtiyahSutcliffe
