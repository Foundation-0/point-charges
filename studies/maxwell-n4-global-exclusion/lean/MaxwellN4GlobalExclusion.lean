prelude
import Init.Data.Nat.Basic
import Init.Data.List.Notation

/-!
After clearing positive denominators a signed quantity is the difference
`p - n`. The two natural numbers need no cancellation. For instance, a
zero dot product has equal positive and negative parts, which may both
be non-zero. Comparisons below always use a common scale.

These are the arithmetic implications used by the certificates. Geometric
separation, the triangle inequality, differentiability, the spectral theorem
and the fixed point theorem are analytic inputs to their use.
-/

namespace MaxwellN4

structure Diff where
  p : Nat
  n : Nat

def Pos (x : Diff) := x.n < x.p
def Neg (x : Diff) := x.p < x.n
def Zero (x : Diff) := x.p = x.n
def plus (a b : Diff) : Diff := ⟨a.p + b.p, a.n + b.n⟩
def flip (a : Diff) : Diff := ⟨a.n, a.p⟩
def scale (k : Nat) (a : Diff) : Diff := ⟨k * a.p, k * a.n⟩
def times (a b : Diff) : Diff :=
  ⟨a.p * b.p + a.n * b.n, a.p * b.n + a.n * b.p⟩

private theorem posAdd {a b : Diff} (ha : Pos a) (hb : Pos b) : Pos (plus a b) :=
  Nat.add_lt_add ha hb

private theorem negAdd {a b : Diff} (ha : Neg a) (hb : Neg b) : Neg (plus a b) :=
  Nat.add_lt_add ha hb

private theorem posScale {a : Diff} {k : Nat} (hk : 0 < k) (ha : Pos a) :
    Pos (scale k a) := Nat.mul_lt_mul_of_pos_left ha hk

private theorem pp {a b : Diff} (ha : Pos a) (hb : Pos b) : Pos (times a b) := by
  let ⟨k, hk⟩ := Nat.le.dest hb
  have e : b.n + (k + 1) = b.p := by
    rw [Nat.add_succ, ← Nat.succ_add]
    exact hk
  change a.p * b.n + a.n * b.p < a.p * b.p + a.n * b.n
  rw [← e, Nat.mul_add a.n b.n, Nat.mul_add a.p b.n, ← Nat.add_assoc, Nat.add_right_comm _ (a.p * (k + 1))]
  exact Nat.add_lt_add_left (Nat.mul_lt_mul_of_pos_right ha (Nat.zero_lt_succ _)) _

private theorem pn {a b : Diff} (ha : Pos a) (hb : Neg b) : Neg (times a b) :=
  pp ha (show Pos (flip b) from hb)

private theorem np {a b : Diff} (ha : Neg a) (hb : Pos b) : Neg (times a b) := by
  change a.p * b.p + a.n * b.n < a.p * b.n + a.n * b.p
  rw [Nat.add_comm, Nat.add_comm (a.p * b.n)]
  exact pp (show Pos (flip a) from ha) hb

private theorem nn {a b : Diff} (ha : Neg a) (hb : Neg b) : Pos (times a b) :=
  np ha (show Pos (flip b) from hb)

private theorem shuffle (a b c d : Nat) : a + b + (c + d) = a + c + (b + d) := by
  rw [← Nat.add_assoc, Nat.add_right_comm a b, Nat.add_assoc]

private theorem distribute (a b c : Diff) :
    times a (plus b c) = plus (times a b) (times a c) := by
  unfold times plus
  dsimp only
  rw [Nat.mul_add, Nat.mul_add, Nat.mul_add, Nat.mul_add, shuffle, shuffle (a.p * b.n)]

private theorem reorder (x y z : Nat) : x * (y * z) = y * (x * z) := by
  induction z with
  | zero => rfl
  | succ z ih =>
    rw [Nat.mul_succ y, Nat.mul_succ x z, Nat.mul_add, Nat.mul_add, ih, Nat.mul_comm x y]

private theorem linear (a b : Diff) (k : Nat) :
    times a (scale k b) = scale k (times a b) := by
  unfold times scale
  dsimp only
  rw [reorder a.p k, reorder a.n k, reorder a.p k, reorder a.n k,
    ← Nat.mul_add, ← Nat.mul_add]

structure Vec where
  x : Diff
  y : Diff
  z : Diff

def add (a b : Vec) : Vec := ⟨plus a.x b.x, plus a.y b.y, plus a.z b.z⟩
def smul (k : Nat) (a : Vec) : Vec := ⟨scale k a.x, scale k a.y, scale k a.z⟩
def dot (u v : Vec) := plus (plus (times u.x v.x) (times u.y v.y)) (times u.z v.z)
def Vanishes (v : Vec) := Zero v.x ∧ Zero v.y ∧ Zero v.z

private theorem addLinear (u a b : Vec) : dot u (add a b) = plus (dot u a) (dot u b) := by
  unfold dot add
  dsimp only
  rw [distribute, distribute, distribute]
  unfold plus
  dsimp only
  rw [shuffle (times u.x a.x).p, shuffle (times u.x a.x).n,
    shuffle ((times u.x a.x).p + (times u.y a.y).p),
    shuffle ((times u.x a.x).n + (times u.y a.y).n)]

private theorem scaleLinear (u a : Vec) (k : Nat) : dot u (smul k a) = scale k (dot u a) := by
  unfold dot smul
  dsimp only
  rw [linear, linear, linear]
  unfold plus scale
  dsimp only
  rw [← Nat.mul_add, ← Nat.mul_add, ← Nat.mul_add, ← Nat.mul_add]

private theorem dotZero {v : Vec} (h : Vanishes v) (u : Vec) : Zero (dot u v) := by
  unfold Zero dot plus times
  dsimp only
  rw [show v.x.p = v.x.n from h.1, show v.y.p = v.y.n from h.2.1, show v.z.p = v.z.n from h.2.2]

/-- One term, with displacement d = x - a and inverse cube w. -/
structure Source where
  q : Nat
  w : Nat
  d : Vec
  charge : 0 < q
  weight : 0 < w

def force (a : Source) := smul (a.q * a.w) a.d
def field (a b c d : Source) := add (add (force a) (force b)) (add (force c) (force d))

private theorem termPos {u : Vec} {a : Source} (ha : Pos (dot u a.d)) :
    Pos (dot u (force a)) := by
  unfold force
  rw [scaleLinear]
  exact posScale (Nat.mul_pos a.charge a.weight) ha

/-- Any strictly separating normal certifies a non-zero field. -/
theorem separatingPlane (u : Vec) (a b c d : Source)
    (ha : Pos (dot u a.d)) (hb : Pos (dot u b.d))
    (hc : Pos (dot u c.d)) (hd : Pos (dot u d.d)) :
    Pos (dot u (field a b c d)) ∧ ¬ Vanishes (field a b c d) := by
  have h : Pos (dot u (field a b c d)) := by
    unfold field
    rw [addLinear, addLinear, addLinear]
    exact posAdd (posAdd (termPos ha) (termPos hb)) (posAdd (termPos hc) (termPos hd))
  exact ⟨h, fun hz => Nat.ne_of_gt h (dotZero hz u)⟩

/-- In the planar case every vertical displacement equals z. -/
theorem offPlane (z : Diff) (a b c d : Source) (hz : ¬ Zero z)
    (ha : a.d.z = z) (hb : b.d.z = z) (hc : c.d.z = z) (hd : d.d.z = z) :
    Pos (times z (field a b c d).z) := by
  have sq : Pos (times z z) :=
    (Nat.lt_or_gt_of_ne hz).elim (fun h => nn h h) (fun h => pp h h)
  unfold field add force smul
  dsimp only
  rw [ha, hb, hc, hd, distribute, distribute, distribute, linear, linear, linear, linear]
  exact posAdd (posAdd (posScale (Nat.mul_pos a.charge a.weight) sq)
    (posScale (Nat.mul_pos b.charge b.weight) sq))
    (posAdd (posScale (Nat.mul_pos c.charge c.weight) sq)
    (posScale (Nat.mul_pos d.charge d.weight) sq))

/-- Enclose the reciprocal of a positive denominator at scale D.
For a component test the denominator represents r³. For a magnitude
comparison it represents r². Bounds may be rounded outwards. -/
structure Reciprocal (D : Nat) where
  lo : Nat
  den : Nat
  hi : Nat
  low : Nat
  w : Nat
  high : Nat
  positive : 0 < lo
  left : lo ≤ den
  right : den ≤ hi
  down : hi * low ≤ D
  actual : den * w = D
  up : D ≤ lo * high

theorem reciprocalBounds {D : Nat} (r : Reciprocal D) : r.low ≤ r.w ∧ r.w ≤ r.high := by
  have lower : r.den * r.low ≤ r.den * r.w :=
    Nat.le_trans (Nat.mul_le_mul_right _ r.right)
      (Nat.le_trans r.down (Nat.le_of_eq r.actual.symm))
  have upper : r.den * r.w ≤ r.den * r.high :=
    Nat.le_trans (Nat.le_of_eq r.actual)
      (Nat.le_trans r.up (Nat.mul_le_mul_right _ r.left))
  have pos := Nat.lt_of_lt_of_le r.positive r.left
  exact ⟨Nat.le_of_mul_le_mul_left lower pos, Nat.le_of_mul_le_mul_left upper pos⟩

/-- For a putative zero the triangle inequality would give exactly
the weak inequality ruled out here. The centre uses hi = R² and the
other three sources use lo = (lower bound on separation - R)². -/
theorem chargeShield {D : Nat} (a b c d : Reciprocal D) (qa qb qc qd : Nat)
    (strict : qb * b.high + qc * c.high + qd * d.high < qa * a.low) :
    ¬ (qa * a.w ≤ qb * b.w + qc * c.w + qd * d.w) := by
  have h := Nat.add_le_add
    (Nat.add_le_add (Nat.mul_le_mul_left qb (reciprocalBounds b).2)
      (Nat.mul_le_mul_left qc (reciprocalBounds c).2))
    (Nat.mul_le_mul_left qd (reciprocalBounds d).2)
  exact Nat.not_le_of_lt (Nat.lt_of_le_of_lt h
    (Nat.lt_of_lt_of_le strict (Nat.mul_le_mul_left qa (reciprocalBounds a).1)))

/-- Separate lower and upper projection bounds allow the dot product to
change sign inside a box. Only the final sum must have a strict sign. -/
structure Projection (D : Nat) (u : Vec) where
  source : Source
  cube : Reciprocal D
  same : source.w = cube.w
  pMin : Nat
  nMax : Nat
  floor : pMin ≤ (dot u source.d).p
  ceiling : (dot u source.d).n ≤ nMax

def lower {D : Nat} {u : Vec} (b : Projection D u) : Diff :=
  ⟨b.source.q * b.cube.low * b.pMin, b.source.q * b.cube.high * b.nMax⟩

def Encloses (l x : Diff) := l.p ≤ x.p ∧ x.n ≤ l.n

private theorem projected {D : Nat} {u : Vec} (b : Projection D u) :
    Encloses (lower b) (dot u (force b.source)) := by
  unfold force
  rw [scaleLinear, b.same]
  exact ⟨Nat.mul_le_mul (Nat.mul_le_mul_left _ (reciprocalBounds b.cube).1) b.floor,
    Nat.mul_le_mul (Nat.mul_le_mul_left _ (reciprocalBounds b.cube).2) b.ceiling⟩

private theorem combine {l m x y : Diff} (a : Encloses l x) (b : Encloses m y) :
    Encloses (plus l m) (plus x y) :=
  ⟨Nat.add_le_add a.1 b.1, Nat.add_le_add a.2 b.2⟩

theorem intervalExclusion {D : Nat} {u : Vec} (a b c d : Projection D u)
    (strict : Pos (plus (plus (lower a) (lower b)) (plus (lower c) (lower d)))) :
    Pos (dot u (field a.source b.source c.source d.source)) ∧
    ¬ Vanishes (field a.source b.source c.source d.source) := by
  have h := combine (combine (projected a) (projected b)) (combine (projected c) (projected d))
  have pos : Pos (dot u (field a.source b.source c.source d.source)) := by
    unfold field
    rw [addLinear, addLinear, addLinear]
    exact Nat.lt_of_le_of_lt h.2 (Nat.lt_of_lt_of_le strict h.1)
  exact ⟨pos, fun hz => Nat.ne_of_gt pos (dotZero hz u)⟩

/-- A strict Krawczyk row bound rules out two fixed points at positive
distance, once the mean-value estimate has been supplied. -/
theorem contractionUnique (dist c D : Nat) (h : c < D) (bound : D * dist ≤ c * dist) :
    dist = 0 := by
  exact Nat.eq_zero_of_le_zero (Nat.le_of_not_gt
    (fun pos => Nat.not_le_of_lt (Nat.mul_lt_mul_of_pos_right h pos) bound))

/-- Diagonal entries of DE = Hessian of -V. Here x, y, z stand for
the three squared displacements and w for q / r⁵. -/
def diagonal (w s x : Nat) := scale w ⟨s, 3 * x⟩
def trace (a b c : Diff) := plus (plus a b) c

theorem harmonic (w x y z : Nat) :
    let s := x + y + z
    Zero (trace (diagonal w s x) (diagonal w s y) (diagonal w s z)) := by
  have triple (s : Nat) : 3 * s = s + s + s := by
    rw [Nat.mul_comm, Nat.mul_succ, Nat.mul_succ, Nat.mul_succ, Nat.mul_zero, Nat.zero_add]
  unfold Zero trace diagonal plus scale
  dsimp only
  rw [← Nat.mul_add, ← Nat.mul_add, ← Nat.mul_add, ← Nat.mul_add,
    ← Nat.mul_add, ← Nat.mul_add, triple]

theorem harmonicSum {a b c d : Diff} (ha : Zero a) (hb : Zero b) (hc : Zero c) (hd : Zero d) :
    Zero (plus (plus a b) (plus c d)) := by
  unfold Zero plus
  dsimp only
  rw [show a.p = a.n from ha, show b.p = b.n from hb,
    show c.p = c.n from hc, show d.p = d.n from hd]

def negativeCount (x : Diff) : Nat := if x.p < x.n then 1 else 0
def index (a b c : Diff) := negativeCount a + negativeCount b + negativeCount c
def product (a b c : Diff) := times (times a b) c

private theorem one {x : Diff} (h : Neg x) : negativeCount x = 1 := ite_eq_left h
private theorem none {x : Diff} (h : Pos x) : negativeCount x = 0 := ite_eq_right (Nat.lt_asymm h)

/-- Sign classification in an eigenbasis. With non-zero eigenvalues
the two definite cases contradict the vanishing trace. -/
theorem morse (a b c : Diff) (ha : ¬ Zero a) (hb : ¬ Zero b) (hc : ¬ Zero c)
    (ht : Zero (trace a b c)) :
    (index a b c = 1 ∧ Neg (product a b c)) ∨ (index a b c = 2 ∧ Pos (product a b c)) := by
  unfold index
  cases Nat.lt_or_gt_of_ne ha with
  | inl x =>
    rw [one x]
    cases Nat.lt_or_gt_of_ne hb with
    | inl y =>
      rw [one y]
      cases Nat.lt_or_gt_of_ne hc with
      | inl z => exact False.elim (Nat.ne_of_lt (negAdd (negAdd x y) z) ht)
      | inr z => exact .inr ⟨by rw [none z], pp (nn x y) z⟩
    | inr y =>
      rw [none y]
      cases Nat.lt_or_gt_of_ne hc with
      | inl z => exact .inr ⟨by rw [one z], nn (np x y) z⟩
      | inr z => exact .inl ⟨by rw [none z], np (np x y) z⟩
  | inr x =>
    rw [none x]
    cases Nat.lt_or_gt_of_ne hb with
    | inl y =>
      rw [one y]
      cases Nat.lt_or_gt_of_ne hc with
      | inl z => exact .inr ⟨by rw [one z], nn (pn x y) z⟩
      | inr z => exact .inl ⟨by rw [none z], np (pn x y) z⟩
    | inr y =>
      rw [none y]
      cases Nat.lt_or_gt_of_ne hc with
      | inl z => exact .inl ⟨by rw [one z], pn (pp x y) z⟩
      | inr z => exact False.elim (Nat.ne_of_gt (posAdd (posAdd x y) z) ht)

def degree : Nat → Diff
  | 0 => ⟨1, 0⟩
  | i + 1 => flip (degree i)

def balance : List Nat → Diff
  | [] => ⟨0, 0⟩
  | i :: tail => plus (degree i) (balance tail)

/-- The input indices of DE in centre order. The last equality says
sum (-1)^i + four source indices of +1 = degree one at infinity. -/
theorem indexBalance :
    let h := balance [1, 1, 2, 2, 1, 1, 1, 1, 2, 1, 2]
    h.p = 4 ∧ h.n = 7 ∧ h.p + 4 = h.n + 1 := by decide

/- Use units of 2⁻⁵⁴ in the first binary64 binade above one. The spacing
is 2⁻⁵². No tie rule is needed strictly below the midpoint. -/
def unit := 2 ^ 54
def nextOne := unit + 2 ^ (54 - 52)
def probe := unit + 1

/-- For the four sites with x coordinates 1, 0, -1, 0, the probe lies
strictly between 1 and the rounding midpoint. Rounding x to 1 therefore
destroys strict separation. The exact field points right. -/
theorem binary64Trap (a b c d : Source)
    (ha : a.d.x = ⟨probe, unit⟩) (hb : b.d.x = ⟨probe, 0⟩)
    (hc : c.d.x = ⟨probe + unit, 0⟩) (hd : d.d.x = ⟨probe, 0⟩) :
    unit < probe ∧ probe + probe < unit + nextOne ∧
    Pos (field a b c d).x ∧ ¬ Vanishes (field a b c d) := by
  have left : unit < probe := by decide
  have below : probe + probe < unit + nextOne := by decide
  have pos : Pos (field a b c d).x := by
    unfold field add force smul
    dsimp only
    rw [ha, hb, hc, hd]
    exact posAdd (posAdd (posScale (Nat.mul_pos a.charge a.weight) left)
      (posScale (Nat.mul_pos b.charge b.weight) (show 0 < probe by decide)))
      (posAdd (posScale (Nat.mul_pos c.charge c.weight) (show 0 < probe + unit by decide))
      (posScale (Nat.mul_pos d.charge d.weight) (show 0 < probe by decide)))
  exact ⟨left, below, pos, fun h => Nat.ne_of_gt pos h.1⟩

set_option exponentiation.threshold 1075 in
/-- The fourth site and its rightward displacement by 10⁻¹⁵⁵ have the
same nearest binary64 abscissa k/2⁵⁴ in [1/4, 1/2). The exact radial
contribution of this charge alone already exceeds 2¹⁰²⁴. Even the cube of twice
this displacement falls below half the least positive subnormal. -/
theorem chargeTrap :
    let D := 10 ^ 155
    let x := 40862 * 10 ^ 150
    let k := 7361043518944528
    2 ^ 52 ≤ k ∧ k < 2 ^ 53 ∧
    k * D < x * 2 ^ 54 ∧ (x + 1) * 2 ^ 55 < (2 * k + 1) * D ∧
    26274 * (D * D) > 100000 * 2 ^ 1024 ∧
    8 * 2 ^ 1075 < D * D * D := by decide

/-- State |x| ≤ k without normalising the signed representation. -/
def Bound (x : Diff) (k : Nat) := x.p ≤ x.n + k ∧ x.n ≤ x.p + k

private theorem cancel {k a b : Nat} (h : k + a ≤ k + b) : a ≤ b :=
  Nat.le_of_not_gt (fun g => Nat.not_le_of_lt (Nat.add_lt_add_left g k) h)

private theorem limitSum {x y : Diff} {a b : Nat} (hx : Bound x a) (hy : Bound y b) :
    Bound (plus x y) (a + b) := by
  unfold Bound plus
  dsimp only
  rw [shuffle x.n y.n, shuffle x.p y.p]
  exact ⟨Nat.add_le_add hx.1 hy.1, Nat.add_le_add hx.2 hy.2⟩

private theorem limitScale {x : Diff} {a h k : Nat} (hx : Bound x a) (hk : k ≤ h) :
    Bound (scale k x) (h * a) := by
  have p := Nat.mul_le_mul_left k hx.1
  have n := Nat.mul_le_mul_left k hx.2
  rw [Nat.mul_add] at p n
  have upper := Nat.mul_le_mul_right a hk
  exact ⟨Nat.le_trans p (Nat.add_le_add_left upper _), Nat.le_trans n (Nat.add_le_add_left upper _)⟩

private theorem limitProductRight {x y : Diff} {a h : Nat} (hx : Bound x a)
    (hy : Bound y h) (nonneg : y.n ≤ y.p) : Bound (times x y) (h * a) := by
  let ⟨k, hk⟩ := Nat.le.dest nonneg
  have le : k ≤ h := cancel (Nat.le_trans (Nat.le_of_eq hk) hy.1)
  have bound := limitScale hx le
  let t := x.p * y.n + x.n * y.n
  have split : times x y = plus ⟨t, t⟩ (scale k x) := by
    unfold times plus scale t
    dsimp only
    rw [← hk, Nat.mul_add, Nat.mul_add, Nat.add_right_comm _ (x.p * k),
      ← Nat.add_assoc, Nat.mul_comm x.p k, Nat.mul_comm x.n k]
  rw [split]
  unfold Bound plus
  dsimp only
  rw [Nat.add_assoc t (scale k x).n, Nat.add_assoc t (scale k x).p]
  exact ⟨Nat.add_le_add_left bound.1 t, Nat.add_le_add_left bound.2 t⟩

private theorem limitProduct {x y : Diff} {a h : Nat} (hx : Bound x a) (hy : Bound y h) :
    Bound (times x y) (h * a) := by
  cases Nat.le_total y.n y.p with
  | inl le => exact limitProductRight hx hy le
  | inr ge =>
    have b := limitProductRight hx (show Bound (flip y) h from ⟨hy.2, hy.1⟩) ge
    exact ⟨b.2, b.1⟩

/-- An oriented centre value strictly exceeds the total error, so
the sum cannot vanish even if the error has the opposite sign. -/
private theorem strictSign {c r : Diff} {m : Nat} (err : Bound r m)
    (sep : c.n + m < c.p) : Pos (plus c r) := by
  have h := Nat.add_le_add_left err.2 c.n
  rw [Nat.add_comm r.p m, ← Nat.add_assoc] at h
  exact Nat.lt_of_le_of_lt h (Nat.add_lt_add_right sep r.p)

def Same (x y : Diff) := x.p + y.n = x.n + y.p

/-- A row d may be a signed axis or a row of an adjugate. In common
units c represents d·E at the centre, b represents d·J, and r includes
all residual errors. The Taylor identity is a hypothesis. -/
theorem taylorExclusion (d fieldAtPoint b delta : Vec) (c r : Diff) (h u v w e : Nat)
    (dx : Bound delta.x h) (dy : Bound delta.y h) (dz : Bound delta.z h)
    (bx : Bound b.x u) (by' : Bound b.y v) (bz : Bound b.z w) (error : Bound r e)
    (identity : Same (dot d fieldAtPoint) (plus c (plus (dot b delta) r)))
    (strict : c.n + (h * (u + v + w) + e) < c.p ∨
      c.p + (h * (u + v + w) + e) < c.n) :
    ¬ Zero (dot d fieldAtPoint) ∧ ¬ Vanishes fieldAtPoint := by
  suffices nz : ¬ Zero (dot d fieldAtPoint) from ⟨nz, fun hz => nz (dotZero hz d)⟩
  have bound := limitSum (limitSum (limitSum (limitProduct bx dx) (limitProduct by' dy))
    (limitProduct bz dz)) error
  rw [← Nat.mul_add, ← Nat.mul_add] at bound
  intro zero
  unfold Same at identity
  rw [show (dot d fieldAtPoint).p = (dot d fieldAtPoint).n from zero] at identity
  cases strict with
  | inl g => exact Nat.ne_of_lt (Nat.add_lt_add_left (strictSign bound g) _) identity
  | inr g =>
    have rev : Bound (flip (plus (dot b delta) r)) (h * (u + v + w) + e) := ⟨bound.2, bound.1⟩
    have neg := strictSign (c := flip c) rev g
    exact Nat.ne_of_gt (Nat.add_lt_add_left neg _) identity

private theorem addTimes (a b c : Nat) : (a + b) * c = a * c + b * c := by
  rw [Nat.mul_comm, Nat.mul_add, Nat.mul_comm c a, Nat.mul_comm c b]

/-- The squared norm factor for the second directional derivative of
x/|x|³ is 9 - 18t + 45t², t the squared direction cosine. Clear the
denominator with t = u/d. The upper bound gives the constant 6. -/
theorem curvature (u d : Nat) (h : u ≤ d) :
    9 * (d * d) + 45 * (u * u) ≤ 36 * (d * d) + 18 * (u * d) := by
  rw [show 45 = 27 + 18 from rfl, addTimes, show 36 = 9 + 27 from rfl, addTimes, ← Nat.add_assoc]
  exact Nat.add_le_add (Nat.add_le_add_left (Nat.mul_le_mul_left 27 (Nat.mul_le_mul h h)) _)
    (Nat.mul_le_mul_left 18 (Nat.mul_le_mul_left u h))

private theorem assoc (a b c : Nat) : a * b * c = a * (b * c) := by
  induction c with
  | zero => rfl
  | succ c ih => rw [Nat.mul_succ, Nat.mul_succ b c, Nat.mul_add, ih]

def square (x : Nat) := x * x

private theorem squareMul (a b : Nat) : square (a * b) = square a * square b := by
  unfold square
  rw [assoc a b, reorder b a, assoc a a]

private theorem squareLt {a b : Nat} (h : a < b) : square a < square b :=
  Nat.lt_of_le_of_lt (Nat.mul_le_mul_right a (Nat.le_of_lt h))
    (Nat.mul_lt_mul_of_pos_left h (Nat.zero_lt_of_lt h))

/-- With r = floor(sqrt(s)), B = floor(N / (s²(r+1))) and k = floor(B/r),
the inverse fifth power N / (s² sqrt(s)) lies in [B, B+k+2).
The squared inequalities certify the bracket even for irrational roots. -/
theorem inverseFifthBounds (s r N B k : Nat)
    (rootLo : square r ≤ s) (rootHi : s < square (r + 1))
    (floorLo : square s * B * (r + 1) ≤ N)
    (floorHi : N < square s * (B + 1) * (r + 1))
    (round : B < (k + 1) * r) :
    square (square s * B) * s ≤ square N ∧
    square N < square (square s * (B + (k + 2))) * s := by
  have lower : square (square s * B * (r + 1)) ≤ square N := Nat.mul_le_mul floorLo floorLo
  rw [squareMul] at lower
  have right : (B + 1) * (r + 1) ≤ (B + (k + 2)) * r := by
    have eq : B + (k + 2) = B + 1 + (k + 1) := by
      rw [Nat.add_assoc B 1, Nat.add_comm 1]
    rw [Nat.mul_succ, eq, addTimes (B + 1)]
    exact Nat.add_le_add_left round _
  rw [assoc] at floorHi
  have upper := Nat.lt_of_lt_of_le floorHi (Nat.mul_le_mul_left (square s) right)
  rw [← assoc] at upper
  have hi := squareLt upper
  rw [squareMul] at hi
  exact ⟨Nat.le_trans (Nat.mul_le_mul_left _ (Nat.le_of_lt rootHi)) lower,
    Nat.lt_of_lt_of_le hi (Nat.mul_le_mul_left _ rootLo)⟩

/- Translate the root cube to the non-negative octant and clear all
denominators. Here (x,y,z) is the lower corner and s the side length.
The closed children overlap on their common faces. -/
def Inside (x s a : Nat) := x ≤ a ∧ a ≤ x + s
def Child (x h i : Nat) := i = x ∨ i = x + h

private theorem splitAxis {x h a : Nat} (ha : Inside x (h + h) a) :
    Exists (fun i => Child x h i ∧ Inside i h a) := by
  cases Nat.le_total a (x + h) with
  | inl le => exact ⟨x, .inl rfl, ha.1, le⟩
  | inr ge =>
    have upper : a ≤ x + h + h := by
      rw [Nat.add_assoc]
      exact ha.2
    exact ⟨x + h, .inr rfl, ge, upper⟩

/-- The predicate can permit certified root neighbourhoods and exclude
zeros elsewhere. A branch requires all eight choices of lower corner. -/
inductive Cover (safe : Nat → Nat → Nat → Prop) : Nat → Nat → Nat → Nat → Prop where
  | leaf {x y z s}
      (proof : ∀ a b c, Inside x s a → Inside y s b → Inside z s c → safe a b c) :
      Cover safe x y z s
  | branch {x y z h}
      (children : ∀ i j k, Child x h i → Child y h j → Child z h k → Cover safe i j k h) :
      Cover safe x y z (h + h)

theorem octreeCover {safe : Nat → Nat → Nat → Prop} {x y z s : Nat}
    (cert : Cover safe x y z s) :
    ∀ a b c, Inside x s a → Inside y s b → Inside z s c → safe a b c := by
  induction cert with
  | leaf proof => exact proof
  | branch _ ih =>
    intro a b c ha hb hc
    let ⟨i, ci, pi⟩ := splitAxis ha
    let ⟨j, cj, pj⟩ := splitAxis hb
    let ⟨k, ck, pk⟩ := splitAxis hc
    exact ih i j k ci cj ck a b c pi pj pk

#print axioms separatingPlane
#print axioms offPlane
#print axioms reciprocalBounds
#print axioms chargeShield
#print axioms intervalExclusion
#print axioms contractionUnique
#print axioms harmonic
#print axioms harmonicSum
#print axioms morse
#print axioms indexBalance
#print axioms binary64Trap
#print axioms chargeTrap
#print axioms taylorExclusion
#print axioms curvature
#print axioms inverseFifthBounds
#print axioms octreeCover

end MaxwellN4
