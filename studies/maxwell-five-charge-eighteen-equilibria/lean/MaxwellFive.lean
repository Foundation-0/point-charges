import Init

namespace MaxwellFive
-- In (x,y/√3,z), twice the 120 degree rotation has rows
-- (-1,-3,0), (1,-1,0), (0,0,2). Verify its metric and site action.
def turns (x y u v : Int) := decide (-x-3*y = 2*u ∧ x-y = 2*v)
theorem triangle :
    turns 2 0 (-1) 1 = true ∧ turns (-1) 1 (-1) (-1) = true ∧
    turns (-1) (-1) 2 0 = true ∧ turns 0 0 0 0 = true ∧
    (1+3 : Int) = 4 ∧ (9+3 : Int) = 4*3 ∧ (6-6 : Int) = 0 := by decide +kernel

set_option maxHeartbeats 8000000
set_option maxRecDepth 8000

-- Coordinates in units of 1/D. Inverse powers rounded out at scale W.
def D : Int := 10000000000
def H : Int := 5000000
def W : Int := 100000000000000000000

structure I where
  l : Int
  r : Int

def pt (x : Int) : I := ⟨x,x⟩
def plus (x y : I) : I := ⟨x.l+y.l,x.r+y.r⟩
def scale (a : Int) (x : I) : I :=
  if a < 0 then ⟨a*x.r,a*x.l⟩ else ⟨a*x.l,a*x.r⟩
def mul (x y : I) : I :=
  let a := scale x.l y
  let b := scale x.r y
  ⟨min a.l b.l, max a.r b.r⟩
def mag (x : I) : Int := max (-x.l) x.r
def sq (a h : Int) : I :=
  let t := Int.ofNat a.natAbs
  let l := max 0 (t-h)
  ⟨l*l,(t+h)*(t+h)⟩

structure Witness where
  a : Int
  u : Int
  z : Int
  idx : Int
  p : Int
  q : Int
  t : Int
  center : (Int × Int) × (Int × Int) × (Int × Int) × (Int × Int)
  whole : (Int × Int) × (Int × Int) × (Int × Int) × (Int × Int)

structure Jet where
  ok : Bool
  f : I
  g : I
  xx : I
  xz : I
  zz : I
  yy : I

def invPow (b : Int × Int) (n : Nat) : I :=
  let num := W * D^n
  ⟨num / b.2^n, num / b.1^n + 1⟩

-- Field at scale W D, derivatives at W D². w is the squared y offset.
def term (x z w m h : Int) (b : Int × Int) : Jet :=
  let xx := sq x h
  let zz := sq z h
  let s := plus (plus xx zz) (pt w)
  let ok := decide (0 < b.1 ∧ b.1*b.1 ≤ s.l ∧ s.r ≤ b.2*b.2 ∧ b.1 ≤ b.2)
  let r := scale m (invPow b 3)
  let v := scale (-3*m) (invPow b 5)
  let diag := fun u => plus (scale (D*D) r) (mul u v)
  ⟨ok, scale x r, scale z r, diag xx,
    mul (mul ⟨x-h,x+h⟩ ⟨z-h,z+h⟩) v, diag zz, diag (pt w)⟩

def join (a b : Jet) : Jet :=
  ⟨a.ok && b.ok, plus a.f b.f, plus a.g b.g, plus a.xx b.xx,
    plus a.xz b.xz, plus a.zz b.zz, plus a.yy b.yy⟩

def field (s : Witness) (h : Int) (bs : (Int × Int) × (Int × Int) × (Int × Int) × (Int × Int)) : Jet :=
  join (join (term (s.u-D) s.z 0 1 h bs.1) (term (s.u+D/2) s.z (3*D*D/4) 2 h bs.2.1))
       (join (term s.u (s.z-s.a) 0 1 h bs.2.2.1) (term s.u (s.z+s.a) 0 1 h bs.2.2.2))

def row (p q : Int) (x y : I) := plus (scale p x) (scale q y)
def faces (f diag cross : I) : Bool :=
  decide (mag f * D*D + H * mag cross < H * diag.l)

def valid (s : Witness) : Bool :=
  let c := field s 0 s.center
  let j := field s H s.whole
  let det := plus (mul j.xx j.zz) (scale (-1) (mul j.xz j.xz))
  c.ok && j.ok && decide (s.p*s.t ≠ s.q*s.q) &&
    faces (row s.p s.q c.f c.g) (row s.p s.q j.xx j.xz) (row s.p s.q j.xz j.zz) &&
    faces (row s.q s.t c.f c.g) (row s.q s.t j.xz j.zz) (row s.q s.t j.xx j.xz) &&
    decide ((s.idx = 1 ∨ s.idx = -1) ∧ 0 < (scale s.idx (mul det j.yy)).l)

def main0 : Witness := ⟨11200000000, 0, 0, 1, -1307850001, 0, 654195829,
  ((10000000000, 10000000001), (10000000000, 10000000001), (11200000000, 11200000001), (11200000000, 11200000001)),
  ((9995000000, 10005001250), (9997500937, 10002502187), (11195000000, 11205001116), (11195000000, 11205001116))⟩
theorem main0_faces : valid main0 = true := by decide +kernel

def main1 : Witness := ⟨11200000000, 0, 1300466465, -1, 653948518, 0, -326893214,
  ((10084206117, 10084206118), (10084206117, 10084206118), (9899533535, 9899533536), (12500466465, 12500466466)),
  ((10078603988, 10089810092), (10081084185, 10087332041), (9894533535, 9904534798), (12495466465, 12505467465))⟩
theorem main1_faces : valid main1 = true := by decide +kernel

def main2 : Witness := ⟨11200000000, -137005370, 0, -1, 1319225662, 0, 643620325,
  ((10137005370, 10137005371), (9932206037, 9932206038), (11200837936, 11200837937), (11200837936, 11200837937)),
  ((10132005370, 10142006603), (9929758900, 9934656347), (11195778240, 11205899809), (11195778240, 11205899809))⟩
theorem main2_faces : valid main2 = true := by decide +kernel

def main3 : Witness := ⟨11200000000, 324870001, 1361730001, 1, -756952172, -282978849, -403948141,
  ((9770488682, 9770488683), (10257121873, 10257121874), (9843632311, 9843632312), (12565930173, 12565930174)),
  ((9764841549, 9776137668), (10253864301, 10260383284), (9838471206, 9848795789), (12560803522, 12571058712))⟩
theorem main3_faces : valid main3 = true := by decide +kernel

def main4 : Witness := ⟨11200000000, 1828477019, 2727484739, -1, 114929308, 138924254, 93731962,
  ((8614694471, 8614694472), (11360777763, 11360777764), (8667574231, 8667574232), (14046998233, 14046998234)),
  ((8608369227, 8621020874), (11356573505, 11364984867), (8661632821, 8673517337), (14041390591, 14052607196))⟩
theorem main4_faces : valid main4 = true := by decide +kernel

def mainSet := [main0, main1, main2, main3, main4]
def control0 : Witness := ⟨20000000000, 0, 0, 1, -79998536, 0, 40000017,
  ((10000000000, 10000000001), (10000000000, 10000000001), (20000000000, 20000000001), (20000000000, 20000000001)),
  ((9995000000, 10005001250), (9997500937, 10002502187), (19995000000, 20005000625), (19995000000, 20005000625))⟩
theorem control0_faces : valid control0 = true := by decide +kernel

def control1 : Witness := ⟨20000000000, 0, 10608681498, -1, 65484528, 0, -32741900,
  ((14578893069, 14578893070), (14578893069, 14578893070), (9391318502, 9391318503), (30608681498, 30608681499)),
  ((14571825085, 14585961057), (14573540623, 14584246979), (9386318502, 9396319833), (30603681498, 30613681907))⟩
theorem control1_faces : valid control1 = true := by decide +kernel

def control2 : Witness := ⟨20000000000, -2352349796, 0, -1, 85027180, 0, 36446368,
  ((12352349796, 12352349797), (9055940128, 9055940129), (20137863579, 20137863580), (20137863579, 20137863580)),
  ((12347349796, 12357350808), (9054479559, 9057404601), (20132314225, 20143413888), (20132314225, 20143413888))⟩
theorem control2_faces : valid control2 = true := by decide +kernel

def controlSet := [control0, control1, control2]

-- In units 1/D, use (2x, 2y/√3, 2z). Enlarge each rotated square
-- to a closed cube of half-width 2H for the separation tests.
structure Point where
  x : Int
  y : Int
  z : Int

def orbit (s : Witness) : List Point :=
  let layer := fun z =>
    let v : Point := ⟨2*s.u,0,2*z⟩
    if s.u = 0 then [v] else [v, ⟨-s.u,s.u,2*z⟩, ⟨-s.u,-s.u,2*z⟩]
  if s.z = 0 then layer 0 else layer s.z ++ layer (-s.z)

def gap (x y h : Int) : Int := (sq (x-y) h).l
def apart (h : Int) (p q : Point) : Bool :=
  decide (0 < gap p.x q.x h + 3 * gap p.y q.y h + gap p.z q.z h)

def disjoint : List Point → Bool
  | [] => true
  | p::ps => ps.all (apart (4*H) p) && disjoint ps

def clearSites (a : Int) (ps : List Point) : Bool :=
  let sites : List Point := [⟨2*D,0,0⟩, ⟨-D,D,0⟩, ⟨-D,-D,0⟩, ⟨0,0,2*a⟩, ⟨0,0,-2*a⟩]
  ps.all fun p => sites.all (apart (2*H) p)

def degree (ss : List Witness) : Int :=
  ss.foldl (fun n s => n + s.idx * (orbit s).length) 0

theorem eighteen_disjoint :
    (mainSet.map (fun s => (orbit s).length) == [1,2,3,6,6]) = true ∧
    disjoint (mainSet.flatMap orbit) = true ∧
    mainSet.all (fun s => decide (s.a = 28*D/25)) = true ∧
    clearSites (28*D/25) (mainSet.flatMap orbit) = true := by decide +kernel

theorem six_disjoint :
    (controlSet.map (fun s => (orbit s).length) == [1,2,3]) = true ∧
    disjoint (controlSet.flatMap orbit) = true ∧
    controlSet.all (fun s => decide (s.a = 2*D)) = true ∧
    clearSites (2*D) (controlSet.flatMap orbit) = true := by decide +kernel

theorem poincare_hopf :
    degree mainSet = 1 - 5 ∧ degree controlSet = 1 - 5 := by decide +kernel

theorem maxwell_gap :
    (mainSet.flatMap orbit).length = 18 ∧ (controlSet.flatMap orbit).length = 6 ∧
    18 > (5-1)^2 ∧ (5-1)^2 = 16 ∧ 6 < 16 ∧ 18-6 = 12 := by decide +kernel

-- H(Phi) numerator 3 x_i x_j - delta_ij r². The two entries
-- of a difference are kept separate, avoiding truncated subtraction.
def hNum (product r2 : Nat) (diagonal : Bool) : Nat × Nat :=
  (3*product, if diagonal then r2 else 0)

def traceParts (x y z : Nat) : Nat × Nat :=
  let r := x+y+z
  let a := hNum x r true
  let b := hNum y r true
  let c := hNum z r true
  (a.1+b.1+c.1, a.2+b.2+c.2)

-- Inputs are squared magnitudes, with any common denominator cleared.
theorem earnshaw (x y z : Nat) :
    (traceParts x y z).1 = (traceParts x y z).2 := by
  change 3*x+3*y+3*z = (x+y+z)+(x+y+z)+(x+y+z)
  rw [← Nat.mul_add, ← Nat.mul_add, Nat.mul_comm 3]
  rw [Nat.mul_succ, Nat.mul_succ, Nat.mul_one]

-- A balanced sum with all three entries weakly decreasing is constant.
theorem rigid {a b c d e f : Nat} (h : a+b+c = d+e+f)
    (x : a ≤ d) (y : b ≤ e) (z : c ≤ f) : a = d ∧ b = e ∧ c = f := by
  refine ⟨Nat.le_antisymm x (Nat.le_of_not_gt ?_),
    Nat.le_antisymm y (Nat.le_of_not_gt ?_), Nat.le_antisymm z (Nat.le_of_not_gt ?_)⟩
  · intro t
    exact Nat.ne_of_lt (Nat.add_lt_add_of_lt_of_le (Nat.add_lt_add_of_lt_of_le t y) z) h
  · intro t
    exact Nat.ne_of_lt (Nat.add_lt_add_of_lt_of_le (Nat.add_lt_add_of_le_of_lt x t) z) h
  · intro t
    exact Nat.ne_of_lt (Nat.add_lt_add_of_le_of_lt (Nat.add_le_add x y) t) h

-- a-d,b-e,c-f are diagonal entries. If they vanish, the forms
-- on e_i ± e_j are ± twice the ij entry.
def up (a b c d e f : Nat) := d < a ∨ e < b ∨ f < c
theorem rises {a b c d e f : Nat} (h : a+b+c = d+e+f)
    (nz : ¬ (a = d ∧ b = e ∧ c = f)) : up a b c d e f := by
  by_cases x : a ≤ d
  · by_cases y : b ≤ e
    · by_cases z : c ≤ f
      · exact False.elim (nz (rigid h x y z))
      · exact Or.inr (Or.inr (Nat.lt_of_not_le z))
    · exact Or.inr (Or.inl (Nat.lt_of_not_le y))
  · exact Or.inl (Nat.lt_of_not_le x)

-- Off-diagonal data are twice (xy,xz,yz), also in difference form.
-- With zero diagonal, swapping the two triples switches + to - directions.
def curvature (a b c d e f i j k l m n : Nat) :=
  up a b c d e f ∨ ((a = d ∧ b = e ∧ c = f) ∧
    (up i j k l m n ∨ up l m n i j k))

theorem saddle {a b c d e f i j k l m n : Nat}
    (traceZero : a+b+c = d+e+f)
    (nonzero : ¬ ((a = d ∧ b = e ∧ c = f) ∧ (i = l ∧ j = m ∧ k = n))) :
    curvature a b c d e f i j k l m n ∧ curvature d e f a b c l m n i j k := by
  by_cases h : a = d ∧ b = e ∧ c = f
  · have mixed : up i j k l m n ∨ up l m n i j k := by
      by_cases x : i ≤ l ∧ j ≤ m ∧ k ≤ n
      · by_cases y : l ≤ i ∧ m ≤ j ∧ n ≤ k
        · exact False.elim (nonzero ⟨h, Nat.le_antisymm x.1 y.1,
            Nat.le_antisymm x.2.1 y.2.1, Nat.le_antisymm x.2.2 y.2.2⟩)
        · exact Or.inr (strict y)
      · exact Or.inl (strict x)
    exact ⟨Or.inr ⟨h,mixed⟩, Or.inr ⟨⟨h.1.symm,h.2.1.symm,h.2.2.symm⟩,mixed.symm⟩⟩
  · exact ⟨Or.inl (rises traceZero h), Or.inl (rises traceZero.symm
      (fun t => h ⟨t.1.symm,t.2.1.symm,t.2.2.symm⟩))⟩
where
  strict {a b c d e f : Nat} (h : ¬ (a ≤ d ∧ b ≤ e ∧ c ≤ f)) : up a b c d e f := by
    by_cases x : a ≤ d
    · by_cases y : b ≤ e
      · exact Or.inr (Or.inr (Nat.lt_of_not_le (fun z => h ⟨x,y,z⟩)))
      · exact Or.inr (Or.inl (Nat.lt_of_not_le y))
    · exact Or.inl (Nat.lt_of_not_le x)

-- E = -grad Phi. Site contributions to 4 J, grouped by radius.
-- Input to equator is four times each squared component.
def equator (x y z : Int) := (4-3*x)+(4-3*y)+(4-3*z)
def poles (parallel : Int) := 2*(4-12*parallel)

theorem origin_coefficients :
    equator 4 1 1 = -6 ∧ equator 0 3 3 = -6 ∧ equator 0 0 0 = 12 ∧
    poles 0 = 8 ∧ poles 1 = -16 ∧
    (2-1-1 : Int) = 0 ∧ (1-1 : Int) = 0 ∧ ((-1)*1+(-1)*(-1) : Int) = 0 :=
  by decide +kernel

-- a³ = A/B > 0. Numerators over 4A.
def uu (A B : Int) := equator 4 1 1 * A + poles 0 * B
def zz (A B : Int) := equator 0 0 0 * A + poles 1 * B

theorem origin_formula (A B : Int) :
    uu A B = -6*A + 8*B ∧ zz A B = 12*A + (-16)*B := ⟨rfl,rfl⟩

theorem origin_main :
    (28:Int)^3 = 21952 ∧ (25:Int)^3 = 15625 ∧ (3:Int)*21952 > 4*15625 ∧
    uu 21952 15625 * 10976 = -839*(4*21952) ∧
    zz 21952 15625 * 5488 = 839*(4*21952) ∧
    2*uu 21952 15625 + zz 21952 15625 = 0 ∧
    uu 21952 15625 < 0 ∧ 0 < zz 21952 15625 := by decide +kernel

theorem origin_control :
    uu 8 1 = -40 ∧ zz 8 1 = 80 ∧ 2*uu 8 1 + zz 8 1 = 0 ∧
    uu 8 1 < 0 ∧ 0 < zz 8 1 := by decide +kernel

theorem threshold : uu 4 3 = 0 ∧ zz 4 3 = 0 := by decide +kernel
-- Compare the two terms of each cleared numerator on either side.
theorem double_lt {x y : Nat} (h : x < y) : 2*x < 2*y :=
  Nat.mul_lt_mul_of_pos_left h (by decide)

theorem twice (k x : Nat) : 2*(k*x) = (k+k)*x := by
  rw [Nat.mul_comm 2, Nat.mul_succ, Nat.mul_one, Nat.mul_comm (k+k),
      Nat.mul_add, Nat.mul_comm x k]

theorem threshold_sign (A B : Nat) :
    (3*A < 4*B → 6*A < 8*B ∧ 12*A < 16*B) ∧
    (4*B < 3*A → 8*B < 6*A ∧ 16*B < 12*A) := by
  constructor
  · intro h
    have t := double_lt h
    rw [twice, twice] at t
    have u := double_lt t
    rw [twice, twice] at u
    exact ⟨t,u⟩
  · intro h
    have t := double_lt h
    rw [twice, twice] at t
    have u := double_lt t
    rw [twice, twice] at u
    exact ⟨t,u⟩


end MaxwellFive
#print axioms MaxwellFive.main0_faces
#print axioms MaxwellFive.main1_faces
#print axioms MaxwellFive.main2_faces
#print axioms MaxwellFive.main3_faces
#print axioms MaxwellFive.main4_faces
#print axioms MaxwellFive.control0_faces
#print axioms MaxwellFive.control1_faces
#print axioms MaxwellFive.control2_faces
#print axioms MaxwellFive.eighteen_disjoint
#print axioms MaxwellFive.six_disjoint
#print axioms MaxwellFive.poincare_hopf
#print axioms MaxwellFive.maxwell_gap
#print axioms MaxwellFive.earnshaw
#print axioms MaxwellFive.rigid
#print axioms MaxwellFive.rises
#print axioms MaxwellFive.saddle
#print axioms MaxwellFive.origin_coefficients
#print axioms MaxwellFive.origin_formula
#print axioms MaxwellFive.origin_main
#print axioms MaxwellFive.origin_control
#print axioms MaxwellFive.threshold
#print axioms MaxwellFive.double_lt
#print axioms MaxwellFive.twice
#print axioms MaxwellFive.threshold_sign
#print axioms MaxwellFive.triangle
#print axioms MaxwellFive.saddle.strict
