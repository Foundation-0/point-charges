import CoreInit

open CoreInit
namespace AtiyahSutcliffeH3
def defect (a b c : Int) :=
  (a+b-c)*(a+c-b)*(b+c-a)

def gap (a b c : Int) :=
  (a-b)*(a-b)*(a+b-c) + c*(a-c)*(b-c)

def base (a b c : Int) := 8*a*b*c
def numerator (a b c : Int) := base a b c + defect a b c

theorem addSwap (a b c : Int) : a+(b+c) = b+(a+c) := by
  rw [← zadd_assoc,zadd_comm a b,zadd_assoc]

theorem mulSwap (a b c : Int) : a*(b*c) = b*(a*c) := by
  rw [← zmul_assoc,zmul_comm a b,zmul_assoc]

theorem diffSq (c x : Int) : (c+x)*(c-x) = c*c-x*x := by
  rw [zadd_mul,zmul_sub,zmul_sub,zmul_comm x c,zsub_eq_add_neg,zsub_eq_add_neg,
    zadd_assoc,← zadd_assoc (-(c*x)),zneg_add_self,zzero_add]
  rfl

theorem schur (a b c : Int) : a*b*c - defect a b c = gap a b c := by
  have e : (a+c-b)*(b+c-a) = c*c-(a-b)*(a-b) := by
    rw [← diffSq,zsub_eq_add_neg c,zneg_sub]
    rw [zadd_comm a c,zadd_comm b c]
    exact CoreInit.congrArg2 (· * ·) (zadd_assoc _ _ _) (zadd_assoc _ _ _)
  have f : a*b*c - (a+b-c)*(c*c) = c*(a-c)*(b-c) := by
    (conv => lhs; simp only [zsub_eq_add_neg,zmul_add,zmul_neg,zneg_add,zneg_neg,
      zmul_comm,mulSwap,zadd_assoc,zadd_comm,addSwap]) <;>
      (conv => rhs; simp only [zsub_eq_add_neg,zmul_add,zmul_neg,zneg_add,zneg_neg,
      zmul_comm,mulSwap,zadd_assoc,zadd_comm,addSwap]) <;> rfl
  unfold defect gap
  rw [zmul_assoc (a+b-c),e,zmul_sub,zsub_eq_add_neg,zsub_eq_add_neg,zneg_add,zneg_neg,
    ← zadd_assoc,← zsub_eq_add_neg,f,zadd_comm,zmul_comm (a+b-c)]

theorem upper_gap (a b c : Int) : 9*a*b*c - numerator a b c = gap a b c := by
  rw [← schur]
  unfold numerator base
  rw [show (9:Int) = 8+1 by rfl,zadd_mul,zone_mul,zadd_mul,zadd_mul]
  change _ + _ + -(_ + _) = _
  rw [zneg_add,zadd_assoc,← zadd_assoc (a*b*c),zadd_comm (a*b*c),← zadd_assoc, ← zadd_assoc, zadd_neg_self, zzero_add]
  rfl

theorem factors {a b c : Int} (hc : 0 < c) (hb : c ≤ b) (ha : b ≤ a) :
    0 < a+b-c ∧ 0 < a+c-b := by
  have pa := zlt_of_lt_of_le hc (zle_trans hb ha)
  constructor
  · rw [show a+b-c = a+(b-c) from zadd_assoc _ _ _]
    exact zpos_add_nonneg pa (znonneg_diff_of_le hb)
  · rw [zadd_comm a c, show c+a-b = c+(a-b) from zadd_assoc _ _ _]
    exact zpos_add_nonneg hc (znonneg_diff_of_le ha)

theorem bounds {a b c : Int} (hc : 0 < c) (hb : c ≤ b) (ha : b ≤ a) (ht : a ≤ b+c) :
    8*a*b*c ≤ numerator a b c ∧ numerator a b c ≤ 9*a*b*c := by
  obtain ⟨p,q⟩ := factors hc hb ha
  constructor
  · have h := zle_add_left (znonneg_mul (zle_of_lt (zpos_mul p q))
      (znonneg_diff_of_le ht)) (base a b c)
    rw [zadd_zero] at h
    exact h
  · apply zle_of_nonneg_diff
    rw [upper_gap]
    exact znonneg_add (znonneg_mul (zsq_nonneg _) (zle_of_lt p))
      (znonneg_mul (znonneg_mul (zle_of_lt hc) (znonneg_diff_of_le (zle_trans hb ha)))
        (znonneg_diff_of_le hb))

theorem collinear {a b c : Int} (hc : 0 < c) (hb : c ≤ b) (ha : b ≤ a) :
    numerator a b c = 8*a*b*c ↔ a = b+c := by
  obtain ⟨p,q⟩ := factors hc hb ha
  constructor
  · intro h
    have e : defect a b c = 0 := zadd_left_cancel (h.trans (zadd_zero (base a b c)).symm)
    exact (zeq_of_sub_eq_zero (zeq_of_pos_mul_eq (zpos_mul p q)
      (e.trans (zmul_zero _).symm))).symm
  · intro h
    unfold numerator defect
    rw [h,zsub_self,zmul_zero,zadd_zero]
    rfl

theorem split_zero {x y : Int} (hx : 0 ≤ x) (hy : 0 ≤ y) (h : x+y = 0) :
    x = 0 ∧ y = 0 := by
  have e := zle_add_left hy x
  rw [h,zadd_zero] at e
  have ex := zle_antisymm e hx
  rw [ex,zzero_add] at h
  exact ⟨ex,h⟩

theorem equilateral {a b c : Int} (hc : 0 < c) (hb : c ≤ b) (ha : b ≤ a) :
    numerator a b c = 9*a*b*c ↔ a = b ∧ b = c := by
  have p := (factors hc hb ha).1
  constructor
  · intro h
    have e := upper_gap a b c
    rw [h,zsub_self] at e
    obtain ⟨u,v⟩ := split_zero (znonneg_mul (zsq_nonneg (a-b)) (zle_of_lt p))
      (znonneg_mul (znonneg_mul (zle_of_lt hc) (znonneg_diff_of_le (zle_trans hb ha)))
        (znonneg_diff_of_le hb)) e.symm
    rw [zmul_comm] at u
    have ab := zeq_of_sub_eq_zero ((zsq_eq_zero_iff _).mp
      (zeq_of_pos_mul_eq p (u.trans (zmul_zero _).symm)))
    rw [ab,zmul_assoc] at v
    exact ⟨ab,zeq_of_sub_eq_zero ((zsq_eq_zero_iff _).mp
      (zeq_of_pos_mul_eq hc (v.trans (zmul_zero _).symm)))⟩
  · rintro ⟨ab,bc⟩
    apply Eq.symm
    apply zeq_of_sub_eq_zero
    rw [upper_gap,ab,bc]
    unfold gap
    rw [zsub_self,zmul_zero,zzero_mul,zmul_zero,zadd_zero]

theorem nonmetric : (1:Int)+1 < 3 ∧ numerator 3 1 1 < base 3 1 1 := by decide

/- Gaussian integers and homogeneous coordinates. -/
structure G where
  re : Int
  im : Int

def plus (x y : G) : G := ⟨x.re+y.re,x.im+y.im⟩
def minus (x y : G) : G := ⟨x.re-y.re,x.im-y.im⟩
def times (x y : G) : G := ⟨x.re*y.re-x.im*y.im,x.re*y.im+x.im*y.re⟩
instance : Add G := ⟨plus⟩
instance : Sub G := ⟨minus⟩
instance : Mul G := ⟨times⟩
def unit : G := ⟨1,0⟩
def zero : G := ⟨0,0⟩

theorem ext {x y : G} (r : x.re = y.re) (i : x.im = y.im) : x = y :=
  CoreInit.congrArg2 G.mk r i

theorem unitMul (x : G) : unit*x = x := by
  change times unit x = x
  apply ext <;> (conv => lhs; simp only [times,unit,zone_mul,zzero_mul,zsub_zero,zadd_zero]) <;>
    (conv => rhs; simp only [times,unit,zone_mul,zzero_mul,zsub_zero,zadd_zero]) <;> rfl

theorem comm (x y : G) : x*y = y*x := by
  change times x y = times y x
  apply ext <;> (conv => lhs; simp only [times,zmul_comm,zadd_comm]) <;>
    (conv => rhs; simp only [times,zmul_comm,zadd_comm]) <;> rfl

theorem assoc (x y z : G) : (x*y)*z = x*(y*z) := by
  change times (times x y) z = times x (times y z)
  apply ext <;> (conv => lhs; simp only [times,zsub_eq_add_neg,zadd_mul,zmul_add,zmul_neg,zneg_mul,
    zneg_add,zmul_assoc,zadd_assoc,zadd_comm,addSwap]) <;>
    (conv => rhs; simp only [times,zsub_eq_add_neg,zadd_mul,zmul_add,zmul_neg,zneg_mul,
    zneg_add,zmul_assoc,zadd_assoc,zadd_comm,addSwap]) <;> rfl

theorem distribute (x y z : G) : x*(y+z) = x*y+x*z := by
  change times x (plus y z) = plus (times x y) (times x z)
  apply ext <;> (conv => lhs; simp only [times,plus,zsub_eq_add_neg,zmul_add,zneg_add,zadd_assoc,addSwap]) <;>
    (conv => rhs; simp only [times,plus,zsub_eq_add_neg,zmul_add,zneg_add,zadd_assoc,addSwap]) <;> rfl

theorem distributeSub (x y z : G) : x*(y-z) = x*y-x*z := by
  change times x (minus y z) = minus (times x y) (times x z)
  apply ext <;> (conv => lhs; simp only [times,minus,zsub_eq_add_neg,zmul_add,zmul_neg,zneg_add,zneg_neg,
    zadd_assoc,zadd_comm,addSwap]) <;>
    (conv => rhs; simp only [times,minus,zsub_eq_add_neg,zmul_add,zmul_neg,zneg_add,zneg_neg,
    zadd_assoc,zadd_comm,addSwap]) <;> rfl

theorem expandLeft (x y z : G) : (x+y)*z = x*z+y*z := by
  rw [comm,distribute,comm z x,comm z y]

theorem swap (x y z : G) : x*(y*z) = y*(x*z) := by
  rw [← assoc,comm x y,assoc]

theorem cancel (a b c d e f : G) :
    (a+b)+(c+d) - ((a+e)+(f+d)) = (b-f)-(e-c) := by
  change minus (plus (plus a b) (plus c d)) (plus (plus a e) (plus f d)) =
    minus (minus b f) (minus e c)
  apply ext <;> (conv => lhs; simp only [minus,plus,zsub_eq_add_neg,zneg_add,zneg_neg]) <;>
    (conv => rhs; simp only [minus,plus,zsub_eq_add_neg,zneg_add,zneg_neg])
  all_goals
    rw [zadd_four_swap,zadd_four_swap _ _ (-_) (-_),zadd_neg_self,zzero_add,
      zadd_four_swap _ _ (-_) (-_),zadd_neg_self,zadd_zero]
    (conv => lhs; simp only [zadd_assoc,zadd_comm,addSwap]) <;>
      (conv => rhs; simp only [zadd_assoc,zadd_comm,addSwap]) <;> rfl

abbrev Spin := G × G
abbrev Matrix := Spin × Spin
def bracket (u v : Spin) := u.1*v.2-u.2*v.1
def det (g : Matrix) := bracket g.1 g.2
def act (g : Matrix) (u : Spin) : Spin :=
  (g.1.1*u.1 + g.2.1*u.2, g.1.2*u.1 + g.2.2*u.2)
def compose (g m : Matrix) : Matrix := (act g m.1, act g m.2)

theorem pairing (g : Matrix) (u v : Spin) :
    bracket (act g u) (act g v) = det g * bracket u v := by
  rcases g with ⟨⟨a,c⟩,b,d⟩
  rcases u with ⟨x,y⟩
  rcases v with ⟨s,t⟩
  change (a*x+b*y)*(c*s+d*t)-(c*x+d*y)*(a*s+b*t) =
    (a*d-c*b)*(x*t-y*s)
  rw [expandLeft,expandLeft,distribute,distribute,distribute,distribute,
    comm (a*d-c*b),distributeSub,comm (x*t-y*s) (a*d),comm (x*t-y*s) (c*b),
    distributeSub,distributeSub]
  have h := (cancel (a*x*(c*s)) (a*x*(d*t)) (b*y*(c*s)) (b*y*(d*t)) (c*x*(b*t)) (d*y*(a*s)))
  conv at h => lhs; simp only [assoc,comm,swap]
  conv at h => rhs; simp only [assoc,comm,swap]
  conv => lhs; simp only [assoc,comm,swap]
  conv => rhs; simp only [assoc,comm,swap]
  exact h

theorem multiplicative (g m : Matrix) : det (compose g m) = det g * det m :=
  pairing g m.1 m.2

theorem special (g m : Matrix) (h : det g = unit) : det (compose g m) = det m := by
  rw [multiplicative,h,unitMul]

theorem invariant (g : Matrix) (h : det g = unit) (u v : Spin) :
    bracket (act g u) (act g v) = bracket u v := by
  rw [pairing,h,unitMul]

/-- Homogeneous numerator and denominator. Equality preserves poles as well. -/
def cross (a b c d : Spin) := (bracket a c * bracket b d, bracket a d * bracket b c)

theorem crossInvariant (g : Matrix) (h : det g = unit) (a b c d : Spin) :
    cross (act g a) (act g b) (act g c) (act g d) = cross a b c d := by
  unfold cross
  rw [invariant g h,invariant g h,invariant g h,invariant g h]

/-- Cyclic products of normalised bilinear pairings, kept as fractions.
    The second spinor of each pair specifies the dual line. -/
def gram2 (a b c d : Spin) :=
  (bracket a d * bracket c b, bracket a b * bracket c d)

def gram3 (a b c d e f : Spin) :=
  (bracket a d * bracket c f * bracket e b, bracket a b * bracket c d * bracket e f)

theorem gramTwoInvariant (g : Matrix) (h : det g = unit) (a b c d : Spin) :
    gram2 (act g a) (act g b) (act g c) (act g d) = gram2 a b c d := by
  unfold gram2
  rw [invariant g h,invariant g h,invariant g h,invariant g h]

theorem gramThreeInvariant (g : Matrix) (h : det g = unit) (a b c d e f : Spin) :
    gram3 (act g a) (act g b) (act g c) (act g d) (act g e) (act g f) =
    gram3 a b c d e f := by
  unfold gram3
  rw [invariant g h,invariant g h,invariant g h,invariant g h,invariant g h,invariant g h]

def row (u : Spin) : Spin := (u.2,zero-u.1)
def two (u v : Spin) := (bracket (row u) (row v), bracket u v)

theorem twoNumerator (u v : Spin) : bracket (row u) (row v) = bracket u v := by
  change u.2*(zero-v.1)-(zero-u.1)*v.2 = u.1*v.2-u.2*v.1
  rw [comm (zero-u.1),distributeSub,distributeSub,comm v.2 u.1]
  have hz (x : G) : x*zero = zero := by
    change times x zero = zero
    (conv => lhs; simp only [times,zero,zmul_zero,zadd_zero,zsub_zero]) <;>
      (conv => rhs; simp only [times,zero,zmul_zero,zadd_zero,zsub_zero]) <;> rfl
  rw [hz,hz]
  change minus (minus zero _) (minus zero _) = minus _ _
  apply ext <;> (conv => lhs; simp only [minus,zero,zsub_eq_add_neg,zadd_zero,zneg_neg,zadd_comm]) <;>
    (conv => rhs; simp only [minus,zero,zsub_eq_add_neg,zadd_zero,zneg_neg,zadd_comm]) <;> rfl

theorem twoNormalised (u v : Spin) (distinct : bracket u v ≠ zero) :
    (two u v).2 ≠ zero ∧ (two u v).1 = unit * (two u v).2 := by
  unfold two
  rw [twoNumerator,unitMul]
  exact ⟨distinct,rfl⟩

theorem twoInvariant (g : Matrix) (h : det g = unit) (u v : Spin) :
    two (act g u) (act g v) = two u v := by
  unfold two
  rw [twoNumerator,twoNumerator,invariant g h]

/-- Rows ab, cd, ef in edge order 12,13,21,23,31,32.
The two bracket products expand to the determinant of the three quadratics. -/
def three (a b c d e f : Spin) :=
  (bracket a c * bracket b e * bracket d f + bracket b d * bracket a f * bracket c e,
   bracket a c * bracket b e * bracket d f)

theorem threeInvariant (g : Matrix) (h : det g = unit) (a b c d e f : Spin) :
    three (act g a) (act g b) (act g c) (act g d) (act g e) (act g f) =
    three a b c d e f := by
  unfold three
  (conv => lhs; simp only [invariant g h]) <;>
    (conv => rhs; simp only [invariant g h]) <;> rfl

/- Integral lift of the regular simplex in Klein coordinates.
   Each vertex is v/3. The endpoint (3w-v)/6 has norm one. -/
abbrev Vertex := Int × Int × Int
def A : Vertex := (1,1,1)
def B : Vertex := (1,-1,-1)
def C : Vertex := (-1,1,-1)
def D : Vertex := (-1,-1,1)
def ray (v w : Vertex) : Spin :=
  (⟨(3*w.1-v.1)/2,(3*w.2.1-v.2.1)/2⟩,⟨3+(3*w.2.2-v.2.2)/2,0⟩)

def motion : Matrix := ((unit,unit),(⟨0,1⟩,⟨1,1⟩))
theorem motionSpecial : det motion = unit := by rfl

abbrev Triple := G × G × G
abbrev Quad := G × G × G × G

def quadratic (u v : Spin) : Triple :=
  (u.2*v.2,zero-(u.1*v.2+u.2*v.1),u.1*v.1)
def cubic (u v w : Spin) : Quad :=
  let (a,b,c) := quadratic u v
  (a*w.2,b*w.2-a*w.1,c*w.2-b*w.1,zero-c*w.1)

def minor (r s t : Triple) : G :=
  let (a,b,c) := r
  let (d,e,f) := s
  let (g,h,i) := t
  a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

def determinant4 (r s t u : Quad) : G :=
  let (a,b,c,d) := r
  let (e,f,g,h) := s
  let (i,j,k,l) := t
  let (m,n,o,p) := u
  a*minor (f,g,h) (j,k,l) (n,o,p) - b*minor (e,g,h) (i,k,l) (m,o,p) +
  c*minor (e,f,h) (i,j,l) (m,n,p) - d*minor (e,f,g) (i,j,k) (m,n,o)

def face (f : Spin → Spin) : G × G :=
  let z := fun v w => f (ray v w)
  (minor (quadratic (z A B) (z A C)) (quadratic (z B A) (z B C))
    (quadratic (z C A) (z C B)),
   bracket (z A B) (z B A) * bracket (z A C) (z C A) * bracket (z B C) (z C B))

def tetra (f : Spin → Spin) : G × G :=
  let z := fun v w => f (ray v w)
  let p := fun v w => bracket (z v w) (z w v)
  (determinant4 (cubic (z A B) (z A C) (z A D)) (cubic (z B A) (z B C) (z B D))
    (cubic (z C A) (z C B) (z C D)) (cubic (z D A) (z D B) (z D C)),
   p A B * p A C * p A D * p B C * p B D * p C D)

def faceValue : G × G := (⟨-1300,-1300⟩,⟨-1280,-1280⟩)
def tetraValue : G × G := (⟨-6969600,0⟩,⟨-6553600,0⟩)
def certified (v : G × G) (p q : Int) : Prop :=
  v.2 ≠ zero ∧ 0 < q ∧ q ≤ p ∧ times ⟨q,0⟩ v.1 = times ⟨p,0⟩ v.2

set_option maxHeartbeats 2000000 in
theorem hyperbolicThree :
    face id = faceValue ∧ face (act motion) = faceValue ∧ certified (face id) 65 64 := by
  have e : face id = faceValue := by rfl
  rw [e]
  exact ⟨rfl,rfl,fun h => (by decide : (-1280:Int) ≠ 0) (congrArg G.re h),
    by decide,by decide,rfl⟩

set_option maxHeartbeats 2000000 in
theorem hyperbolicFour :
    tetra id = tetraValue ∧ tetra (act motion) = tetraValue ∧
    certified (tetra id) 1089 1024 := by
  have e : tetra id = tetraValue := by rfl
  rw [e]
  exact ⟨rfl,rfl,fun h => (by decide : (-6553600:Int) ≠ 0) (congrArg G.re h),
    by decide,by decide,rfl⟩

end AtiyahSutcliffeH3
