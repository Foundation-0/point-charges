import Init

namespace MaxwellN5Bipyramid

-- A definite quadratic form has the same strict sign on all three basis vectors.
structure Symmetric (α : Type) where
  xx : α
  yy : α
  zz : α
  xy : α
  xz : α
  yz : α

def basisSigns {α : Type} (P : α → Prop) (m : Symmetric α) :=
  P m.xx ∧ P m.yy ∧ P m.zz

theorem traceExcludes {α : Type} [Add α] [Zero α] (m : Symmetric α)
    (trace : m.xx + m.yy + m.zz = 0) (P : α → Prop)
    (closed : ∀ x y, P x → P y → P (x+y)) (strict : ¬ P 0) :
    ¬ basisSigns P m := by
  intro h
  exact strict (trace ▸ closed _ _ (closed _ _ h.1 h.2.1) h.2.2 : P 0)

theorem harmonic {α : Type} [Add α] [Zero α] [LT α] (m : Symmetric α)
    (trace : m.xx + m.yy + m.zz = 0)
    (pos : ∀ x y : α, 0 < x → 0 < y → 0 < x+y)
    (neg : ∀ x y : α, x < 0 → y < 0 → x+y < 0) (irr : ¬ (0:α) < 0) :
    (¬ basisSigns (0 < ·) m) ∧ (¬ basisSigns (· < 0) m) :=
  ⟨traceExcludes m trace _ pos irr, traceExcludes m trace _ neg irr⟩

-- A concrete integer instance using the two nonzero constructor forms.
def positive (x : Int) := ∃ n : Nat, x = Int.ofNat n.succ
def negative (x : Int) := ∃ n : Nat, x = Int.negSucc n

theorem integerTrace (m : Symmetric Int) (h : m.xx+m.yy+m.zz = 0) :
    (¬ basisSigns positive m) ∧ (¬ basisSigns negative m) := by
  constructor
  · apply traceExcludes m h
    · intro x y hx hy
      obtain ⟨i,rfl⟩ := hx
      obtain ⟨j,rfl⟩ := hy
      exact ⟨i.succ+j,rfl⟩
    · intro hz
      obtain ⟨i,e⟩ := hz
      cases e
  · apply traceExcludes m h
    · intro x y hx hy
      obtain ⟨i,rfl⟩ := hx
      obtain ⟨j,rfl⟩ := hy
      exact ⟨i+j+1,rfl⟩
    · intro hz
      obtain ⟨i,e⟩ := hz
      cases e

theorem restore (a b : Nat) (h : a-b = 4) : a = 4+b := by
  induction b generalizing a with
  | zero => exact h
  | succ b ih =>
    cases a with
    | zero => rw [Nat.zero_sub] at h; cases h
    | succ a => exact congrArg Nat.succ (ih a (Nat.succ_sub_succ_eq_sub a b ▸ h))

theorem parity (a b : Nat) (h : a-b = 4) : a+b = 2*b+4 := by
  rw [restore a b h, Nat.add_assoc, Nat.add_comm 4, Nat.two_mul]

theorem balance : 11-7 = (4:Nat) ∧ 7+11 = (18:Nat) ∧ 18 > (16:Nat) := by decide

-- A pair (u,v) denotes u-v. Scale the Hessian by 2p³, h=p/q.
def A (p : Nat) := 3*p^3
def B (q : Nat) := 4*q^3

def originDiagonal (p q : Nat) :=
  ((A p,B q),(A p,B q),(B q+B q,A p+A p))

def diagTrace (d : (Nat × Nat) × (Nat × Nat) × (Nat × Nat)) :=
  Int.subNatNat (d.1.1+d.2.1.1+d.2.2.1) (d.1.2+d.2.1.2+d.2.2.2)

theorem originTrace (p q : Nat) : diagTrace (originDiagonal p q) = 0 := by
  change Int.subNatNat (A p+A p+(B q+B q)) (B q+B q+(A p+A p)) = 0
  rw [Nat.add_comm (A p+A p), Int.subNatNat_self]

def negCount (v : Nat × Nat) : Nat := if v.1 < v.2 then 1 else 0

def originIndex (p q : Nat) :=
  let d := originDiagonal p q
  negCount d.1 + negCount d.2.1 + negCount d.2.2

theorem below (p q : Nat) (h : A p < B q) : originIndex p q = 2 ∧
    A p+A p < B q+B q := by
  refine ⟨?_, Nat.add_lt_add h h⟩
  change (if A p < B q then 1 else 0) + (if A p < B q then 1 else 0) +
    (if B q+B q < A p+A p then 1 else 0) = (2:Nat)
  rw [ite_eq_left h, ite_eq_right (Nat.lt_asymm (Nat.add_lt_add h h))]

theorem above (p q : Nat) (h : B q < A p) : originIndex p q = 1 ∧
    B q+B q < A p+A p := by
  refine ⟨?_, Nat.add_lt_add h h⟩
  change (if A p < B q then 1 else 0) + (if A p < B q then 1 else 0) +
    (if B q+B q < A p+A p then 1 else 0) = (1:Nat)
  rw [ite_eq_right (Nat.lt_asymm h), ite_eq_left (Nat.add_lt_add h h)]

theorem threshold (p q : Nat) (h : A p = B q) :
    originDiagonal p q = ((B q,B q),(B q,B q),(B q+B q,B q+B q)) := by
  unfold originDiagonal
  rw [h]

theorem heights : B 25 < A 28 ∧ A 1 < B 1 := by decide

-- Twice the projections onto the three unit vertex rays and a scaled height.
structure Pt where
  a : Int
  b : Int
  c : Int
  z : Int

def rot (x : Pt) : Pt := ⟨x.c,x.a,x.b,x.z⟩
def vert (x : Pt) : Pt := ⟨x.a,x.c,x.b,x.z⟩
def horiz (x : Pt) : Pt := ⟨x.a,x.b,x.c,-x.z⟩
def pole (z : Int) : Pt := ⟨0,0,0,z⟩
def v : Pt := ⟨2,-1,-1,0⟩

theorem action (x : Pt) : rot (rot (rot x)) = x ∧ vert (vert x) = x ∧
    vert (rot (vert x)) = rot (rot x) ∧ horiz (rot x) = rot (horiz x) ∧
    horiz (vert x) = vert (horiz x) ∧ horiz (horiz x) = x :=
  ⟨rfl,rfl,rfl,rfl,rfl,congrArg (Pt.mk x.a x.b x.c) (Int.neg_neg _)⟩

def charges (z : Int) := [v, rot v, rot (rot v), pole z, pole (-z)]

theorem generators (z : Int) :
    (charges z).map rot = [rot v,rot (rot v),v,pole z,pole (-z)] ∧
    (charges z).map vert = [v,rot (rot v),rot v,pole z,pole (-z)] ∧
    (charges z).map horiz = [v,rot v,rot (rot v),pole (-z),pole z] := by
  refine ⟨rfl,rfl,?_⟩
  change [v,rot v,rot (rot v),pole (-z),pole (- -z)] = _
  rw [Int.neg_neg]

-- Cleared coordinate sums of -p_i / |p_i|³ at the origin.
theorem forceZero (w t : Nat) :
    Int.subNatNat (w+w) (2*w) = 0 ∧ Int.subNatNat w w = 0 ∧
    Int.subNatNat t t = 0 := by
  rw [Nat.two_mul]
  exact ⟨Int.subNatNat_self _,Int.subNatNat_self _,Int.subNatNat_self _⟩

inductive Ray where | first | second | third

def turn (r : Ray) (x : Pt) : Pt :=
  match r with
  | .first => x
  | .second => rot x
  | .third => rot (rot x)

def image (r : Ray) (s : Bool) (x : Pt) := if s then horiz (turn r x) else turn r x

theorem rayDistinct (a b z : Int) (ne : a ≠ b) (i j : Ray)
    (eq : turn i ⟨a,b,b,z⟩ = turn j ⟨a,b,b,z⟩) : i = j := by
  cases i <;> cases j <;> first
    | rfl
    | exact False.elim (ne (congrArg Pt.a eq))
    | exact False.elim (ne (congrArg Pt.b eq))
    | exact False.elim (ne (congrArg Pt.a eq.symm))
    | exact False.elim (ne (congrArg Pt.b eq.symm))

theorem sixDistinct (a b z : Int) (ne : a ≠ b) (nz : z ≠ -z)
    (i j : Ray) (s t : Bool)
    (eq : image i s ⟨a,b,b,z⟩ = image j t ⟨a,b,b,z⟩) : i = j ∧ s = t := by
  cases s <;> cases t
  · exact ⟨rayDistinct a b z ne i j eq,rfl⟩
  · cases i <;> cases j <;> exact False.elim (nz (congrArg Pt.z eq))
  · cases i <;> cases j <;> exact False.elim (nz (congrArg Pt.z eq.symm))
  · have e := congrArg horiz eq
    change horiz (horiz (turn i _)) = horiz (horiz (turn j _)) at e
    rw [(action _).2.2.2.2.2,(action _).2.2.2.2.2] at e
    exact ⟨rayDistinct a b z ne i j e,rfl⟩

theorem propagate (E : Pt → Prop) (r : ∀ x, E x → E (rot x))
    (h : ∀ x, E x → E (horiz x)) (x : Pt) (e : E x) (i : Ray) (s : Bool) :
    E (image i s x) := by
  have f : E (turn i x) := by
    cases i
    · exact e
    · exact r _ e
    · exact r _ (r _ e)
  cases s
  · exact f
  · exact h _ f

theorem orbitCount : 1+2+3+6+6 = (18:Nat) ∧ 16 < (18:Nat) := by decide

theorem poleDistinct (z : Int) (nz : z ≠ -z) : pole z ≠ horiz (pole z) :=
  fun e => nz (congrArg Pt.z e)

-- In units of 1/4, the squared equatorial coordinates are
-- (4,1,1) and (0,3,3). Each contributes 3 x² - 1.
theorem equatorialHessian :
    3*(4+1+1)-3*4 = (6:Int) ∧ 3*(0+3+3)-3*4 = (6:Int) ∧
    3*0-3*4 = (-12:Int) ∧ 3*(-1+1) = (0:Int) := by decide

theorem polarHessian :
    2*(3*0-1) = (-2:Int) ∧ 2*(3*1-1) = (4:Int) := by decide

structure Box where
  x : Int
  y : Int
  z : Int
  rows : List (Nat × Nat)
  minors : List (Int × Int)
  index : Nat

def scale : Nat := 1000000000000000000
def radius : Nat := 10000000000000

def margin (r : Nat × Nat) : Bool :=
  decide (r.1 < scale ∧ 4*(scale*r.2 + radius*r.1) < radius*scale)

def validMinor (d : Int × Int) : Bool :=
  decide (d.1 ≤ d.2 ∧ (0 < d.1 ∨ d.2 < 0))

def variations (a b c : Int) : Nat :=
  (if a < 0 then 1 else 0) + (if a*b < 0 then 1 else 0) + (if b*c < 0 then 1 else 0)

def valid (b : Box) : Bool :=
  b.rows.length == 3 && b.rows.all margin && b.minors.all validMinor &&
  b.minors.length == 3 &&
  variations (b.minors.headD (0,0)).1 (b.minors.tail.headD (0,0)).1
    (b.minors.tail.tail.headD (0,0)).1 == b.index && (b.index == 1 || b.index == 2)

def separated (a b : Box) : Bool :=
  (a.x-b.x).natAbs > 2*radius || (a.y-b.y).natAbs > 2*radius ||
  (a.z-b.z).natAbs > 2*radius

def disjoint : List Box → Bool
  | [] => true
  | a::bs => bs.all (separated a) && disjoint bs

def check (bs : List Box) (n₁ n₂ : Nat) : Bool :=
  bs.all valid && disjoint bs && (bs.filter fun b => b.index == 1).length == n₁ &&
  (bs.filter fun b => b.index == 2).length == n₂

set_option maxRecDepth 4096
set_option maxHeartbeats 2000000

-- Certificate data
def target : List Box := [
  ⟨0, 0, 0,
    [(11906309984442901, 66), (12309140697894049, 79), (3959039878439013, 14)],
    [(75916970809505443, 76962063335326670), (5760355377406365, 5926231441785346), (-920975260734386, -866308062903651)], 1⟩,
  ⟨0, 0, 130046646467257774,
    [(6499717494927136, 41), (6682860685190252, 53), (2654363694378537, 28)],
    [(-153484522284512986, -152398848179674950), (23219783100395058, 23563162673721362), (7040792428533608, 7270777794038052)], 2⟩,
  ⟨0, 0, -130046646467257774,
    [(6499717494927136, 41), (6682860685190252, 53), (2654363694378537, 28)],
    [(-153484522284512986, -152398848179674950), (23219783100395058, 23563162673721362), (7040792428533608, 7270777794038052)], 2⟩,
  ⟨-13700537039088137, 0, 0,
    [(11913854062734110, 93), (4158446409143879, 35), (3935219361690129, 20)],
    [(-76335226421427238, -75311677277554956), (-17693936136499404, -17369519702001425), (2655664062380529, 2794371326387360)], 2⟩,
  ⟨6850268519544068, -11865013121339962, 0,
    [(7178874890547004, 70), (15291766505816554, 140), (3947107298055686, 26)],
    [(153922062272470126, 154986983184201835), (-17695188163095070, -17367252850555098), (2672893880233542, 2776192360973274)], 2⟩,
  ⟨6850268519544068, 11865013121339962, 0,
    [(7178874890547004, 70), (15291766505816554, 140), (3947107298055686, 26)],
    [(153922062272470126, 154986983184201835), (-17695188163095070, -17367252850555098), (2672893880233542, 2776192360973274)], 2⟩,
  ⟨32486718212488877, 0, 136172746364704970,
    [(10273969374710508, 89), (1899327419000348, 16), (6338984361140272, 55)],
    [(178370950508494147, 179530270804937169), (-92432467557832307, -91641267864402766), (-23125297900989284, -22441510859080798)], 1⟩,
  ⟨32486718212488877, 0, -136172746364704970,
    [(10273969374710508, 89), (1899327419000348, 16), (6338984361140272, 55)],
    [(178370950508494147, 179530270804937169), (-92432467557832307, -91641267864402766), (-23125297900989284, -22441510859080798)], 1⟩,
  ⟨-16243359106244439, 28134323257601956, 136172746364704970,
    [(6078905459670644, 59), (11818163667214807, 113), (7503905186347096, 75)],
    [(-341534039861029487, -340459545322218355), (-92427732733227080, -91646213227356488), (-23116168991924994, -22448614032726993)], 1⟩,
  ⟨-16243359106244439, 28134323257601956, -136172746364704970,
    [(6078905459670644, 59), (11818163667214807, 113), (7503905186347096, 75)],
    [(-341534039861029487, -340459545322218355), (-92427732733227080, -91646213227356488), (-23116168991924994, -22448614032726993)], 1⟩,
  ⟨-16243359106244439, -28134323257601956, 136172746364704970,
    [(6078905459670644, 59), (11818163667214807, 113), (7503905186347096, 75)],
    [(-341534039861029487, -340459545322218355), (-92427732733227080, -91646213227356488), (-23116168991924994, -22448614032726993)], 1⟩,
  ⟨-16243359106244439, -28134323257601956, -136172746364704970,
    [(6078905459670644, 59), (11818163667214807, 113), (7503905186347096, 75)],
    [(-341534039861029487, -340459545322218355), (-92427732733227080, -91646213227356488), (-23116168991924994, -22448614032726993)], 1⟩,
  ⟨182847704216739490, 0, 272748475421751022,
    [(3474825535402997, 31), (340152184982122, 3), (3222711078150328, 27)],
    [(1098329451553212848, 1099926825595497660), (-2691804234917596902, -2686969716915240841), (2856998061910784991, 2881877608731761650)], 2⟩,
  ⟨182847704216739490, 0, -272748475421751022,
    [(3474825535402997, 31), (340152184982122, 3), (3222711078150328, 27)],
    [(1098329451553212848, 1099926825595497660), (-2691804234917596902, -2686969716915240841), (2856998061910784991, 2881877608731761650)], 2⟩,
  ⟨-91423852108369745, 158350756875359421, 272748475421751022,
    [(2226350813297514, 19), (3622183706553483, 31), (4048899305264021, 34)],
    [(-1560903490905580003, -1559786900387849359), (-2691858150242956238, -2686916349492109557), (2850433560949141015, 2888421935295779966)], 2⟩,
  ⟨-91423852108369745, 158350756875359421, -272748475421751022,
    [(2226350813297514, 19), (3622183706553483, 31), (4048899305264021, 34)],
    [(-1560903490905580003, -1559786900387849359), (-2691858150242956238, -2686916349492109557), (2850433560949141015, 2888421935295779966)], 2⟩,
  ⟨-91423852108369745, -158350756875359421, 272748475421751022,
    [(2226350813297514, 19), (3622183706553483, 31), (4048899305264021, 34)],
    [(-1560903490905580003, -1559786900387849359), (-2691858150242956238, -2686916349492109557), (2850433560949141015, 2888421935295779966)], 2⟩,
  ⟨-91423852108369745, -158350756875359421, -272748475421751022,
    [(2226350813297514, 19), (3622183706553483, 31), (4048899305264021, 34)],
    [(-1560903490905580003, -1559786900387849359), (-2691858150242956238, -2686916349492109557), (2850433560949141015, 2888421935295779966)], 2⟩]

def control : List Box := [
  ⟨0, 0, 0,
    [(1907704163213472, 10), (1969288523378474, 13), (823952848604653, 2)],
    [(-500544403257624439, -499455572122545594), (249436390575120366, 250564215985874747), (248746446049556655, 251259119691023417)], 2⟩,
  ⟨82719664892414726, 0, 0,
    [(2029639166342011, 17), (629271716456330, 5), (1009743274609148, 5)],
    [(537007918093280726, 538309285138456666), (-755186243119346993, -752821599286643319), (-655073936196766782, -648950621909524945)], 1⟩,
  ⟨-41359832446207363, 71637331189366916, 0,
    [(1346928668734481, 15), (2512695168503908, 26), (1050526798547949, 6)],
    [(-917916845051544290, -916829225337870739), (-755198354019664116, -752809808905062248), (-654288723098655590, -649729653941093898)], 1⟩,
  ⟨-41359832446207363, -71637331189366916, 0,
    [(1346928668734481, 15), (2512695168503908, 26), (1050526798547949, 6)],
    [(-917916845051544290, -916829225337870739), (-755198354019664116, -752809808905062248), (-654288723098655590, -649729653941093898)], 1⟩,
  ⟨288850238587750738, 0, 264320933887183669,
    [(1249217933822560, 9), (212721742889997, 2), (1495200178957085, 11)],
    [(2480750401586303384, 2483198600766119508), (-10249193447074190942, -10236923432942563587), (33950460929121139087, 34102005232813520772)], 2⟩,
  ⟨288850238587750738, 0, -264320933887183669,
    [(1249217933822560, 9), (212721742889997, 2), (1495200178957085, 11)],
    [(2480750401586303384, 2483198600766119508), (-10249193447074190942, -10236923432942563587), (33950460929121139087, 34102005232813520772)], 2⟩,
  ⟨-144425119293875369, 250151644506188274, 264320933887183669,
    [(933504592537918, 9), (1374341588829566, 13), (1936260232366531, 16)],
    [(-2475484949979460663, -2473997045218111678), (-10249774772477508007, -10236343666192505538), (33910935857450025961, 34141480864571745995)], 2⟩,
  ⟨-144425119293875369, 250151644506188274, -264320933887183669,
    [(933504592537918, 9), (1374341588829566, 13), (1936260232366531, 16)],
    [(-2475484949979460663, -2473997045218111678), (-10249774772477508007, -10236343666192505538), (33910935857450025961, 34141480864571745995)], 2⟩,
  ⟨-144425119293875369, -250151644506188274, 264320933887183669,
    [(933504592537918, 9), (1374341588829566, 13), (1936260232366531, 16)],
    [(-2475484949979460663, -2473997045218111678), (-10249774772477508007, -10236343666192505538), (33910935857450025961, 34141480864571745995)], 2⟩,
  ⟨-144425119293875369, -250151644506188274, -264320933887183669,
    [(933504592537918, 9), (1374341588829566, 13), (1936260232366531, 16)],
    [(-2475484949979460663, -2473997045218111678), (-10249774772477508007, -10236343666192505538), (33910935857450025961, 34141480864571745995)], 2⟩]
-- End data
theorem targetCertificate : check target 7 11 = true := by decide
theorem controlCertificate : check control 3 7 = true := by decide

end MaxwellN5Bipyramid
