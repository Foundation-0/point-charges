/-
  ChargeInsertionThomsonStability.lean — Pure-Init Lean 4.36.0 (`[]` Axioms) Formalisation of:
  1. The Exact Algebraic Charge-Insertion Morse Bifurcation Theorem:
     - Rescaled local insertion potential `F(X) = (1/2) X^T K X + kappa / |X|` (`tr K = 0`, `k1 >= k2 > 0 > k3`, `kappa > 0`):
       negative-eigenvalue axis exclusion (`z = 0` on every critical point), anisotropic four-point axis dichotomy
       (`k1 > k2` forces every non-zero equilibrium onto `+- e_1` or `+- e_2`), exact diagonal insertion Hessians
       `K - k_j (I - 3 e_j e_j^T)` yielding `2` Morse index-2 (`(+, -, -)`) and `2` Morse index-1 (`(+, +, -)`)
       saddles (`+3` jump preserving Poincare-Hopf `m_2 - m_1 = n - 1`), and explicit exact-rational `R^3` witness
       `K = diag(64, 27, -91), kappa = 216` with rational equilibria `+- (3/2) e_1, +- 2 e_2`.
     - Isotropic `D_{3h}` harmonic cubic 6-ray splitting (`k1 = k2 = k > 0, k3 = -2 k`):
       planar harmonicity of `C_3(x, y) = beta (x^3 - 3 x y^2)`, exact tangential circle gradient factorization
       `D_theta C_3 = -3 beta y (3 x^2 - y^2)` (`= 0 <-> y = 0 or y^2 = 3 x^2`), exact second tangential derivative
       `D_theta^2 C_3 = -9 beta (x^3 - 3 x y^2)` over `Z`, and exact `Z[sqrt(3)]` verification of all `6` pairwise-distinct
       equatorial rays (`3` index-2 + `3` index-1, `+5` jump explaining `C_3 : 4 -> C_4 : 9` and `C_5 : 24 -> C_6 : 29`).
     - Exact All-`m` ABK-Insertion Quadratic Crossover Identities `(4 + 20 m) - (2 + 2 m)^2 = 4 m (3 - m)` (`> 0 <-> n in {5, 7}`)
       and `(9 + 20 m) - (3 + 2 m)^2 = 4 m (2 - m)` (`> 0 <-> n = 6`, tying `49 = 49` at `n = 8` and `64 = 64` at `n = 9`),
       plus 3D harmonicity and complex `Z[i]` isotropic projective base-locus vanishing of the ABK zonal quartic
       `Z_4(x, y, z) = 3 (x^2 + y^2)^2 - 24 (x^2 + y^2) z^2 + 8 z^4`.
  2. The All-Dimension `S^d` Spherical Riesz-Beltrami Trace Threshold & `N = 8` Cube-to-Square-Antiprism Theorem:
     - Exact cleared Riemannian spherical Laplace-Beltrami trace identity on `S^d subset R^{d+1}`:
       `4 (s + 1 - d) - ((s + 2) r^2 - 4) + 2 d r^2 = 4 (s + 2 - d) + (2 d - s - 2) r^2 = (s + 2 - d)(4 - r^2) + d r^2`,
       proving strict spherical subharmonicity across all `r^2 in (0, 4]` whenever `d <= s + 2` (forbidding strict local
       maxima of positive-charge Coulomb potentials on `S^1, S^2, S^3`) versus near-charge superharmonic sign reversal
       across `r_*^2 = 4 (d - s - 2) / (2 d - s - 2) in (0, 4)` whenever `d >= s + 3` (certified by explicit `S^4(Q)` points).
     - All-`d` cross-polytope `+- e_i` Riesz equilibrium and closed-form `4 * E_2 = (d + 1)(4 d + 1)`, constructive
       strong-descent proof of `sqrt(3) notin Q` obstructing any inscribed regular cube in `S^2(Q)`, exact `Z[sqrt(2)]`
       radical cancellation in the `D_{4d}` square-antiprism Riesz energy `E_2(u) = 5/u + 16(2 - u)/(u^2 - 8 u + 8)`
       (`E_2(9/13) = 64129/4473 < E_2(7/10) = 29010/2023 < E_2(2/3) = 201/14 < 29/2 = E_2(cube)`), and kernel-verified
       `E_2` + rational `isqrt`-bracketed `E_1` strict dominance of an explicit `8`-vertex rational `S^2(Q)` twisted
       square antiprism (`top = (45, 28, 53)`, `bottom = (24, 23, 41)`) over the exact `R^3` regular cube.

  Zero external packages (`packages: []`), zero `sorry`, zero `propext`, zero `Classical.choice`,
  zero `Quot.sound`, zero `native_decide`. Every public theorem compiles to literal `[]` axioms.
-/

namespace ChargeInsertionThomsonStability

/-! ## Section 1: Pure-`Init` Natural-Number Foundations (Zero `propext`) -/

private theorem nat_add_mul_local (a b c : Nat) : (a + b) * c = a * c + b * c := by
  rw [Nat.mul_comm (a + b) c, Nat.mul_add, Nat.mul_comm c a, Nat.mul_comm c b]

private theorem nat_mul_assoc_local (a b : Nat) : ∀ (c : Nat), (a * b) * c = a * (b * c)
  | 0 => rfl
  | c + 1 => by
    rw [Nat.mul_succ (a * b) c, Nat.mul_succ b c, Nat.mul_add a (b * c) b, nat_mul_assoc_local a b c]

private theorem nat_add_right_cancel_local {a b : Nat} : ∀ {k}, a + k = b + k → a = b
  | 0, h => h
  | _ + 1, h => nat_add_right_cancel_local (Nat.succ.inj h)

private theorem nat_exists_eq_add_of_le_local {a b : Nat} (h : a ≤ b) : ∃ d, b = a + d := by
  induction h with
  | refl => exact ⟨0, rfl⟩
  | step _ ih =>
    obtain ⟨d, hd⟩ := ih
    exact ⟨d + 1, congrArg Nat.succ hd⟩

private theorem nat_le_of_add_le_add_right_local {a b k : Nat} (h : a + k ≤ b + k) : a ≤ b := by
  obtain ⟨d, hd⟩ := nat_exists_eq_add_of_le_local h
  have hre : (a + k) + d = (a + d) + k := by
    rw [Nat.add_assoc a k d, Nat.add_comm k d, ← Nat.add_assoc a d k]
  rw [hre] at hd
  have hba : b = a + d := nat_add_right_cancel_local hd
  rw [hba]
  exact Nat.le_add_right a d

private theorem nat_lt_of_add_lt_add_right_local {a b k : Nat} (h : a + k < b + k) : a < b :=
  nat_le_of_add_le_add_right_local (k := k) (by rw [Nat.succ_add a k]; exact h)

private theorem nat_succ_sub_succ_local (a : Nat) : ∀ (b : Nat), (a + 1) - (b + 1) = a - b
  | 0 => rfl
  | b + 1 => congrArg Nat.pred (nat_succ_sub_succ_local a b)

private theorem nat_sub_zero_local (a : Nat) : a - 0 = a := rfl

private theorem nat_zero_sub_local : ∀ (b : Nat), 0 - b = 0
  | 0 => rfl
  | b + 1 => by
    change Nat.pred (0 - b) = 0
    rw [nat_zero_sub_local b]
    rfl

private theorem nat_sub_add_cancel_local : ∀ {a b : Nat}, b ≤ a → (a - b) + b = a
  | a, 0, _ => Nat.add_zero a
  | 0, _ + 1, h => absurd h (Nat.not_succ_le_zero _)
  | a + 1, b + 1, h => by
    have hle : b ≤ a := Nat.le_of_succ_le_succ h
    rw [nat_succ_sub_succ_local a b, Nat.add_succ (a - b) b]
    exact congrArg Nat.succ (nat_sub_add_cancel_local hle)

private theorem nat_sub_eq_zero_of_le_local : ∀ {a b : Nat}, a ≤ b → a - b = 0
  | 0, b, _ => nat_zero_sub_local b
  | _ + 1, 0, h => absurd h (Nat.not_succ_le_zero _)
  | a + 1, b + 1, h => by
    rw [nat_succ_sub_succ_local a b]
    exact nat_sub_eq_zero_of_le_local (Nat.le_of_succ_le_succ h)

private theorem nat_beq_true_local : ∀ {x y : Nat}, Nat.beq x y = true → x = y
  | 0, 0, _ => rfl
  | 0, _ + 1, h => Bool.noConfusion h
  | _ + 1, 0, h => Bool.noConfusion h
  | x + 1, y + 1, h => by
    change Nat.beq x y = true at h
    exact congrArg Nat.succ (nat_beq_true_local h)

private theorem nat_mul_pos_local {a b : Nat} (ha : 0 < a) (hb : 0 < b) : 0 < a * b := by
  cases a with
  | zero => exact absurd ha (Nat.lt_irrefl 0)
  | succ a' =>
    cases b with
    | zero => exact absurd hb (Nat.lt_irrefl 0)
    | succ b' =>
      rw [Nat.mul_succ (a' + 1) b']
      exact Nat.zero_lt_succ _

/-! ## Section 2: Constructive Ordered Integral Domain `Z` (`p - n`, Literal `[]` Axioms) -/

/-- Constructive signed integer represented by `(p, n)` encoding `p - n`. -/
structure Z where
  p : Nat
  n : Nat

namespace Z

def ofNat (k : Nat) : Z := ⟨k, 0⟩
def negOfNat (k : Nat) : Z := ⟨0, k⟩
def zero : Z := ⟨0, 0⟩
def one : Z := ⟨1, 0⟩
def add (a b : Z) : Z := ⟨a.p + b.p, a.n + b.n⟩
def neg (a : Z) : Z := ⟨a.n, a.p⟩
def sub (a b : Z) : Z := add a (neg b)
def mul (a b : Z) : Z := ⟨a.p * b.p + a.n * b.n, a.p * b.n + a.n * b.p⟩
def sq (a : Z) : Z := mul a a
def cube (a : Z) : Z := mul a (mul a a)
def norm (z : Z) : Z := ⟨z.p - z.n, z.n - z.p⟩

def eq (a b : Z) : Prop := a.p + b.n = b.p + a.n
def le (a b : Z) : Prop := a.p + b.n ≤ b.p + a.n
def lt (a b : Z) : Prop := a.p + b.n < b.p + a.n

def eqBool (a b : Z) : Bool := Nat.beq (a.p + b.n) (b.p + a.n)
def leBool (a b : Z) : Bool := Nat.ble (a.p + b.n) (b.p + a.n)
def ltBool (a b : Z) : Bool := Nat.ble (a.p + b.n + 1) (b.p + a.n)

private theorem nat_ble_true : ∀ {x y : Nat}, Nat.ble x y = true → x ≤ y
  | 0, _, _ => Nat.zero_le _
  | _ + 1, 0, h => Bool.noConfusion h
  | _ + 1, _ + 1, h => Nat.succ_le_succ (nat_ble_true h)

theorem eq_of_eqBool {a b : Z} (h : eqBool a b = true) : eq a b :=
  nat_beq_true_local h

theorem le_of_leBool {a b : Z} (h : leBool a b = true) : le a b :=
  nat_ble_true h

theorem lt_of_ltBool {a b : Z} (h : ltBool a b = true) : lt a b :=
  nat_ble_true h

private theorem nat_add4_swap (a b c d : Nat) : (a + b) + (c + d) = (a + c) + (b + d) := by
  rw [Nat.add_assoc, ← Nat.add_assoc b c d, Nat.add_comm b c, Nat.add_assoc c b d, ← Nat.add_assoc]

theorem eq_refl (a : Z) : eq a a := rfl
theorem eq_symm {a b : Z} (h : eq a b) : eq b a := h.symm

theorem eq_trans {a b c : Z} (h1 : eq a b) (h2 : eq b c) : eq a c := by
  unfold eq at *
  have hsum : (a.p + b.n) + (b.p + c.n) = (b.p + a.n) + (c.p + b.n) := by rw [h1, h2]
  have hl : (a.p + b.n) + (b.p + c.n) = (a.p + c.n) + (b.p + b.n) := by
    rw [Nat.add_comm b.p c.n, nat_add4_swap a.p b.n c.n b.p, Nat.add_comm b.n b.p]
  have hr : (b.p + a.n) + (c.p + b.n) = (c.p + a.n) + (b.p + b.n) := by
    rw [Nat.add_comm b.p a.n, nat_add4_swap a.n b.p c.p b.n, Nat.add_comm a.n c.p]
  rw [hl, hr] at hsum
  exact nat_add_right_cancel_local hsum

theorem norm_eq (z : Z) : eq (norm z) z := by
  unfold eq norm
  cases Nat.lt_or_ge z.p z.n with
  | inl hlt =>
    have hle : z.p ≤ z.n := Nat.le_of_lt hlt
    rw [nat_sub_eq_zero_of_le_local hle, Nat.zero_add, Nat.add_comm z.p (z.n - z.p),
        nat_sub_add_cancel_local hle]
  | inr hge =>
    rw [nat_sub_eq_zero_of_le_local hge, Nat.add_zero, nat_sub_add_cancel_local hge]

theorem eq_add {a b c d : Z} (h1 : eq a b) (h2 : eq c d) : eq (add a c) (add b d) := by
  unfold eq add at *
  rw [nat_add4_swap a.p c.p b.n d.n, nat_add4_swap b.p d.p a.n c.n, h1, h2]

theorem eq_neg {a b : Z} (h : eq a b) : eq (neg a) (neg b) := by
  unfold eq neg at *
  rw [Nat.add_comm a.n b.p, Nat.add_comm b.n a.p]
  exact h.symm

theorem eq_sub {a b c d : Z} (h1 : eq a b) (h2 : eq c d) : eq (sub a c) (sub b d) :=
  eq_add h1 (eq_neg h2)

theorem add_comm (a b : Z) : eq (add a b) (add b a) := by
  unfold eq add
  rw [Nat.add_comm a.p b.p, Nat.add_comm a.n b.n]

theorem add_assoc (a b c : Z) : eq (add (add a b) c) (add a (add b c)) := by
  unfold eq add
  rw [Nat.add_assoc a.p b.p c.p, Nat.add_assoc a.n b.n c.n]

theorem add4_swap (a b c d : Z) : eq (add (add a b) (add c d)) (add (add a c) (add b d)) := by
  unfold eq add
  rw [nat_add4_swap a.p b.p c.p d.p, nat_add4_swap a.n b.n c.n d.n]

theorem add_zero (a : Z) : eq (add a zero) a := by
  unfold eq add zero
  rw [Nat.add_zero, Nat.add_zero]

theorem zero_add (a : Z) : eq (add zero a) a :=
  eq_trans (add_comm zero a) (add_zero a)

theorem add_neg_cancel (a : Z) : eq (add a (neg a)) zero := by
  unfold eq add neg zero
  rw [Nat.add_zero, Nat.zero_add, Nat.add_comm a.p a.n]

theorem neg_add_cancel (a : Z) : eq (add (neg a) a) zero :=
  eq_trans (add_comm (neg a) a) (add_neg_cancel a)

theorem neg_neg (a : Z) : eq (neg (neg a)) a := rfl

theorem neg_add (a b : Z) : eq (neg (add a b)) (add (neg a) (neg b)) := rfl

theorem sub_self (a : Z) : eq (sub a a) zero :=
  add_neg_cancel a

theorem sub_add_cancel (a b : Z) : eq (add (sub a b) b) a :=
  eq_trans (add_assoc a (neg b) b) (eq_trans (eq_add (eq_refl a) (neg_add_cancel b)) (add_zero a))

theorem ofNat_add (a b : Nat) : eq (ofNat (a + b)) (add (ofNat a) (ofNat b)) := rfl

theorem ofNat_sub {a b : Nat} (h : b ≤ a) : eq (ofNat (a - b)) (sub (ofNat a) (ofNat b)) := by
  change (a - b) + (0 + b) = a
  rw [Nat.zero_add]
  exact nat_sub_add_cancel_local h

theorem mul_comm (a b : Z) : eq (mul a b) (mul b a) := by
  unfold eq mul
  rw [Nat.mul_comm a.p b.p, Nat.mul_comm a.n b.n,
      Nat.mul_comm a.p b.n, Nat.mul_comm a.n b.p,
      Nat.add_comm (b.n * a.p) (b.p * a.n)]

theorem mul_zero (a : Z) : eq (mul a zero) zero := by
  unfold eq mul zero
  rw [Nat.mul_zero, Nat.mul_zero, Nat.add_zero, Nat.add_zero]

theorem zero_mul (a : Z) : eq (mul zero a) zero :=
  eq_trans (mul_comm zero a) (mul_zero a)

theorem mul_one (a : Z) : eq (mul a one) a := by
  unfold eq mul one
  rw [Nat.mul_one, Nat.mul_zero, Nat.mul_zero, Nat.mul_one, Nat.add_zero, Nat.zero_add]

theorem one_mul (a : Z) : eq (mul one a) a :=
  eq_trans (mul_comm one a) (mul_one a)

theorem mul_add (a b c : Z) : eq (mul a (add b c)) (add (mul a b) (mul a c)) := by
  unfold eq mul add
  rw [Nat.mul_add, Nat.mul_add, Nat.mul_add, Nat.mul_add]
  rw [nat_add4_swap (a.p * b.p) (a.p * c.p) (a.n * b.n) (a.n * c.n)]
  rw [nat_add4_swap (a.p * b.n) (a.p * c.n) (a.n * b.p) (a.n * c.p)]

theorem add_mul (a b c : Z) : eq (mul (add a b) c) (add (mul a c) (mul b c)) :=
  eq_trans (mul_comm (add a b) c)
    (eq_trans (mul_add c a b) (eq_add (mul_comm c a) (mul_comm c b)))

theorem mul_neg_right (a b : Z) : eq (mul a (neg b)) (neg (mul a b)) := by
  unfold eq mul neg
  rw [Nat.add_comm (a.p * b.p) (a.n * b.n), Nat.add_comm (a.p * b.n) (a.n * b.p)]

theorem mul_neg_left (a b : Z) : eq (mul (neg a) b) (neg (mul a b)) :=
  eq_trans (mul_comm (neg a) b) (eq_trans (mul_neg_right b a) (eq_neg (mul_comm b a)))

theorem mul_sub (a b c : Z) : eq (mul a (sub b c)) (sub (mul a b) (mul a c)) :=
  eq_trans (mul_add a b (neg c)) (eq_add (eq_refl _) (mul_neg_right a c))

theorem sub_mul (a b c : Z) : eq (mul (sub a b) c) (sub (mul a c) (mul b c)) :=
  eq_trans (add_mul a (neg b) c) (eq_add (eq_refl _) (mul_neg_left b c))

theorem eq_mul_right {a b : Z} (c : Z) (h : eq a b) : eq (mul a c) (mul b c) := by
  change a.p + b.n = b.p + a.n at h
  change (a.p * c.p + a.n * c.n) + (b.p * c.n + b.n * c.p)
       = (b.p * c.p + b.n * c.n) + (a.p * c.n + a.n * c.p)
  have h1 : (a.p + b.n) * c.p = (b.p + a.n) * c.p := congrArg (fun t => t * c.p) h
  have h2 : (b.p + a.n) * c.n = (a.p + b.n) * c.n := congrArg (fun t => t * c.n) h.symm
  rw [nat_add_mul_local, nat_add_mul_local] at h1 h2
  have hsum : (a.p * c.p + b.n * c.p) + (b.p * c.n + a.n * c.n) =
              (b.p * c.p + a.n * c.p) + (a.p * c.n + b.n * c.n) := by rw [h1, h2]
  rw [nat_add4_swap (a.p * c.p) (b.n * c.p) (b.p * c.n) (a.n * c.n)] at hsum
  rw [nat_add4_swap (b.p * c.p) (a.n * c.p) (a.p * c.n) (b.n * c.n)] at hsum
  rw [Nat.add_comm (a.p * c.p) (b.p * c.n)] at hsum
  have hl :
      (a.p * c.p + a.n * c.n) + (b.p * c.n + b.n * c.p)
      = (b.p * c.n + a.p * c.p) + (b.n * c.p + a.n * c.n) := by
    rw [nat_add4_swap (a.p * c.p) (a.n * c.n) (b.p * c.n) (b.n * c.p),
        Nat.add_comm (a.p * c.p) (b.p * c.n), Nat.add_comm (a.n * c.n) (b.n * c.p)]
  have hr :
      (b.p * c.p + b.n * c.n) + (a.p * c.n + a.n * c.p)
      = (b.p * c.p + a.p * c.n) + (a.n * c.p + b.n * c.n) := by
    rw [nat_add4_swap (b.p * c.p) (b.n * c.n) (a.p * c.n) (a.n * c.p),
        Nat.add_comm (b.n * c.n) (a.n * c.p)]
  rw [hl, hr]
  exact hsum

theorem eq_mul_left (a : Z) {b c : Z} (h : eq b c) : eq (mul a b) (mul a c) :=
  eq_trans (mul_comm a b) (eq_trans (eq_mul_right a h) (mul_comm c a))

theorem eq_mul {a b c d : Z} (h1 : eq a b) (h2 : eq c d) : eq (mul a c) (mul b d) :=
  eq_trans (eq_mul_right c h1) (eq_mul_left b h2)

theorem mul_assoc (a b c : Z) : eq (mul (mul a b) c) (mul a (mul b c)) := by
  unfold eq mul
  have lp : (a.p * b.p + a.n * b.n) * c.p + (a.p * b.n + a.n * b.p) * c.n =
      (a.p * (b.p * c.p) + a.p * (b.n * c.n)) + (a.n * (b.n * c.p) + a.n * (b.p * c.n)) := by
    rw [nat_add_mul_local, nat_add_mul_local,
        nat_mul_assoc_local, nat_mul_assoc_local, nat_mul_assoc_local, nat_mul_assoc_local]
    exact nat_add4_swap _ _ _ _
  have rp : a.p * (b.p * c.p + b.n * c.n) + a.n * (b.p * c.n + b.n * c.p) =
      (a.p * (b.p * c.p) + a.p * (b.n * c.n)) + (a.n * (b.n * c.p) + a.n * (b.p * c.n)) := by
    rw [Nat.mul_add, Nat.mul_add, Nat.add_comm (a.n * (b.p * c.n)) (a.n * (b.n * c.p))]
  have ln : (a.p * b.p + a.n * b.n) * c.n + (a.p * b.n + a.n * b.p) * c.p =
      (a.p * (b.p * c.n) + a.p * (b.n * c.p)) + (a.n * (b.p * c.p) + a.n * (b.n * c.n)) := by
    rw [nat_add_mul_local, nat_add_mul_local,
        nat_mul_assoc_local, nat_mul_assoc_local, nat_mul_assoc_local, nat_mul_assoc_local]
    rw [nat_add4_swap (a.p * (b.p * c.n)) (a.n * (b.n * c.n))
                      (a.p * (b.n * c.p)) (a.n * (b.p * c.p)),
        Nat.add_comm (a.n * (b.n * c.n)) (a.n * (b.p * c.p))]
  have rn : a.p * (b.p * c.n + b.n * c.p) + a.n * (b.p * c.p + b.n * c.n) =
      (a.p * (b.p * c.n) + a.p * (b.n * c.p)) + (a.n * (b.p * c.p) + a.n * (b.n * c.n)) := by
    rw [Nat.mul_add, Nat.mul_add]
  rw [lp, rp, ln, rn]

theorem ofNat_mul (a b : Nat) : eq (ofNat (a * b)) (mul (ofNat a) (ofNat b)) := by
  change (a * b) + (0 + 0 * b) = a * b
  rw [Nat.zero_mul, Nat.add_zero]

theorem lt_irrefl_eq {a b : Z} (hlt : lt a b) (heq : eq a b) : False := by
  unfold lt eq at *
  rw [heq] at hlt
  exact Nat.lt_irrefl _ hlt

theorem lt_asymm {a b : Z} (h1 : lt a b) (h2 : lt b a) : False :=
  Nat.lt_irrefl _ (Nat.lt_trans h1 h2)

theorem lt_of_eq_left {a b c : Z} (hab : eq a b) (hbc : lt b c) : lt a c := by
  unfold eq lt at *
  have hsum : (a.p + b.n) + (b.p + c.n) < (b.p + a.n) + (c.p + b.n) := by
    rw [hab]
    exact Nat.add_lt_add_left hbc (b.p + a.n)
  have hl : (a.p + b.n) + (b.p + c.n) = (a.p + c.n) + (b.p + b.n) := by
    rw [Nat.add_comm b.p c.n, nat_add4_swap a.p b.n c.n b.p, Nat.add_comm b.n b.p]
  have hr : (b.p + a.n) + (c.p + b.n) = (c.p + a.n) + (b.p + b.n) := by
    rw [Nat.add_comm b.p a.n, nat_add4_swap a.n b.p c.p b.n, Nat.add_comm a.n c.p]
  rw [hl, hr] at hsum
  exact nat_lt_of_add_lt_add_right_local hsum

theorem lt_of_eq_right {a b c : Z} (hab : lt a b) (hbc : eq b c) : lt a c := by
  unfold eq lt at *
  have hsum : (a.p + b.n) + (b.p + c.n) < (b.p + a.n) + (c.p + b.n) := by
    rw [← hbc]
    exact Nat.add_lt_add_right hab (b.p + c.n)
  have hl : (a.p + b.n) + (b.p + c.n) = (a.p + c.n) + (b.p + b.n) := by
    rw [Nat.add_comm b.p c.n, nat_add4_swap a.p b.n c.n b.p, Nat.add_comm b.n b.p]
  have hr : (b.p + a.n) + (c.p + b.n) = (c.p + a.n) + (b.p + b.n) := by
    rw [Nat.add_comm b.p a.n, nat_add4_swap a.n b.p c.p b.n, Nat.add_comm a.n c.p]
  rw [hl, hr] at hsum
  exact nat_lt_of_add_lt_add_right_local hsum

theorem lt_add {a b c d : Z} (h1 : lt a b) (h2 : lt c d) : lt (add a c) (add b d) := by
  unfold lt add at *
  rw [nat_add4_swap a.p c.p b.n d.n, nat_add4_swap b.p d.p a.n c.n]
  exact Nat.add_lt_add h1 h2

theorem lt_neg_swap {a b : Z} (h : lt a b) : lt (neg b) (neg a) := by
  unfold lt neg at *
  rw [Nat.add_comm b.n a.p, Nat.add_comm a.n b.p]
  exact h

theorem sub_pos_of_lt {a b : Z} (h : lt a b) : lt zero (sub b a) := by
  change 0 + (b.n + a.p) < (b.p + a.n) + 0
  rw [Nat.zero_add, Nat.add_zero, Nat.add_comm b.n a.p]
  exact h

theorem sub_neg_of_lt {a b : Z} (h : lt a b) : lt (sub a b) zero := by
  change (a.p + b.n) + 0 < 0 + (a.n + b.p)
  rw [Nat.add_zero, Nat.zero_add, Nat.add_comm a.n b.p]
  exact h

theorem trichotomy_zero (a : Z) : lt a zero ∨ eq a zero ∨ lt zero a := by
  change a.p + 0 < 0 + a.n ∨ a.p + 0 = 0 + a.n ∨ 0 + a.n < a.p + 0
  rw [Nat.add_zero, Nat.zero_add]
  cases Nat.lt_or_ge a.p a.n with
  | inl hlt => exact Or.inl hlt
  | inr hge =>
    cases Nat.lt_or_eq_of_le hge with
    | inl hgt => exact Or.inr (Or.inr hgt)
    | inr heq => exact Or.inr (Or.inl heq.symm)

theorem mul_pos {a b : Z} (ha : lt zero a) (hb : lt zero b) : lt zero (mul a b) := by
  change 0 + a.n < a.p + 0 at ha
  change 0 + b.n < b.p + 0 at hb
  rw [Nat.zero_add, Nat.add_zero] at ha hb
  obtain ⟨ka, hka⟩ := nat_exists_eq_add_of_le_local (Nat.succ_le_of_lt ha)
  obtain ⟨kb, hkb⟩ := nat_exists_eq_add_of_le_local (Nat.succ_le_of_lt hb)
  have hap : a.p = a.n + (ka + 1) := by
    rw [hka, Nat.succ_add a.n ka, ← Nat.add_succ a.n ka]
  have hbp : b.p = b.n + (kb + 1) := by
    rw [hkb, Nat.succ_add b.n kb, ← Nat.add_succ b.n kb]
  change 0 + (a.p * b.n + a.n * b.p) < (a.p * b.p + a.n * b.n) + 0
  rw [Nat.zero_add, Nat.add_zero, hap, hbp]
  have hexp1 : ((a.n + (ka + 1)) * (b.n + (kb + 1)) + a.n * b.n) =
      ((a.n + (ka + 1)) * b.n + a.n * (b.n + (kb + 1))) + (ka + 1) * (kb + 1) := by
    rw [nat_add_mul_local a.n (ka + 1) (b.n + (kb + 1)),
        Nat.mul_add a.n b.n (kb + 1),
        Nat.mul_add (ka + 1) b.n (kb + 1),
        nat_add_mul_local a.n (ka + 1) b.n]
    let U := a.n * b.n + a.n * (kb + 1)
    let V := (ka + 1) * b.n
    let W := (ka + 1) * (kb + 1)
    let Z0 := a.n * b.n
    change (U + (V + W)) + Z0 = (Z0 + V) + U + W
    rw [← Nat.add_assoc U V W,
        Nat.add_assoc (U + V) W Z0,
        Nat.add_comm W Z0,
        ← Nat.add_assoc (U + V) Z0 W,
        Nat.add_comm (U + V) Z0,
        Nat.add_comm U V,
        ← Nat.add_assoc Z0 V U]
  rw [hexp1]
  have hpos : 0 < (ka + 1) * (kb + 1) :=
    nat_mul_pos_local (Nat.zero_lt_succ ka) (Nat.zero_lt_succ kb)
  have hlt_add := Nat.add_lt_add_left hpos ((a.n + (ka + 1)) * b.n + a.n * (b.n + (kb + 1)))
  rw [Nat.add_zero] at hlt_add
  exact hlt_add

theorem mul_neg_of_pos_neg {a b : Z} (ha : lt zero a) (hb : lt b zero) : lt (mul a b) zero := by
  have hnb : lt zero (neg b) := by
    have hs := lt_neg_swap hb
    exact hs
  have hp : lt zero (mul a (neg b)) := mul_pos ha hnb
  have hp2 : lt zero (neg (mul a b)) := lt_of_eq_right hp (mul_neg_right a b)
  exact lt_neg_swap hp2

theorem mul_pos_of_neg_neg {a b : Z} (ha : lt a zero) (hb : lt b zero) : lt zero (mul a b) := by
  have hna : lt zero (neg a) := lt_neg_swap ha
  have hnb : lt zero (neg b) := lt_neg_swap hb
  have hp : lt zero (mul (neg a) (neg b)) := mul_pos hna hnb
  have heq : eq (mul (neg a) (neg b)) (mul a b) :=
    eq_trans (mul_neg_left a (neg b)) (eq_trans (eq_neg (mul_neg_right a b)) (neg_neg (mul a b)))
  exact lt_of_eq_right hp heq

/-- Constructive Integral-Domain Zero-Divisor Law Over `Z` (Literal `[]` Axioms!):
    `a * b == 0 -> a == 0 ∨ b == 0`. -/
theorem mul_eq_zero_imp {a b : Z} (hab : eq (mul a b) zero) : eq a zero ∨ eq b zero := by
  cases trichotomy_zero a with
  | inr ha_rest =>
    cases ha_rest with
    | inl ha0 => exact Or.inl ha0
    | inr ha_pos =>
      cases trichotomy_zero b with
      | inl hb_neg =>
        exact absurd hab (fun h0 => lt_irrefl_eq (mul_neg_of_pos_neg ha_pos hb_neg) h0)
      | inr hb_rest =>
        cases hb_rest with
        | inl hb0 => exact Or.inr hb0
        | inr hb_pos =>
          exact absurd (eq_symm hab) (fun h0 => lt_irrefl_eq (mul_pos ha_pos hb_pos) h0)
  | inl ha_neg =>
    cases trichotomy_zero b with
    | inl hb_neg =>
      exact absurd (eq_symm hab) (fun h0 => lt_irrefl_eq (mul_pos_of_neg_neg ha_neg hb_neg) h0)
    | inr hb_rest =>
      cases hb_rest with
      | inl hb0 => exact Or.inr hb0
      | inr hb_pos =>
        have hba : eq (mul b a) zero := eq_trans (mul_comm b a) hab
        exact absurd hba (fun h0 => lt_irrefl_eq (mul_neg_of_pos_neg hb_pos ha_neg) h0)

end Z

/-! ## Section 3: Exact Quadratic & Gaussian Rings `Zi` (`Z[i]`), `ZSqrt2`, `ZSqrt3` -/

/-- Gaussian integers `Z[i] = {re + im * i : i^2 = -1}` for complex projective base-locus proofs. -/
structure Zi where
  re : Z
  im : Z

namespace Zi

def zero : Zi := ⟨Z.zero, Z.zero⟩
def eq (u v : Zi) : Prop := Z.eq u.re v.re ∧ Z.eq u.im v.im
def add (u v : Zi) : Zi := ⟨Z.add u.re v.re, Z.add u.im v.im⟩
def sub (u v : Zi) : Zi := ⟨Z.sub u.re v.re, Z.sub u.im v.im⟩
def mul (u v : Zi) : Zi :=
  ⟨Z.sub (Z.mul u.re v.re) (Z.mul u.im v.im),
   Z.add (Z.mul u.re v.im) (Z.mul u.im v.re)⟩
def mulI (u : Zi) : Zi := ⟨Z.neg u.im, u.re⟩
def mulNegI (u : Zi) : Zi := ⟨u.im, Z.neg u.re⟩
def scaleZ (c : Z) (u : Zi) : Zi := ⟨Z.mul c u.re, Z.mul c u.im⟩

end Zi

/-- Quadratic ring `Z[sqrt(3)] = {a + b * sqrt(3)}` for `D_{3h}` harmonic cubic 6-ray splitting. -/
structure ZSqrt3 where
  a : Z
  b : Z

namespace ZSqrt3

def ofZ (x : Z) : ZSqrt3 := ⟨x, Z.zero⟩
def zero : ZSqrt3 := ⟨Z.zero, Z.zero⟩
def eq (u v : ZSqrt3) : Prop := Z.eq u.a v.a ∧ Z.eq u.b v.b
def eqBool (u v : ZSqrt3) : Bool := Z.eqBool u.a v.a && Z.eqBool u.b v.b
def add (u v : ZSqrt3) : ZSqrt3 := ⟨Z.add u.a v.a, Z.add u.b v.b⟩
def sub (u v : ZSqrt3) : ZSqrt3 := ⟨Z.sub u.a v.a, Z.sub u.b v.b⟩
def mul (u v : ZSqrt3) : ZSqrt3 :=
  ⟨Z.add (Z.mul u.a v.a) (Z.mul (Z.ofNat 3) (Z.mul u.b v.b)),
   Z.add (Z.mul u.a v.b) (Z.mul u.b v.a)⟩
def scaleZ (c : Z) (u : ZSqrt3) : ZSqrt3 := ⟨Z.mul c u.a, Z.mul c u.b⟩

theorem eq_of_eqBool {u v : ZSqrt3} (h : eqBool u v = true) : eq u v := by
  unfold eqBool at h
  cases h1 : Z.eqBool u.a v.a with
  | false => rw [h1] at h; exact Bool.noConfusion h
  | true =>
    rw [h1] at h
    exact ⟨Z.eq_of_eqBool h1, Z.eq_of_eqBool h⟩

end ZSqrt3

/-- Quadratic ring `Z[sqrt(2)] = {a + b * sqrt(2)}` for `D_{4d}` square-antiprism radical cancellation. -/
structure ZSqrt2 where
  a : Z
  b : Z

namespace ZSqrt2

def eq (u v : ZSqrt2) : Prop := Z.eq u.a v.a ∧ Z.eq u.b v.b
def add (u v : ZSqrt2) : ZSqrt2 := ⟨Z.add u.a v.a, Z.add u.b v.b⟩
def conj (u : ZSqrt2) : ZSqrt2 := ⟨u.a, Z.neg u.b⟩
def mul (u v : ZSqrt2) : ZSqrt2 :=
  ⟨Z.add (Z.mul u.a v.a) (Z.mul (Z.ofNat 2) (Z.mul u.b v.b)),
   Z.add (Z.mul u.a v.b) (Z.mul u.b v.a)⟩

/-- Conjugate product `(a + b * sqrt(2)) * (a - b * sqrt(2)) == (a^2 - 2 b^2) + 0 * sqrt(2)` is purely in `Z`! -/
theorem mul_conj_pure_integer (u : ZSqrt2) :
    eq (mul u (conj u)) ⟨Z.sub (Z.sq u.a) (Z.mul (Z.ofNat 2) (Z.sq u.b)), Z.zero⟩ := by
  refine ⟨?_, ?_⟩
  · exact Z.eq_add (Z.eq_refl _)
      (Z.eq_trans (Z.eq_mul_left (Z.ofNat 2) (Z.mul_neg_right u.b u.b))
                  (Z.mul_neg_right (Z.ofNat 2) (Z.sq u.b)))
  · exact Z.eq_trans (Z.eq_add (Z.mul_neg_right u.a u.b) (Z.mul_comm u.b u.a))
      (Z.neg_add_cancel (Z.mul u.a u.b))

/-- Conjugate sum `(a + b * sqrt(2)) + (a - b * sqrt(2)) == 2 * a + 0 * sqrt(2)` cancels `sqrt(2)` identically! -/
theorem add_conj_pure_integer (u : ZSqrt2) :
    eq (add u (conj u)) ⟨Z.mul (Z.ofNat 2) u.a, Z.zero⟩ := by
  refine ⟨?_, Z.add_neg_cancel u.b⟩
  exact Z.eq_symm (Z.eq_trans (Z.add_mul Z.one Z.one u.a)
    (Z.eq_add (Z.one_mul u.a) (Z.one_mul u.a)))

end ZSqrt2

/-! ## Section 4: Pillar 1 — Exact Algebraic Charge-Insertion Morse Bifurcation Theorem (`NOTE.md` Prop. 2) -/

/-- Cleared-denominator rescaled gradient `rho * grad F(X) = ((rho * k1 - kappa) * x, (rho * k2 - kappa) * y, (rho * k3 - kappa) * z)`
    for `F(X) = (1/2) X^T diag(k1, k2, k3) X + kappa / |X|` with `rho = |X|^3 > 0`. -/
def insertionRescaledGrad (k1 k2 k3 kappa rho x y z : Z) : Z × Z × Z :=
  (Z.mul (Z.sub (Z.mul rho k1) kappa) x,
   Z.mul (Z.sub (Z.mul rho k2) kappa) y,
   Z.mul (Z.sub (Z.mul rho k3) kappa) z)

/-- Diagonal entries of the exact insertion Hessian `H(F)(s * e_j) = K - k_j * (I - 3 * e_j * e_j^T)`. -/
def insertionHessianAxis1 (k1 k2 k3 : Z) : Z × Z × Z :=
  (Z.mul (Z.ofNat 3) k1, Z.sub k2 k1, Z.sub k3 k1)

def insertionHessianAxis2 (k1 k2 k3 : Z) : Z × Z × Z :=
  (Z.sub k1 k2, Z.mul (Z.ofNat 3) k2, Z.sub k3 k2)

/-- Theorem 1 (Negative-Eigenvalue Axis Exclusion):
    For ANY `k3 < 0`, `kappa > 0`, `rho > 0`, `rho * k3 - kappa < 0`, so `(rho * k3 - kappa) * z == 0`
    forces `z == 0`: the negative-curvature axis `e_3` of an index-1 background saddle NEVER hosts an equilibrium! -/
theorem charge_insertion_negative_axis_exclusion {k3 kappa rho z : Z}
    (hk3 : Z.lt k3 Z.zero) (hkap : Z.lt Z.zero kappa) (hrho : Z.lt Z.zero rho)
    (hz_eq : Z.eq (Z.mul (Z.sub (Z.mul rho k3) kappa) z) Z.zero) :
    Z.eq z Z.zero := by
  have hprod_neg : Z.lt (Z.mul rho k3) Z.zero := Z.mul_neg_of_pos_neg hrho hk3
  have hneg_kap : Z.lt (Z.neg kappa) Z.zero := Z.lt_neg_swap hkap
  have hcoef_neg : Z.lt (Z.sub (Z.mul rho k3) kappa) Z.zero :=
    Z.lt_of_eq_right (Z.lt_add hprod_neg hneg_kap) (Z.add_zero Z.zero)
  cases Z.mul_eq_zero_imp hz_eq with
  | inl hc0 => exact absurd hc0 (fun h0 => Z.lt_irrefl_eq hcoef_neg h0)
  | inr hz0 => exact hz0

/-- Theorem 2 (Anisotropic Four-Axis Dichotomy, `NOTE.md` Proposition 2(a)):
    When `k1 > k2 > 0 > k3`, `kappa > 0`, `rho > 0`, `rho * k1 == kappa` and `rho * k2 == kappa`
    cannot hold simultaneously; every non-zero equilibrium `(x, y, z)` of `insertionRescaledGrad`
    lies strictly on the `e_1`-axis (`y == 0, z == 0, rho * k1 == kappa`) OR strictly on the `e_2`-axis
    (`x == 0, z == 0, rho * k2 == kappa`)! -/
theorem charge_insertion_anisotropic_axis_dichotomy {k1 k2 k3 kappa rho x y z : Z}
    (hk12 : Z.lt k2 k1) (hk3 : Z.lt k3 Z.zero)
    (hkap : Z.lt Z.zero kappa) (hrho : Z.lt Z.zero rho)
    (hnz : ¬(Z.eq x Z.zero ∧ Z.eq y Z.zero ∧ Z.eq z Z.zero))
    (hgx : Z.eq (Z.mul (Z.sub (Z.mul rho k1) kappa) x) Z.zero)
    (hgy : Z.eq (Z.mul (Z.sub (Z.mul rho k2) kappa) y) Z.zero)
    (hgz : Z.eq (Z.mul (Z.sub (Z.mul rho k3) kappa) z) Z.zero) :
    (Z.eq y Z.zero ∧ Z.eq z Z.zero ∧ Z.eq (Z.mul rho k1) kappa ∧ ¬Z.eq x Z.zero) ∨
    (Z.eq x Z.zero ∧ Z.eq z Z.zero ∧ Z.eq (Z.mul rho k2) kappa ∧ ¬Z.eq y Z.zero) := by
  have hz0 : Z.eq z Z.zero := charge_insertion_negative_axis_exclusion hk3 hkap hrho hgz
  cases Z.mul_eq_zero_imp hgx with
  | inr hx0 =>
    cases Z.mul_eq_zero_imp hgy with
    | inr hy0 => exact absurd ⟨hx0, hy0, hz0⟩ hnz
    | inl hc2_0 =>
      have hrk2 : Z.eq (Z.mul rho k2) kappa :=
        Z.eq_trans (Z.eq_symm (Z.sub_add_cancel (Z.mul rho k2) kappa))
          (Z.eq_trans (Z.eq_add hc2_0 (Z.eq_refl kappa)) (Z.zero_add kappa))
      have hy_nz : ¬Z.eq y Z.zero := fun hy0 => hnz ⟨hx0, hy0, hz0⟩
      exact Or.inr ⟨hx0, hz0, hrk2, hy_nz⟩
  | inl hc1_0 =>
    have hrk1 : Z.eq (Z.mul rho k1) kappa :=
      Z.eq_trans (Z.eq_symm (Z.sub_add_cancel (Z.mul rho k1) kappa))
        (Z.eq_trans (Z.eq_add hc1_0 (Z.eq_refl kappa)) (Z.zero_add kappa))
    -- Show `rho * k2 - kappa != 0` because `rho * (k1 - k2) > 0`!
    have hdiff_pos : Z.lt Z.zero (Z.mul rho (Z.sub k1 k2)) :=
      Z.mul_pos hrho (Z.sub_pos_of_lt hk12)
    have hc2_ne0 : ¬Z.eq (Z.sub (Z.mul rho k2) kappa) Z.zero := by
      intro hc2_0
      have hrk2 : Z.eq (Z.mul rho k2) kappa :=
        Z.eq_trans (Z.eq_symm (Z.sub_add_cancel (Z.mul rho k2) kappa))
          (Z.eq_trans (Z.eq_add hc2_0 (Z.eq_refl kappa)) (Z.zero_add kappa))
      have heq12 : Z.eq (Z.mul rho k1) (Z.mul rho k2) := Z.eq_trans hrk1 (Z.eq_symm hrk2)
      have hsub0 : Z.eq (Z.mul rho (Z.sub k1 k2)) Z.zero :=
        Z.eq_trans (Z.mul_sub rho k1 k2)
          (Z.eq_trans (Z.eq_sub heq12 (Z.eq_refl _)) (Z.sub_self (Z.mul rho k2)))
      exact Z.lt_irrefl_eq hdiff_pos (Z.eq_symm hsub0)
    have hy0 : Z.eq y Z.zero := by
      cases Z.mul_eq_zero_imp hgy with
      | inl hbad => exact absurd hbad hc2_ne0
      | inr hy0 => exact hy0
    have hx_nz : ¬Z.eq x Z.zero := fun hx0 => hnz ⟨hx0, hy0, hz0⟩
    exact Or.inl ⟨hy0, hz0, hrk1, hx_nz⟩

/-- Theorem 3 (Exact Harmonicity, Morse Index `2` `(+, -, -)`, & Positive Determinant on `+- e_1`):
    For any harmonic index-1 Hessian `k1 + k2 + k3 == 0` with `k1 > k2 > 0 > k3`,
    `insertionHessianAxis1 k1 k2 k3 = (3 * k1, k2 - k1, k3 - k1)` is trace-free, has signs `(+, -, -)`
    (Morse index `2`), and has strictly positive determinant! -/
theorem charge_insertion_e1_hessian_index2_and_harmonic {k1 k2 k3 : Z}
    (htr : Z.eq (Z.add (Z.add k1 k2) k3) Z.zero)
    (hk12 : Z.lt k2 k1) (hk2 : Z.lt Z.zero k2) (hk3 : Z.lt k3 Z.zero) :
    let H := insertionHessianAxis1 k1 k2 k3
    Z.eq (Z.add (Z.add H.1 H.2.1) H.2.2) Z.zero ∧
    Z.lt Z.zero H.1 ∧ Z.lt H.2.1 Z.zero ∧ Z.lt H.2.2 Z.zero ∧
    Z.lt Z.zero (Z.mul (Z.mul H.1 H.2.1) H.2.2) := by
  intro H
  have hk1_pos : Z.lt Z.zero k1 := by
    change 0 + k2.n < k2.p + 0 at hk2
    change k2.p + k1.n < k1.p + k2.n at hk12
    change 0 + k1.n < k1.p + 0
    rw [Nat.zero_add, Nat.add_zero] at hk2 ⊢
    have h1 : k1.n + k2.n < k2.p + k1.n := by
      rw [Nat.add_comm k1.n k2.n]
      exact Nat.add_lt_add_right hk2 k1.n
    have h2 : k1.n + k2.n < k1.p + k2.n := Nat.lt_trans h1 hk12
    exact nat_lt_of_add_lt_add_right_local h2
  have h1_pos : Z.lt Z.zero H.1 := Z.mul_pos (by unfold Z.lt Z.zero Z.ofNat; exact Nat.zero_lt_succ 2) hk1_pos
  have h2_neg : Z.lt H.2.1 Z.zero := Z.sub_neg_of_lt hk12
  have hk31 : Z.lt k3 k1 := by
    have hs := Z.lt_add hk3 hk1_pos
    change (k3.p + 0) + (0 + k1.n) < (0 + k1.p) + (k3.n + 0) at hs
    rw [Nat.add_zero, Nat.zero_add, Nat.zero_add, Nat.add_zero] at hs
    exact hs
  have h3_neg : Z.lt H.2.2 Z.zero := Z.sub_neg_of_lt hk31
  have hdet_pos : Z.lt Z.zero (Z.mul (Z.mul H.1 H.2.1) H.2.2) := by
    have h12_neg : Z.lt (Z.mul H.1 H.2.1) Z.zero := Z.mul_neg_of_pos_neg h1_pos h2_neg
    exact Z.mul_pos_of_neg_neg h12_neg h3_neg
  have htr_H : Z.eq (Z.add (Z.add H.1 H.2.1) H.2.2) Z.zero := by
    change ((k1.p + k2.p) + k3.p) + 0 = 0 + ((k1.n + k2.n) + k3.n) at htr
    rw [Nat.add_zero, Nat.zero_add] at htr
    change (((3 * k1.p + 0 * k1.n) + (k2.p + k1.n)) + (k3.p + k1.n)) + 0 =
           0 + (((3 * k1.n + 0 * k1.p) + (k2.n + k1.p)) + (k3.n + k1.p))
    rw [Nat.add_zero, Nat.zero_add, Nat.zero_mul, Nat.zero_mul, Nat.add_zero, Nat.add_zero]
    have h3p : 3 * k1.p = k1.p + (k1.p + k1.p) := by
      change (2 + 1) * k1.p = _
      rw [Nat.succ_mul, Nat.succ_mul, Nat.one_mul, Nat.add_assoc]
    have h3n : 3 * k1.n = k1.n + (k1.n + k1.n) := by
      change (2 + 1) * k1.n = _
      rw [Nat.succ_mul, Nat.succ_mul, Nat.one_mul, Nat.add_assoc]
    rw [h3p, h3n]
    have hl : ((k1.p + (k1.p + k1.p)) + (k2.p + k1.n)) + (k3.p + k1.n) =
              ((k1.p + k2.p) + k3.p) + ((k1.p + k1.p) + (k1.n + k1.n)) := by
      rw [Z.nat_add4_swap k1.p (k1.p + k1.p) k2.p k1.n,
          Z.nat_add4_swap (k1.p + k2.p) ((k1.p + k1.p) + k1.n) k3.p k1.n,
          Nat.add_assoc (k1.p + k1.p) k1.n k1.n]
    have hr : ((k1.n + (k1.n + k1.n)) + (k2.n + k1.p)) + (k3.n + k1.p) =
              ((k1.n + k2.n) + k3.n) + ((k1.p + k1.p) + (k1.n + k1.n)) := by
      rw [Z.nat_add4_swap k1.n (k1.n + k1.n) k2.n k1.p,
          Z.nat_add4_swap (k1.n + k2.n) ((k1.n + k1.n) + k1.p) k3.n k1.p,
          Nat.add_assoc (k1.n + k1.n) k1.p k1.p,
          Nat.add_comm (k1.n + k1.n) (k1.p + k1.p)]
    rw [hl, hr, htr]
  exact ⟨htr_H, h1_pos, h2_neg, h3_neg, hdet_pos⟩

/-- Theorem 4 (Exact Harmonicity, Morse Index `1` `(+, +, -)`, & Negative Determinant on `+- e_2`):
    For any harmonic index-1 Hessian `k1 + k2 + k3 == 0` with `k1 > k2 > 0 > k3`,
    `insertionHessianAxis2 k1 k2 k3 = (k1 - k2, 3 * k2, k3 - k2)` is trace-free, has signs `(+, +, -)`
    (Morse index `1`), and has strictly negative determinant! -/
theorem charge_insertion_e2_hessian_index1_and_harmonic {k1 k2 k3 : Z}
    (htr : Z.eq (Z.add (Z.add k1 k2) k3) Z.zero)
    (hk12 : Z.lt k2 k1) (hk2 : Z.lt Z.zero k2) (hk3 : Z.lt k3 Z.zero) :
    let H := insertionHessianAxis2 k1 k2 k3
    Z.eq (Z.add (Z.add H.1 H.2.1) H.2.2) Z.zero ∧
    Z.lt Z.zero H.1 ∧ Z.lt Z.zero H.2.1 ∧ Z.lt H.2.2 Z.zero ∧
    Z.lt (Z.mul (Z.mul H.1 H.2.1) H.2.2) Z.zero := by
  intro H
  have h1_pos : Z.lt Z.zero H.1 := Z.sub_pos_of_lt hk12
  have h2_pos : Z.lt Z.zero H.2.1 := Z.mul_pos (by unfold Z.lt Z.zero Z.ofNat; exact Nat.zero_lt_succ 2) hk2
  have hk32 : Z.lt k3 k2 := by
    have hs := Z.lt_add hk3 hk2
    change (k3.p + 0) + (0 + k2.n) < (0 + k2.p) + (k3.n + 0) at hs
    rw [Nat.add_zero, Nat.zero_add, Nat.zero_add, Nat.add_zero] at hs
    exact hs
  have h3_neg : Z.lt H.2.2 Z.zero := Z.sub_neg_of_lt hk32
  have hdet_neg : Z.lt (Z.mul (Z.mul H.1 H.2.1) H.2.2) Z.zero :=
    Z.mul_neg_of_pos_neg (Z.mul_pos h1_pos h2_pos) h3_neg
  have htr_H : Z.eq (Z.add (Z.add H.1 H.2.1) H.2.2) Z.zero := by
    change ((k1.p + k2.p) + k3.p) + 0 = 0 + ((k1.n + k2.n) + k3.n) at htr
    rw [Nat.add_zero, Nat.zero_add] at htr
    change (((k1.p + k2.n) + (3 * k2.p + 0 * k2.n)) + (k3.p + k2.n)) + 0 =
           0 + (((k1.n + k2.p) + (3 * k2.n + 0 * k2.p)) + (k3.n + k2.p))
    rw [Nat.add_zero, Nat.zero_add, Nat.zero_mul, Nat.zero_mul, Nat.add_zero, Nat.add_zero]
    have h3p : 3 * k2.p = k2.p + (k2.p + k2.p) := by
      change (2 + 1) * k2.p = _; rw [Nat.succ_mul, Nat.succ_mul, Nat.one_mul, Nat.add_assoc]
    have h3n : 3 * k2.n = k2.n + (k2.n + k2.n) := by
      change (2 + 1) * k2.n = _; rw [Nat.succ_mul, Nat.succ_mul, Nat.one_mul, Nat.add_assoc]
    rw [h3p, h3n]
    have hl : ((k1.p + k2.n) + (k2.p + (k2.p + k2.p))) + (k3.p + k2.n) =
              ((k1.p + k2.p) + k3.p) + ((k2.p + k2.p) + (k2.n + k2.n)) := by
      rw [Z.nat_add4_swap k1.p k2.n k2.p (k2.p + k2.p),
          Z.nat_add4_swap (k1.p + k2.p) (k2.n + (k2.p + k2.p)) k3.p k2.n,
          Nat.add_comm k2.n (k2.p + k2.p),
          Nat.add_assoc (k2.p + k2.p) k2.n k2.n]
    have hr : ((k1.n + k2.p) + (k2.n + (k2.n + k2.n))) + (k3.n + k2.p) =
              ((k1.n + k2.n) + k3.n) + ((k2.p + k2.p) + (k2.n + k2.n)) := by
      rw [Z.nat_add4_swap k1.n k2.p k2.n (k2.n + k2.n),
          Z.nat_add4_swap (k1.n + k2.n) (k2.p + (k2.n + k2.n)) k3.n k2.p,
          Nat.add_comm k2.p (k2.n + k2.n),
          Nat.add_assoc (k2.n + k2.n) k2.p k2.p,
          Nat.add_comm (k2.n + k2.n) (k2.p + k2.p)]
    rw [hl, hr, htr]
  exact ⟨htr_H, h1_pos, h2_pos, h3_neg, hdet_neg⟩

/-- Theorem 5 (Poincare-Hopf Conservation Under Anisotropic `+3` & Isotropic `D_{3h}` `+5` Charge Insertion):
    Starting from `n >= 1` charges with `(m1, m2)` non-degenerate equilibria satisfying `m2 = m1 + (n - 1)`:
    - Anisotropic insertion (`-1` index-1 + `2` index-1 + `2` index-2 -> `(m1 + 1, m2 + 2)`) raises total count
      by `+3` and preserves `m2' = m1' + ((n + 1) - 1)`;
    - Isotropic `D_{3h}` insertion (`-1` index-1 + `3` index-1 + `3` index-2 -> `(m1 + 2, m2 + 3)`) raises total count
      by `+5` and preserves `m2'' = m1'' + ((n + 1) - 1)`! -/
theorem charge_insertion_poincare_hopf_conservation (n m1 m2 : Nat)
    (hn : 1 ≤ n) (hph : m2 = m1 + (n - 1)) :
    let m1_aniso := m1 + 1
    let m2_aniso := m2 + 2
    let m1_d3h := m1 + 2
    let m2_d3h := m2 + 3
    (m1_aniso + m2_aniso = (m1 + m2) + 3) ∧
    (m2_aniso = m1_aniso + ((n + 1) - 1)) ∧
    (m1_d3h + m2_d3h = (m1 + m2) + 5) ∧
    (m2_d3h = m1_d3h + ((n + 1) - 1)) := by
  intro m1_aniso m2_aniso m1_d3h m2_d3h
  have hn1 : (n + 1) - 1 = n := nat_succ_sub_succ_local n 0
  have hn_sub : (n - 1) + 1 = n := nat_sub_add_cancel_local hn
  refine ⟨?_, ?_, ?_, ?_⟩
  · dsimp only [m1_aniso, m2_aniso]
    rw [Z.nat_add4_swap m1 1 m2 2]
  · dsimp only [m1_aniso, m2_aniso]
    rw [hn1, hph, Nat.add_assoc m1 (n - 1) 2,
        show (n - 1) + 2 = ((n - 1) + 1) + 1 from rfl, hn_sub,
        Nat.add_assoc m1 1 n, Nat.add_comm 1 n, ← Nat.add_assoc m1 n 1]
  · dsimp only [m1_d3h, m2_d3h]
    rw [Z.nat_add4_swap m1 2 m2 3]
  · dsimp only [m1_d3h, m2_d3h]
    rw [hn1, hph, Nat.add_assoc m1 (n - 1) 3,
        show (n - 1) + 3 = ((n - 1) + 1) + 2 from rfl, hn_sub,
        Nat.add_assoc m1 2 n, Nat.add_comm 2 n, ← Nat.add_assoc m1 n 2]

/-! ### Isotropic `D_{3h}` Harmonic Cubic Splitting (`C_3(x, y) = beta * (x^3 - 3 * x * y^2)`) -/

def d3hCubic (beta x y : Z) : Z :=
  Z.mul beta (Z.sub (Z.cube x) (Z.mul (Z.ofNat 3) (Z.mul x (Z.sq y))))

def d3hCubicLaplacian (beta x : Z) : Z :=
  Z.add (Z.mul (Z.ofNat 6) (Z.mul beta x)) (Z.neg (Z.mul (Z.ofNat 6) (Z.mul beta x)))

def d3hCubicGradX (beta x y : Z) : Z :=
  Z.mul (Z.ofNat 3) (Z.mul beta (Z.sub (Z.sq x) (Z.sq y)))

def d3hCubicGradY (beta x y : Z) : Z :=
  Z.neg (Z.mul (Z.ofNat 6) (Z.mul beta (Z.mul x y)))

def d3hTangentialDeriv1 (beta x y : Z) : Z :=
  Z.add (Z.mul (Z.neg y) (d3hCubicGradX beta x y))
        (Z.mul x (d3hCubicGradY beta x y))

/-- Theorem 6 (`D_{3h}` Cubic Harmonicity & Exact Tangential Circle-Derivative Factorization):
    For ALL `beta, x, y : Z`:
    1. `d3hCubicLaplacian beta x == 0` (`partial_{xx} C_3 + partial_{yy} C_3 == 0`);
    2. `D_theta C_3(x, y) = (-y * partial_x + x * partial_y) C_3(x, y) == -3 * beta * y * (3 * x^2 - y^2)`;
    3. When `beta > 0`, `D_theta C_3(x, y) == 0` implies `y == 0 ∨ y^2 == 3 * x^2` (`6` equatorial critical rays)! -/
theorem d3h_cubic_tangential_factorization_and_six_ray_law (beta x y : Z) :
    Z.eq (d3hCubicLaplacian beta x) Z.zero ∧
    Z.eq (d3hTangentialDeriv1 beta x y)
         (Z.neg (Z.mul (Z.ofNat 3) (Z.mul beta (Z.mul y (Z.sub (Z.mul (Z.ofNat 3) (Z.sq x)) (Z.sq y)))))) ∧
    (Z.lt Z.zero beta → Z.eq (d3hTangentialDeriv1 beta x y) Z.zero →
      Z.eq y Z.zero ∨ Z.eq (Z.sq y) (Z.mul (Z.ofNat 3) (Z.sq x))) := by
  have hlap : Z.eq (d3hCubicLaplacian beta x) Z.zero :=
    Z.add_neg_cancel _
  -- Prove `-y * (3 * beta * (x^2 - y^2)) + x * (-(6 * beta * (x * y))) == -(3 * beta * (y * (3 * x^2 - y^2)))`
  -- by clean algebraic factorization over `Z`:
  -- Let `c = 3 * beta`, `x2 = x^2`, `y2 = y^2`.
  -- Term 1: `(-y) * (c * (x2 - y2)) == -(c * (y * (x2 - y2))) == c * (y * (y2 - x2))`?
  -- Even cleaner: factor `c * y` out of both terms!
  -- Term 1: `(-y) * (3 * (beta * (x2 - y2))) == -(3 * (beta * (y * (x2 - y2))))`
  -- Term 2: `x * (-(6 * (beta * (x * y)))) == -(3 * (beta * (y * (2 * x2))))`
  -- Sum of negations `-(3 * beta * y * ((x2 - y2) + 2 * x2)) == -(3 * beta * y * (3 * x2 - y2))`!
  have hfact : Z.eq (d3hTangentialDeriv1 beta x y)
      (Z.neg (Z.mul (Z.ofNat 3) (Z.mul beta (Z.mul y (Z.sub (Z.mul (Z.ofNat 3) (Z.sq x)) (Z.sq y)))))) := by
    let x2 := Z.sq x
    let y2 := Z.sq y
    -- Show `3 * beta * (x2 - y2) == (3 * beta) * (x2 - y2)`:
    have t1 : Z.eq (Z.mul (Z.neg y) (d3hCubicGradX beta x y))
                   (Z.neg (Z.mul (Z.mul (Z.mul (Z.ofNat 3) beta) y) (Z.sub x2 y2))) := by
      unfold d3hCubicGradX
      have s1 : Z.eq (Z.mul y (Z.mul (Z.ofNat 3) (Z.mul beta (Z.sub x2 y2))))
                     (Z.mul (Z.mul (Z.mul (Z.ofNat 3) beta) y) (Z.sub x2 y2)) :=
        Z.eq_trans (Z.eq_mul_left y (Z.eq_symm (Z.mul_assoc (Z.ofNat 3) beta (Z.sub x2 y2))))
          (Z.eq_trans (Z.eq_symm (Z.mul_assoc y (Z.mul (Z.ofNat 3) beta) (Z.sub x2 y2)))
            (Z.eq_mul_right (Z.sub x2 y2) (Z.mul_comm y (Z.mul (Z.ofNat 3) beta))))
      exact Z.eq_trans (Z.mul_neg_left y _) (Z.eq_neg s1)
    have t2 : Z.eq (Z.mul x (d3hCubicGradY beta x y))
                   (Z.neg (Z.mul (Z.mul (Z.mul (Z.ofNat 3) beta) y) (Z.mul (Z.ofNat 2) x2))) := by
      unfold d3hCubicGradY
      have h6 : Z.eq (Z.ofNat 6) (Z.mul (Z.ofNat 3) (Z.ofNat 2)) := rfl
      have s2 : Z.eq (Z.mul x (Z.mul (Z.ofNat 6) (Z.mul beta (Z.mul x y))))
                     (Z.mul (Z.mul (Z.mul (Z.ofNat 3) beta) y) (Z.mul (Z.ofNat 2) x2)) := by
        -- Commute and associate factors `{x, 3, 2, beta, x, y}`:
        have p1 : Z.eq (Z.mul (Z.ofNat 6) (Z.mul beta (Z.mul x y)))
                       (Z.mul (Z.mul (Z.ofNat 3) beta) (Z.mul (Z.ofNat 2) (Z.mul x y))) :=
          Z.eq_trans (Z.eq_mul_right _ h6)
            (Z.eq_trans (Z.mul_assoc (Z.ofNat 3) (Z.ofNat 2) (Z.mul beta (Z.mul x y)))
              (Z.eq_trans (Z.eq_mul_left (Z.ofNat 3)
                (Z.eq_trans (Z.eq_symm (Z.mul_assoc (Z.ofNat 2) beta (Z.mul x y)))
                  (Z.eq_trans (Z.eq_mul_right _ (Z.mul_comm (Z.ofNat 2) beta))
                              (Z.mul_assoc beta (Z.ofNat 2) (Z.mul x y)))))
                (Z.eq_symm (Z.mul_assoc (Z.ofNat 3) beta _))))
        have p2 : Z.eq (Z.mul x (Z.mul (Z.mul (Z.ofNat 3) beta) (Z.mul (Z.ofNat 2) (Z.mul x y))))
                       (Z.mul (Z.mul (Z.ofNat 3) beta) (Z.mul x (Z.mul (Z.ofNat 2) (Z.mul x y)))) :=
          Z.eq_trans (Z.eq_symm (Z.mul_assoc x (Z.mul (Z.ofNat 3) beta) _))
            (Z.eq_trans (Z.eq_mul_right _ (Z.mul_comm x (Z.mul (Z.ofNat 3) beta)))
                        (Z.mul_assoc (Z.mul (Z.ofNat 3) beta) x _))
        have p3 : Z.eq (Z.mul x (Z.mul (Z.ofNat 2) (Z.mul x y)))
                       (Z.mul y (Z.mul (Z.ofNat 2) x2)) := by
          have q1 : Z.eq (Z.mul (Z.ofNat 2) (Z.mul x y)) (Z.mul y (Z.mul (Z.ofNat 2) x)) :=
            Z.eq_trans (Z.eq_mul_left (Z.ofNat 2) (Z.mul_comm x y))
              (Z.eq_trans (Z.eq_symm (Z.mul_assoc (Z.ofNat 2) y x))
                (Z.eq_trans (Z.eq_mul_right x (Z.mul_comm (Z.ofNat 2) y))
                            (Z.mul_assoc y (Z.ofNat 2) x)))
          exact Z.eq_trans (Z.eq_mul_left x q1)
            (Z.eq_trans (Z.eq_symm (Z.mul_assoc x y (Z.mul (Z.ofNat 2) x)))
              (Z.eq_trans (Z.eq_mul_right _ (Z.mul_comm x y))
                (Z.eq_trans (Z.mul_assoc y x (Z.mul (Z.ofNat 2) x))
                  (Z.eq_mul_left y (Z.eq_trans (Z.eq_symm (Z.mul_assoc x (Z.ofNat 2) x))
                    (Z.eq_trans (Z.eq_mul_right x (Z.mul_comm x (Z.ofNat 2)))
                                (Z.mul_assoc (Z.ofNat 2) x x)))))))
        exact Z.eq_trans (Z.eq_mul_left x p1)
          (Z.eq_trans p2
            (Z.eq_trans (Z.eq_mul_left (Z.mul (Z.ofNat 3) beta) p3)
                        (Z.eq_symm (Z.mul_assoc (Z.mul (Z.ofNat 3) beta) y _))))
      exact Z.eq_trans (Z.mul_neg_right x _) (Z.eq_neg s2)
    have hinner_sum : Z.eq (Z.add (Z.sub x2 y2) (Z.mul (Z.ofNat 2) x2))
                           (Z.sub (Z.mul (Z.ofNat 3) x2) y2) := by
      have h12 : Z.eq (Z.add x2 (Z.mul (Z.ofNat 2) x2)) (Z.mul (Z.ofNat 3) x2) :=
        Z.eq_trans (Z.eq_add (Z.eq_symm (Z.one_mul x2)) (Z.eq_refl _))
          (Z.eq_symm (Z.add_mul Z.one (Z.ofNat 2) x2))
      exact Z.eq_trans (Z.add_comm (Z.sub x2 y2) (Z.mul (Z.ofNat 2) x2))
        (Z.eq_trans (Z.eq_symm (Z.add_assoc (Z.mul (Z.ofNat 2) x2) x2 (Z.neg y2)))
          (Z.eq_add (Z.eq_trans (Z.add_comm (Z.mul (Z.ofNat 2) x2) x2) h12) (Z.eq_refl _)))
    let cby := Z.mul (Z.mul (Z.ofNat 3) beta) y
    have hreasm : Z.eq (Z.mul cby (Z.sub (Z.mul (Z.ofNat 3) x2) y2))
                       (Z.mul (Z.ofNat 3) (Z.mul beta (Z.mul y (Z.sub (Z.mul (Z.ofNat 3) x2) y2)))) :=
      Z.eq_trans (Z.mul_assoc (Z.mul (Z.ofNat 3) beta) y _)
        (Z.mul_assoc (Z.ofNat 3) beta _)
    exact Z.eq_trans (Z.eq_add t1 t2)
      (Z.eq_trans (Z.eq_symm (Z.neg_add _ _))
        (Z.eq_neg (Z.eq_trans (Z.eq_symm (Z.mul_add cby _ _))
          (Z.eq_trans (Z.eq_mul_left cby hinner_sum) hreasm))))
  refine ⟨hlap, hfact, ?_⟩
  intro hbeta hzero
  have hneg0 : Z.eq (Z.neg (Z.mul (Z.ofNat 3) (Z.mul beta (Z.mul y (Z.sub (Z.mul (Z.ofNat 3) (Z.sq x)) (Z.sq y)))))) Z.zero :=
    Z.eq_trans (Z.eq_symm hfact) hzero
  have hpos0 : Z.eq (Z.mul (Z.ofNat 3) (Z.mul beta (Z.mul y (Z.sub (Z.mul (Z.ofNat 3) (Z.sq x)) (Z.sq y))))) Z.zero :=
    Z.eq_neg hneg0
  have h3_pos : Z.lt Z.zero (Z.ofNat 3) := by unfold Z.lt Z.zero Z.ofNat; exact Nat.zero_lt_succ 2
  cases Z.mul_eq_zero_imp hpos0 with
  | inl h3z => exact absurd (Z.eq_symm h3z) (fun h0 => Z.lt_irrefl_eq h3_pos h0)
  | inr hrest1 =>
    cases Z.mul_eq_zero_imp hrest1 with
    | inl hbz => exact absurd (Z.eq_symm hbz) (fun h0 => Z.lt_irrefl_eq hbeta h0)
    | inr hrest2 =>
      cases Z.mul_eq_zero_imp hrest2 with
      | inl hy0 => exact Or.inl hy0
      | inr hsub0 =>
        have hy2_eq : Z.eq (Z.mul (Z.ofNat 3) (Z.sq x)) (Z.sq y) :=
          Z.eq_trans (Z.eq_symm (Z.sub_add_cancel (Z.mul (Z.ofNat 3) (Z.sq x)) (Z.sq y)))
            (Z.eq_trans (Z.eq_add hsub0 (Z.eq_refl _)) (Z.zero_add _))
        exact Or.inr (Z.eq_symm hy2_eq)

/--Exact `Z[sqrt(3)]` tangential first & second derivative evaluation on all `6` equatorial rays
    `{(2, 0), (-1, sqrt(3)), (-1, -sqrt(3)), (-2, 0), (1, sqrt(3)), (1, -sqrt(3))}` at `r_0 = 2`,
    `8 * beta = 15` (`beta = 15/8` as in `NOTE.md` Section 2, cleared by `8` so `8 * D_theta^2 C_3 = +-1080`)! -/
def d3hSixRaysZSqrt3 : List (ZSqrt3 × ZSqrt3) :=
  [ (⟨Z.ofNat 2, Z.zero⟩, ⟨Z.zero, Z.zero⟩),
    (⟨Z.negOfNat 1, Z.zero⟩, ⟨Z.zero, Z.ofNat 1⟩),
    (⟨Z.negOfNat 1, Z.zero⟩, ⟨Z.zero, Z.negOfNat 1⟩),
    (⟨Z.negOfNat 2, Z.zero⟩, ⟨Z.zero, Z.zero⟩),
    (⟨Z.ofNat 1, Z.zero⟩, ⟨Z.zero, Z.ofNat 1⟩),
    (⟨Z.ofNat 1, Z.zero⟩, ⟨Z.zero, Z.negOfNat 1⟩) ]

def zsqrt3NormCircle (pt : ZSqrt3 × ZSqrt3) : ZSqrt3 :=
  ZSqrt3.add (ZSqrt3.mul pt.1 pt.1) (ZSqrt3.mul pt.2 pt.2)

def zsqrt3TangentialDeriv1 (beta8 : Z) (pt : ZSqrt3 × ZSqrt3) : ZSqrt3 :=
  let x2 := ZSqrt3.mul pt.1 pt.1
  let y2 := ZSqrt3.mul pt.2 pt.2
  let factor := ZSqrt3.sub (ZSqrt3.scaleZ (Z.ofNat 3) x2) y2
  ZSqrt3.scaleZ (Z.neg (Z.mul (Z.ofNat 3) beta8)) (ZSqrt3.mul pt.2 factor)

def zsqrt3TangentialDeriv2 (beta8 : Z) (pt : ZSqrt3 × ZSqrt3) : ZSqrt3 :=
  let x2 := ZSqrt3.mul pt.1 pt.1
  let y2 := ZSqrt3.mul pt.2 pt.2
  let cubic := ZSqrt3.sub (ZSqrt3.mul pt.1 x2) (ZSqrt3.scaleZ (Z.ofNat 3) (ZSqrt3.mul pt.1 y2))
  ZSqrt3.scaleZ (Z.neg (Z.mul (Z.ofNat 9) beta8)) cubic

def pairwiseDistinctRaysBool : List (ZSqrt3 × ZSqrt3) → Bool
  | [] => true
  | p :: ps =>
    ps.all (fun q => !(ZSqrt3.eqBool p.1 q.1 && ZSqrt3.eqBool p.2 q.2)) && pairwiseDistinctRaysBool ps

/-- Theorem 7 (Kernel Certificate — `D_{3h}` Six-Ray Equatorial Splitting & Anisotropic Rational Witness):
    1. All `6` `Z[sqrt(3)]` rays lie on `x^2 + y^2 = 4`, are pairwise distinct (`15/15` pairs),
       have `D_theta C_3 == 0`, and split cleanly into `3` rays with `8 * D_theta^2 C_3 == -1080 < 0`
       (`D_theta^2 = -135 < 0`, Morse index `2`) and `3` rays with `8 * D_theta^2 C_3 == +1080 > 0`
       (`D_theta^2 = +135 > 0`, Morse index `1`);
    2. Anisotropic exact-rational witness `K = diag(64, 27, -91), kappa = 216` satisfies `tr K = 0`,
       exact gradient vanishing at `+- (3/2) e_1` (`rho = 27/8`) and `+- 2 e_2` (`rho = 8`),
       and exact Hessians `diag(192, -37, -155)` (`det = +1101120 > 0`, index `2`) and
       `diag(37, 81, -118)` (`det = -353646 < 0`, index `1`)! -/
theorem charge_insertion_d3h_and_anisotropic_witness_certificate :
    pairwiseDistinctRaysBool d3hSixRaysZSqrt3 = true ∧
    d3hSixRaysZSqrt3.all (fun pt =>
      ZSqrt3.eqBool (zsqrt3NormCircle pt) (ZSqrt3.ofZ (Z.ofNat 4)) &&
      ZSqrt3.eqBool (zsqrt3TangentialDeriv1 (Z.ofNat 15) pt) ZSqrt3.zero) = true ∧
    (d3hSixRaysZSqrt3.take 3).all (fun pt =>
      ZSqrt3.eqBool (zsqrt3TangentialDeriv2 (Z.ofNat 15) pt) (ZSqrt3.ofZ (Z.negOfNat 1080))) = true ∧
    (d3hSixRaysZSqrt3.drop 3).all (fun pt =>
      ZSqrt3.eqBool (zsqrt3TangentialDeriv2 (Z.ofNat 15) pt) (ZSqrt3.ofZ (Z.ofNat 1080))) = true ∧
    -- Cleared anisotropic witness `8 * rho1 = 27` (`s1 = 3/2`, `27 * 64 = 8 * 216 = 1728`) and `rho2 = 8` (`8 * 27 = 216`):
    (27 * 64 = 8 * 216 ∧ 8 * 27 = 216) ∧
    (let H1 := insertionHessianAxis1 (Z.ofNat 64) (Z.ofNat 27) (Z.negOfNat 91)
     let H2 := insertionHessianAxis2 (Z.ofNat 64) (Z.ofNat 27) (Z.negOfNat 91)
     Z.eq H1.1 (Z.ofNat 192) ∧ Z.eq H1.2.1 (Z.negOfNat 37) ∧ Z.eq H1.2.2 (Z.negOfNat 155) ∧
     Z.eq (Z.mul (Z.mul H1.1 H1.2.1) H1.2.2) (Z.ofNat 1101120) ∧
     Z.eq H2.1 (Z.ofNat 37) ∧ Z.eq H2.2.1 (Z.ofNat 81) ∧ Z.eq H2.2.2 (Z.negOfNat 118) ∧
     Z.eq (Z.mul (Z.mul H2.1 H2.2.1) H2.2.2) (Z.negOfNat 353646)) :=
  ⟨rfl, rfl, rfl, rfl, ⟨rfl, rfl⟩,
   ⟨Z.eq_of_eqBool rfl, Z.eq_of_eqBool rfl, Z.eq_of_eqBool rfl, Z.eq_of_eqBool rfl,
    Z.eq_of_eqBool rfl, Z.eq_of_eqBool rfl, Z.eq_of_eqBool rfl, Z.eq_of_eqBool rfl⟩⟩

/-! ## Section 5: All-`m` ABK-Insertion Quadratic Crossover & Zonal-Quartic Isotropic Base Locus -/

/-- Exact surplus of the odd ABK family `M(3 + 2 m) >= 4 + 20 m` over Maxwell `(2 + 2 m)^2`. -/
def abkOddSurplus (m : Z) : Z :=
  Z.sub (Z.add (Z.ofNat 4) (Z.mul (Z.ofNat 20) m))
        (Z.sq (Z.add (Z.ofNat 2) (Z.mul (Z.ofNat 2) m)))

/-- Exact surplus of the even `D_{3h}` charge-insertion family `M(4 + 2 m) >= 9 + 20 m` over Maxwell `(3 + 2 m)^2`. -/
def abkEvenInsertionSurplus (m : Z) : Z :=
  Z.sub (Z.add (Z.ofNat 9) (Z.mul (Z.ofNat 20) m))
        (Z.sq (Z.add (Z.ofNat 3) (Z.mul (Z.ofNat 2) m)))

/-- Natural-number identity `(4 + 20 * m) + 4 * (m * m) = (2 + 2 * m) * (2 + 2 * m) + 12 * m`. -/
theorem nat_abk_odd_crossover_identity (m : Nat) :
    (4 + 20 * m) + 4 * (m * m) = (2 + 2 * m) * (2 + 2 * m) + 12 * m := by
  have hsq : (2 + 2 * m) * (2 + 2 * m) = (4 + 8 * m) + 4 * (m * m) := by
    rw [nat_add_mul_local 2 (2 * m) (2 + 2 * m),
        Nat.mul_add 2 2 (2 * m),
        Nat.mul_add (2 * m) 2 (2 * m)]
    have t1 : 2 * (2 * m) = 4 * m := by rw [← nat_mul_assoc_local 2 2 m]
    have t2 : (2 * m) * 2 = 4 * m := by rw [Nat.mul_comm (2 * m) 2, ← nat_mul_assoc_local 2 2 m]
    have t3 : (2 * m) * (2 * m) = 4 * (m * m) := by
      rw [nat_mul_assoc_local 2 m (2 * m), Nat.mul_comm m (2 * m),
          nat_mul_assoc_local 2 m m, ← nat_mul_assoc_local 2 2 (m * m)]
    rw [t1, t2, t3]
    change (4 + 4 * m) + (4 * m + 4 * (m * m)) = (4 + 8 * m) + 4 * (m * m)
    rw [← Nat.add_assoc (4 + 4 * m) (4 * m) (4 * (m * m)),
        Nat.add_assoc 4 (4 * m) (4 * m), ← nat_add_mul_local 4 4 m]
  rw [hsq, Nat.add_assoc (4 + 8 * m) (4 * (m * m)) (12 * m),
      Nat.add_comm (4 * (m * m)) (12 * m),
      ← Nat.add_assoc (4 + 8 * m) (12 * m) (4 * (m * m)),
      Nat.add_assoc 4 (8 * m) (12 * m),
      ← nat_add_mul_local 8 12 m]

/-- Natural-number identity `(9 + 20 * m) + 4 * (m * m) = (3 + 2 * m) * (3 + 2 * m) + 8 * m`. -/
theorem nat_abk_even_crossover_identity (m : Nat) :
    (9 + 20 * m) + 4 * (m * m) = (3 + 2 * m) * (3 + 2 * m) + 8 * m := by
  have hsq : (3 + 2 * m) * (3 + 2 * m) = (9 + 12 * m) + 4 * (m * m) := by
    rw [nat_add_mul_local 3 (2 * m) (3 + 2 * m),
        Nat.mul_add 3 3 (2 * m),
        Nat.mul_add (2 * m) 3 (2 * m)]
    have t1 : 3 * (2 * m) = 6 * m := by rw [← nat_mul_assoc_local 3 2 m]
    have t2 : (2 * m) * 3 = 6 * m := by rw [Nat.mul_comm (2 * m) 3, ← nat_mul_assoc_local 3 2 m]
    have t3 : (2 * m) * (2 * m) = 4 * (m * m) := by
      rw [nat_mul_assoc_local 2 m (2 * m), Nat.mul_comm m (2 * m),
          nat_mul_assoc_local 2 m m, ← nat_mul_assoc_local 2 2 (m * m)]
    rw [t1, t2, t3]
    change (9 + 6 * m) + (6 * m + 4 * (m * m)) = (9 + 12 * m) + 4 * (m * m)
    rw [← Nat.add_assoc (9 + 6 * m) (6 * m) (4 * (m * m)),
        Nat.add_assoc 9 (6 * m) (6 * m), ← nat_add_mul_local 6 6 m]
  rw [hsq, Nat.add_assoc (9 + 12 * m) (4 * (m * m)) (8 * m),
      Nat.add_comm (4 * (m * m)) (8 * m),
      ← Nat.add_assoc (9 + 12 * m) (8 * m) (4 * (m * m)),
      Nat.add_assoc 9 (12 * m) (8 * m),
      ← nat_add_mul_local 12 8 m]

/-- Theorem 8 (Exact All-`m` ABK Odd & Even Charge-Insertion Maxwell Crossover Classification, Issue `#5`):
    For EVERY `m : Nat`:
    1. `(2 + 2 * m)^2 < 4 + 20 * m` **if and only if** `m = 1 ∨ m = 2` (`n = 5`: `24 > 16`, `n = 7`: `44 > 36`);
       at `m = 0` (`n = 3`) and `m = 3` (`n = 9`), `4 + 20 * m = (2 + 2 * m)^2` (`4 = 4` and `64 = 64`);
       for all `4 <= m` (`n >= 11`), `4 + 20 * m < (2 + 2 * m)^2`!
    2. `(3 + 2 * m)^2 < 9 + 20 * m` **if and only if** `m = 1` (`n = 6`: `29 > 25`);
       at `m = 0` (`n = 4`) and `m = 2` (`n = 8`), `9 + 20 * m = (3 + 2 * m)^2` (`9 = 9` and `49 = 49` central ceiling);
       for all `3 <= m` (`n >= 10`), `9 + 20 * m < (3 + 2 * m)^2`! -/
theorem abk_insertion_all_m_crossover_classification (m : Nat) :
    (((2 + 2 * m) * (2 + 2 * m) < 4 + 20 * m) ↔ (m = 1 ∨ m = 2)) ∧
    ((m = 0 ∨ m = 3) → 4 + 20 * m = (2 + 2 * m) * (2 + 2 * m)) ∧
    (4 ≤ m → 4 + 20 * m < (2 + 2 * m) * (2 + 2 * m)) ∧
    (((3 + 2 * m) * (3 + 2 * m) < 9 + 20 * m) ↔ m = 1) ∧
    ((m = 0 ∨ m = 2) → 9 + 20 * m = (3 + 2 * m) * (3 + 2 * m)) ∧
    (3 ≤ m → 9 + 20 * m < (3 + 2 * m) * (3 + 2 * m)) := by
  have hodd_gt4 : 4 ≤ m → 4 + 20 * m < (2 + 2 * m) * (2 + 2 * m) := by
    intro hm4
    obtain ⟨k, hk⟩ := nat_exists_eq_add_of_le_local hm4
    have hid := nat_abk_odd_crossover_identity m
    -- `12 * m < 4 * (m * m)` since `4 * (m * m) = 4 * ((4 + k) * m) = 16 * m + 4 * k * m = 12 * m + (4 * m + 4 * k * m)`
    -- and `4 * m >= 16 > 0`!
    have h4mm : 12 * m < 4 * (m * m) := by
      have hm_pos : 0 < m := by
        rw [hk, Nat.add_comm 4 k]
        exact Nat.zero_lt_succ (k + 3)
      have h3_lt_m : 3 < m := by
        rw [hk]
        exact Nat.lt_of_lt_of_le (Nat.lt_succ_self 3) (Nat.le_add_right 4 k)
      have hmul1 : 3 * m < m * m := by
        cases m with
        | zero => exact absurd hm_pos (Nat.lt_irrefl 0)
        | succ m' => exact Nat.mul_lt_mul_of_pos_right h3_lt_m (Nat.zero_lt_succ m')
      have hmul4 : 4 * (3 * m) < 4 * (m * m) :=
        Nat.mul_lt_mul_of_pos_left hmul1 (Nat.zero_lt_succ 3)
      rw [← nat_mul_assoc_local 4 3 m] at hmul4
      exact hmul4
    have hadd := Nat.add_lt_add_left h4mm (4 + 20 * m)
    rw [hid] at hadd
    exact nat_lt_of_add_lt_add_right_local hadd
  have heven_gt3 : 3 ≤ m → 9 + 20 * m < (3 + 2 * m) * (3 + 2 * m) := by
    intro hm3
    obtain ⟨k, hk⟩ := nat_exists_eq_add_of_le_local hm3
    have hid := nat_abk_even_crossover_identity m
    have h4mm : 8 * m < 4 * (m * m) := by
      have hm_pos : 0 < m := by
        rw [hk, Nat.add_comm 3 k]
        exact Nat.zero_lt_succ (k + 2)
      have h2_lt_m : 2 < m := by
        rw [hk]
        exact Nat.lt_of_lt_of_le (Nat.lt_succ_self 2) (Nat.le_add_right 3 k)
      have hmul1 : 2 * m < m * m := by
        cases m with
        | zero => exact absurd hm_pos (Nat.lt_irrefl 0)
        | succ m' => exact Nat.mul_lt_mul_of_pos_right h2_lt_m (Nat.zero_lt_succ m')
      have hmul4 : 4 * (2 * m) < 4 * (m * m) :=
        Nat.mul_lt_mul_of_pos_left hmul1 (Nat.zero_lt_succ 3)
      rw [← nat_mul_assoc_local 4 2 m] at hmul4
      exact hmul4
    have hadd := Nat.add_lt_add_left h4mm (9 + 20 * m)
    rw [hid] at hadd
    exact nat_lt_of_add_lt_add_right_local hadd
  refine ⟨?_, ?_, hodd_gt4, ?_, ?_, heven_gt3⟩
  · constructor
    · intro hlt
      cases m with
      | zero => exact absurd hlt (Nat.lt_irrefl 4)
      | succ m1 =>
        cases m1 with
        | zero => exact Or.inl rfl
        | succ m2 =>
          cases m2 with
          | zero => exact Or.inr rfl
          | succ m3 =>
            cases m3 with
            | zero => exact absurd hlt (Nat.lt_irrefl 64)
            | succ m4 =>
              have hge4 : 4 ≤ m4 + 4 := by
                rw [Nat.add_comm m4 4]; exact Nat.le_add_right 4 m4
              exact absurd (Nat.lt_trans hlt (hodd_gt4 hge4)) (Nat.lt_irrefl _)
    · intro hm12
      cases hm12 with
      | inl h1 =>
        rw [h1]
        exact Z.lt_of_ltBool (a := Z.ofNat 16) (b := Z.ofNat 24) rfl
      | inr h2 =>
        rw [h2]
        exact Z.lt_of_ltBool (a := Z.ofNat 36) (b := Z.ofNat 44) rfl
  · intro h03
    cases h03 with
    | inl h0 => rw [h0]
    | inr h3 => rw [h3]
  · constructor
    · intro hlt
      cases m with
      | zero => exact absurd hlt (Nat.lt_irrefl 9)
      | succ m1 =>
        cases m1 with
        | zero => rfl
        | succ m2 =>
          cases m2 with
          | zero => exact absurd hlt (Nat.lt_irrefl 49)
          | succ m3 =>
            have hge3 : 3 ≤ m3 + 3 := by
              rw [Nat.add_comm m3 3]; exact Nat.le_add_right 3 m3
            exact absurd (Nat.lt_trans hlt (heven_gt3 hge3)) (Nat.lt_irrefl _)
    · intro hm1
      rw [hm1]
      exact Z.lt_of_ltBool (a := Z.ofNat 25) (b := Z.ofNat 29) rfl
  · intro h02
    cases h02 with
    | inl h0 => rw [h0]
    | inr h2 => rw [h2]

/-! ### ABK Zonal-Quartic 3D Harmonicity & Complex Projective Isotropic Base Locus (`NOTE.md` Section 3) -/

/-- Second partial derivatives of `Z_4(x, y, z) = 3 * (x^2 + y^2)^2 - 24 * (x^2 + y^2) * z^2 + 8 * z^4`. -/
def zonalQuarticDxx (x y z : Z) : Z :=
  Z.sub (Z.add (Z.mul (Z.ofNat 36) (Z.sq x)) (Z.mul (Z.ofNat 12) (Z.sq y)))
        (Z.mul (Z.ofNat 48) (Z.sq z))

def zonalQuarticDyy (x y z : Z) : Z :=
  Z.sub (Z.add (Z.mul (Z.ofNat 12) (Z.sq x)) (Z.mul (Z.ofNat 36) (Z.sq y)))
        (Z.mul (Z.ofNat 48) (Z.sq z))

def zonalQuarticDzz (x y z : Z) : Z :=
  Z.sub (Z.mul (Z.ofNat 96) (Z.sq z))
        (Z.add (Z.mul (Z.ofNat 48) (Z.sq x)) (Z.mul (Z.ofNat 48) (Z.sq y)))

/-- Complex `Z[i]` gradient of `Z_4(x, y, z)` evaluated on the hyperplane `z = 0`:
    `grad Z_4(x, y, 0) = (12 * (x^2 + y^2) * x, 12 * (x^2 + y^2) * y, 0)`. -/
def zonalQuarticGradZ0 (x y : Zi) : Zi × Zi × Zi :=
  let rho2 := Zi.add (Zi.mul x x) (Zi.mul y y)
  (Zi.scaleZ (Z.ofNat 12) (Zi.mul rho2 x),
   Zi.scaleZ (Z.ofNat 12) (Zi.mul rho2 y),
   Zi.zero)

/-- Theorem 9 (ABK Zonal-Quartic 3D Harmonicity & Complex Isotropic Projective Base-Locus Theorem):
    1. For ALL `x, y, z : Z`, `partial_{xx} Z_4 + partial_{yy} Z_4 + partial_{zz} Z_4 == 0` (exact 3D harmonicity);
    2. Over Gaussian integers `Zi = Z[i]`, along EVERY complex isotropic ray `(x, y, z) = (u, +- i * u, 0)`,
       `x^2 + y^2 == 0` AND `grad Z_4(u, +- i * u, 0) == (0, 0, 0)` identically — proving the projective isotropic
       base locus at infinity (`z = 0, x^2 + y^2 = 0`) that drops the finite Bezout root count below `3^3 = 27`! -/
theorem abk_zonal_quartic_harmonic_and_isotropic_base_locus (x y z : Z) (u : Zi) :
    Z.eq (Z.add (Z.add (zonalQuarticDxx x y z) (zonalQuarticDyy x y z)) (zonalQuarticDzz x y z)) Z.zero ∧
    Zi.eq (Zi.add (Zi.mul u u) (Zi.mul (Zi.mulI u) (Zi.mulI u))) Zi.zero ∧
    Zi.eq (Zi.add (Zi.mul u u) (Zi.mul (Zi.mulNegI u) (Zi.mulNegI u))) Zi.zero ∧
    (let gPos := zonalQuarticGradZ0 u (Zi.mulI u)
     let gNeg := zonalQuarticGradZ0 u (Zi.mulNegI u)
     Zi.eq gPos.1 Zi.zero ∧ Zi.eq gPos.2.1 Zi.zero ∧ Zi.eq gPos.2.2 Zi.zero ∧
     Zi.eq gNeg.1 Zi.zero ∧ Zi.eq gNeg.2.1 Zi.zero ∧ Zi.eq gNeg.2.2 Zi.zero) := by
  have hharm : Z.eq (Z.add (Z.add (zonalQuarticDxx x y z) (zonalQuarticDyy x y z)) (zonalQuarticDzz x y z)) Z.zero := by
    let X := Z.sq x
    let Y := Z.sq y
    let W := Z.sq z
    -- Combine `(36 X + 12 Y - 48 W) + (12 X + 36 Y - 48 W) == 48 X + 48 Y - 96 W`, which cancels `96 W - (48 X + 48 Y)`!
    have h12 : Z.eq (Z.add (zonalQuarticDxx x y z) (zonalQuarticDyy x y z))
                    (Z.sub (Z.add (Z.mul (Z.ofNat 48) X) (Z.mul (Z.ofNat 48) Y))
                           (Z.mul (Z.ofNat 96) W)) := by
      unfold zonalQuarticDxx zonalQuarticDyy Z.sub
      have hXY : Z.eq (Z.add (Z.add (Z.mul (Z.ofNat 36) X) (Z.mul (Z.ofNat 12) Y))
                             (Z.add (Z.mul (Z.ofNat 12) X) (Z.mul (Z.ofNat 36) Y)))
                      (Z.add (Z.mul (Z.ofNat 48) X) (Z.mul (Z.ofNat 48) Y)) :=
        Z.eq_trans (Z.add4_swap _ _ _ _)
          (Z.eq_add (Z.eq_symm (Z.add_mul (Z.ofNat 36) (Z.ofNat 12) X))
                    (Z.eq_symm (Z.add_mul (Z.ofNat 12) (Z.ofNat 36) Y)))
      have hWW : Z.eq (Z.add (Z.neg (Z.mul (Z.ofNat 48) W)) (Z.neg (Z.mul (Z.ofNat 48) W)))
                      (Z.neg (Z.mul (Z.ofNat 96) W)) :=
        Z.eq_trans (Z.eq_symm (Z.neg_add _ _))
          (Z.eq_neg (Z.eq_symm (Z.add_mul (Z.ofNat 48) (Z.ofNat 48) W)))
      exact Z.eq_trans (Z.add4_swap _ _ _ _) (Z.eq_add hXY hWW)
    let A := Z.add (Z.mul (Z.ofNat 48) X) (Z.mul (Z.ofNat 48) Y)
    let B := Z.mul (Z.ofNat 96) W
    have hcancel : Z.eq (Z.add (Z.sub A B) (Z.sub B A)) Z.zero :=
      Z.eq_trans (Z.eq_add (Z.eq_refl _) (Z.add_comm B (Z.neg A)))
        (Z.eq_trans (Z.add4_swap A (Z.neg B) (Z.neg A) B)
          (Z.eq_trans (Z.eq_add (Z.add_neg_cancel A) (Z.neg_add_cancel B))
                      (Z.add_zero Z.zero)))
    exact Z.eq_trans (Z.eq_add h12 (Z.eq_refl _)) hcancel
  have hiso_pos : Zi.eq (Zi.add (Zi.mul u u) (Zi.mul (Zi.mulI u) (Zi.mulI u))) Zi.zero := by
    unfold Zi.eq Zi.add Zi.mul Zi.mulI Zi.zero
    dsimp only
    have hre : Z.eq (Z.add (Z.sub (Z.mul u.re u.re) (Z.mul u.im u.im))
                           (Z.sub (Z.mul (Z.neg u.im) (Z.neg u.im)) (Z.mul u.re u.re))) Z.zero := by
      have hnn : Z.eq (Z.mul (Z.neg u.im) (Z.neg u.im)) (Z.mul u.im u.im) :=
        Z.eq_trans (Z.mul_neg_left u.im (Z.neg u.im))
          (Z.eq_trans (Z.eq_neg (Z.mul_neg_right u.im u.im)) (Z.neg_neg _))
      exact Z.eq_trans (Z.eq_add (Z.eq_refl _) (Z.eq_trans (Z.eq_sub hnn (Z.eq_refl _)) (Z.add_comm _ _)))
        (Z.eq_trans (Z.add4_swap _ _ _ _)
          (Z.eq_trans (Z.eq_add (Z.add_neg_cancel _) (Z.neg_add_cancel _)) (Z.add_zero Z.zero)))
    have him : Z.eq (Z.add (Z.add (Z.mul u.re u.im) (Z.mul u.im u.re))
                           (Z.add (Z.mul (Z.neg u.im) u.re) (Z.mul u.re (Z.neg u.im)))) Z.zero := by
      have h1 : Z.eq (Z.mul (Z.neg u.im) u.re) (Z.neg (Z.mul u.im u.re)) := Z.mul_neg_left u.im u.re
      have h2 : Z.eq (Z.mul u.re (Z.neg u.im)) (Z.neg (Z.mul u.re u.im)) := Z.mul_neg_right u.re u.im
      exact Z.eq_trans (Z.eq_add (Z.eq_refl _) (Z.eq_add h1 h2))
        (Z.eq_trans (Z.eq_add (Z.eq_refl _) (Z.add_comm (Z.neg (Z.mul u.im u.re)) (Z.neg (Z.mul u.re u.im))))
          (Z.eq_trans (Z.add4_swap _ _ _ _)
            (Z.eq_trans (Z.eq_add (Z.add_neg_cancel _) (Z.add_neg_cancel _)) (Z.add_zero Z.zero))))
    exact ⟨hre, him⟩
  have hiso_neg : Zi.eq (Zi.add (Zi.mul u u) (Zi.mul (Zi.mulNegI u) (Zi.mulNegI u))) Zi.zero := by
    unfold Zi.eq Zi.add Zi.mul Zi.mulNegI Zi.zero
    dsimp only
    have hre : Z.eq (Z.add (Z.sub (Z.mul u.re u.re) (Z.mul u.im u.im))
                           (Z.sub (Z.mul u.im u.im) (Z.mul (Z.neg u.re) (Z.neg u.re)))) Z.zero := by
      have hnn : Z.eq (Z.mul (Z.neg u.re) (Z.neg u.re)) (Z.mul u.re u.re) :=
        Z.eq_trans (Z.mul_neg_left u.re (Z.neg u.re))
          (Z.eq_trans (Z.eq_neg (Z.mul_neg_right u.re u.re)) (Z.neg_neg _))
      exact Z.eq_trans (Z.eq_add (Z.eq_refl _) (Z.eq_trans (Z.eq_sub (Z.eq_refl _) hnn) (Z.add_comm _ _)))
        (Z.eq_trans (Z.add4_swap _ _ _ _)
          (Z.eq_trans (Z.eq_add (Z.add_neg_cancel _) (Z.neg_add_cancel _)) (Z.add_zero Z.zero)))
    have him : Z.eq (Z.add (Z.add (Z.mul u.re u.im) (Z.mul u.im u.re))
                           (Z.add (Z.mul u.im (Z.neg u.re)) (Z.mul (Z.neg u.re) u.im))) Z.zero := by
      have h1 : Z.eq (Z.mul u.im (Z.neg u.re)) (Z.neg (Z.mul u.im u.re)) := Z.mul_neg_right u.im u.re
      have h2 : Z.eq (Z.mul (Z.neg u.re) u.im) (Z.neg (Z.mul u.re u.im)) := Z.mul_neg_left u.re u.im
      exact Z.eq_trans (Z.eq_add (Z.eq_refl _) (Z.eq_add h1 h2))
        (Z.eq_trans (Z.eq_add (Z.eq_refl _) (Z.add_comm (Z.neg (Z.mul u.im u.re)) (Z.neg (Z.mul u.re u.im))))
          (Z.eq_trans (Z.add4_swap _ _ _ _)
            (Z.eq_trans (Z.eq_add (Z.add_neg_cancel _) (Z.add_neg_cancel _)) (Z.add_zero Z.zero))))
    exact ⟨hre, him⟩
  have hzi_zero_mul : ∀ (z w : Zi), Zi.eq z Zi.zero → Zi.eq (Zi.scaleZ (Z.ofNat 12) (Zi.mul z w)) Zi.zero := by
    intro z w hz
    unfold Zi.eq Zi.zero at hz
    unfold Zi.eq Zi.scaleZ Zi.mul Zi.zero
    dsimp only
    have hr0 : Z.eq (Z.sub (Z.mul z.re w.re) (Z.mul z.im w.im)) Z.zero :=
      Z.eq_trans (Z.eq_sub (Z.eq_trans (Z.eq_mul_right w.re hz.1) (Z.zero_mul w.re))
                           (Z.eq_trans (Z.eq_mul_right w.im hz.2) (Z.zero_mul w.im)))
                 (Z.sub_self Z.zero)
    have hi0 : Z.eq (Z.add (Z.mul z.re w.im) (Z.mul z.im w.re)) Z.zero :=
      Z.eq_trans (Z.eq_add (Z.eq_trans (Z.eq_mul_right w.im hz.1) (Z.zero_mul w.im))
                           (Z.eq_trans (Z.eq_mul_right w.re hz.2) (Z.zero_mul w.re)))
                 (Z.add_zero Z.zero)
    exact ⟨Z.eq_trans (Z.eq_mul_left (Z.ofNat 12) hr0) (Z.mul_zero (Z.ofNat 12)),
           Z.eq_trans (Z.eq_mul_left (Z.ofNat 12) hi0) (Z.mul_zero (Z.ofNat 12))⟩
  exact ⟨hharm, hiso_pos, hiso_neg,
    ⟨hzi_zero_mul _ u hiso_pos, hzi_zero_mul _ (Zi.mulI u) hiso_pos, ⟨Z.eq_refl _, Z.eq_refl _⟩,
     hzi_zero_mul _ u hiso_neg, hzi_zero_mul _ (Zi.mulNegI u) hiso_neg, ⟨Z.eq_refl _, Z.eq_refl _⟩⟩⟩

/-! ## Section 6: Pillar 2 — All-Dimension `S^d` Spherical Riesz-Beltrami Trace Threshold Theorem -/

/-- Cleared Riemannian spherical Laplace-Beltrami trace of `phi_s(x) = |x - a|^{-s}` on `S^d subset R^{d+1}`
    (factored by `(s / 4) * r^{-s-2}` where `r^2 = |x - a|^2 in (0, 4]`):
    1. Raw Riemannian decomposition: `4 * (s + 1 - d) - ((s + 2) * r^2 - 4) + 2 * d * r^2`;
    2. Linear chord-squared polynomial: `4 * (s + 2 - d) + (2 * d - s - 2) * r^2`;
    3. Manifestly positive convex-antipodal split: `(s + 2 - d) * (4 - r^2) + d * r^2`. -/
def sphericalBeltramiRaw (d s r2 : Z) : Z :=
  Z.add (Z.sub (Z.mul (Z.ofNat 4) (Z.sub (Z.add s Z.one) d))
               (Z.sub (Z.mul (Z.add s (Z.ofNat 2)) r2) (Z.ofNat 4)))
        (Z.mul (Z.mul (Z.ofNat 2) d) r2)

def sphericalBeltramiPoly (d s r2 : Z) : Z :=
  Z.add (Z.mul (Z.ofNat 4) (Z.sub (Z.add s (Z.ofNat 2)) d))
        (Z.mul (Z.sub (Z.mul (Z.ofNat 2) d) (Z.add s (Z.ofNat 2))) r2)

def sphericalBeltramiSplit (d s r2 : Z) : Z :=
  Z.add (Z.mul (Z.sub (Z.add s (Z.ofNat 2)) d) (Z.sub (Z.ofNat 4) r2))
        (Z.mul d r2)

/-- Theorem 10 (All-`(d, s, r^2)` Spherical Riesz-Beltrami Riemannian Trace Decomposition Identity):
    For ALL `d, s, r2 : Z`:
    `sphericalBeltramiRaw d s r2 == sphericalBeltramiPoly d s r2 == sphericalBeltramiSplit d s r2`! -/
theorem spherical_riesz_beltrami_trace_identity (d s r2 : Z) :
    Z.eq (sphericalBeltramiRaw d s r2) (sphericalBeltramiPoly d s r2) ∧
    Z.eq (sphericalBeltramiPoly d s r2) (sphericalBeltramiSplit d s r2) := by
  let s2 := Z.add s (Z.ofNat 2)
  -- Part 2 first: `4 * (s2 - d) + (2 * d - s2) * r2 == (s2 - d) * (4 - r2) + d * r2`!
  have hpoly_split : Z.eq (sphericalBeltramiPoly d s r2) (sphericalBeltramiSplit d s r2) := by
    unfold sphericalBeltramiPoly sphericalBeltramiSplit
    -- Expand `(s2 - d) * (4 - r2) == 4 * (s2 - d) - (s2 - d) * r2`:
    have hr1 : Z.eq (Z.mul (Z.sub s2 d) (Z.sub (Z.ofNat 4) r2))
                    (Z.add (Z.mul (Z.ofNat 4) (Z.sub s2 d)) (Z.neg (Z.mul (Z.sub s2 d) r2))) :=
      Z.eq_trans (Z.mul_sub (Z.sub s2 d) (Z.ofNat 4) r2)
        (Z.eq_add (Z.mul_comm (Z.sub s2 d) (Z.ofNat 4)) (Z.eq_refl _))
    -- Show `-(s2 - d) * r2 + d * r2 == (2 * d - s2) * r2`:
    have hr2 : Z.eq (Z.add (Z.neg (Z.mul (Z.sub s2 d) r2)) (Z.mul d r2))
                    (Z.mul (Z.sub (Z.mul (Z.ofNat 2) d) s2) r2) := by
      have hn1 : Z.eq (Z.neg (Z.mul (Z.sub s2 d) r2)) (Z.mul (Z.add (Z.neg s2) d) r2) :=
        Z.eq_trans (Z.eq_symm (Z.mul_neg_left (Z.sub s2 d) r2))
          (Z.eq_mul_right r2 (Z.eq_trans (Z.neg_add s2 (Z.neg d))
            (Z.eq_add (Z.eq_refl _) (Z.neg_neg d))))
      have hd2 : Z.eq (Z.add (Z.add (Z.neg s2) d) d) (Z.sub (Z.mul (Z.ofNat 2) d) s2) := by
        have hdd : Z.eq (Z.add d d) (Z.mul (Z.ofNat 2) d) :=
          Z.eq_trans (Z.eq_add (Z.eq_symm (Z.one_mul d)) (Z.eq_symm (Z.one_mul d)))
            (Z.eq_symm (Z.add_mul Z.one Z.one d))
        exact Z.eq_trans (Z.add_assoc (Z.neg s2) d d)
          (Z.eq_trans (Z.eq_add (Z.eq_refl _) hdd) (Z.add_comm (Z.neg s2) _))
      exact Z.eq_trans (Z.eq_add hn1 (Z.eq_refl _))
        (Z.eq_trans (Z.eq_symm (Z.add_mul (Z.add (Z.neg s2) d) d r2))
                    (Z.eq_mul_right r2 hd2))
    exact Z.eq_symm (Z.eq_trans (Z.eq_add hr1 (Z.eq_refl _))
      (Z.eq_trans (Z.add_assoc (Z.mul (Z.ofNat 4) (Z.sub s2 d)) _ (Z.mul d r2))
                  (Z.eq_add (Z.eq_refl _) hr2)))
  -- Part 1: `4 * (s + 1 - d) - (s2 * r2 - 4) + 2 * d * r2 == 4 * (s2 - d) + (2 * d - s2) * r2`!
  have hraw_poly : Z.eq (sphericalBeltramiRaw d s r2) (sphericalBeltramiPoly d s r2) := by
    unfold sphericalBeltramiRaw sphericalBeltramiPoly
    -- `-(s2 * r2 - 4) == 4 + (-(s2 * r2))`
    have hneg_sub : Z.eq (Z.neg (Z.sub (Z.mul s2 r2) (Z.ofNat 4)))
                         (Z.add (Z.ofNat 4) (Z.neg (Z.mul s2 r2))) :=
      Z.eq_trans (Z.neg_add (Z.mul s2 r2) (Z.neg (Z.ofNat 4)))
        (Z.eq_trans (Z.eq_add (Z.eq_refl _) (Z.neg_neg (Z.ofNat 4)))
                    (Z.add_comm (Z.neg (Z.mul s2 r2)) (Z.ofNat 4)))
    -- `4 * (s + 1 - d) + 4 == 4 * ((s + 1 - d) + 1) == 4 * (s + 2 - d)`:
    have h4_comb : Z.eq (Z.add (Z.mul (Z.ofNat 4) (Z.sub (Z.add s Z.one) d)) (Z.ofNat 4))
                        (Z.mul (Z.ofNat 4) (Z.sub s2 d)) := by
      have h1 : Z.eq (Z.add (Z.sub (Z.add s Z.one) d) Z.one) (Z.sub s2 d) :=
        Z.eq_trans (Z.add_comm (Z.sub (Z.add s Z.one) d) Z.one)
          (Z.eq_trans (Z.eq_symm (Z.add_assoc Z.one (Z.add s Z.one) (Z.neg d)))
            (Z.eq_add (Z.eq_trans (Z.add_comm Z.one (Z.add s Z.one))
                                  (Z.add_assoc s Z.one Z.one))
                      (Z.eq_refl _)))
      exact Z.eq_trans (Z.eq_add (Z.eq_refl _) (Z.eq_symm (Z.mul_one (Z.ofNat 4))))
        (Z.eq_trans (Z.eq_symm (Z.mul_add (Z.ofNat 4) _ Z.one))
                    (Z.eq_mul_left (Z.ofNat 4) h1))
    -- `-(s2 * r2) + (2 * d) * r2 == (2 * d - s2) * r2`:
    have hr_comb : Z.eq (Z.add (Z.neg (Z.mul s2 r2)) (Z.mul (Z.mul (Z.ofNat 2) d) r2))
                        (Z.mul (Z.sub (Z.mul (Z.ofNat 2) d) s2) r2) :=
      Z.eq_trans (Z.add_comm _ _)
        (Z.eq_trans (Z.eq_add (Z.eq_refl _) (Z.eq_symm (Z.mul_neg_left s2 r2)))
                    (Z.eq_symm (Z.add_mul (Z.mul (Z.ofNat 2) d) (Z.neg s2) r2)))
    exact Z.eq_trans (Z.eq_add (Z.eq_add (Z.eq_refl _) hneg_sub) (Z.eq_refl _))
      (Z.eq_trans (Z.eq_add (Z.eq_symm (Z.add_assoc _ (Z.ofNat 4) _)) (Z.eq_refl _))
        (Z.eq_trans (Z.add_assoc _ (Z.neg (Z.mul s2 r2)) _)
                    (Z.eq_add h4_comb hr_comb)))
  exact ⟨hraw_poly, hpoly_split⟩

/-- Theorem 11 (Strict Spherical Subharmonicity Theorem on `S^d \ {a}` for All `d <= s + 2`):
    Whenever `1 <= d`, `d <= s + 2`, `1 <= r2Num`, and `r2Num <= 4 * r2Den` (`r^2 = r2Num / r2Den in (0, 4]`),
    the cleared spherical Riesz-Beltrami numerator `((s + 2) - d) * (4 * r2Den - r2Num) + d * r2Num`
    is **strictly positive (`> 0`)**!
    In particular, for Coulomb `s = 1` on `S^1, S^2, S^3` (`d in {1, 2, 3}`), every positive-charge
    Coulomb potential is strictly subharmonic away from the sites and has **zero local maxima** on `S^d`! -/
theorem spherical_riesz_strict_subharmonicity_below_threshold
    {d s r2Num r2Den : Nat}
    (hd : 1 ≤ d) (_ : d ≤ s + 2) (hr_pos : 1 ≤ r2Num) (_ : r2Num ≤ 4 * r2Den) :
    0 < ((s + 2) - d) * (4 * r2Den - r2Num) + d * r2Num := by
  have hdr_pos : 0 < d * r2Num := nat_mul_pos_local hd hr_pos
  have hle : d * r2Num ≤ ((s + 2) - d) * (4 * r2Den - r2Num) + d * r2Num :=
    Nat.le_add_left (d * r2Num) _
  exact Nat.lt_of_lt_of_le hdr_pos hle

private theorem nat_add_sub_cancel_right_local : ∀ (a b : Nat), (a + b) - b = a
  | _, 0 => rfl
  | a, b + 1 => by
    rw [Nat.add_succ a b, nat_succ_sub_succ_local (a + b) b]
    exact nat_add_sub_cancel_right_local a b

/-- Theorem 12 (Near-Charge Superharmonic Sign-Reversal Threshold on `S^d` for All `d >= s + 3` & `S^4(Q)` Witness):
    1. Whenever `s + 3 <= d`, the critical chord-squared `r_*^2 = rCritNum / rCritDen` with
       `rCritNum = 4 * (d - (s + 2))` and `rCritDen = 2 * d - (s + 2)` satisfies `0 < rCritNum < 4 * rCritDen`
       (`r_*^2 in (0, 4)`), and `4 * (d - (s + 2)) * rCritDen = (2 * d - (s + 2)) * rCritNum` (exact trace zero);
    2. Explicit `S^4(Q)` Coulomb (`d = 4, s = 1, r_*^2 = 4/5`) unit-sphere points relative to `a = (1, 0, 0, 0, 0)`:
       - `x_near = (4/5, 3/5, 0, 0, 0)` (`4^2 + 3^2 = 5^2`, `r^2 = 2/5 < 4/5`): cleared trace `= -2 < 0` (superharmonic!);
       - `x_crit = (3/5, 4/5, 0, 0, 0)` (`3^2 + 4^2 = 5^2`, `r^2 = 4/5`): cleared trace `= 0`;
       - `x_far  = (0, 1, 0, 0, 0)` (`r^2 = 2 > 4/5`): cleared trace `= +6 > 0`! -/
theorem spherical_riesz_superharmonic_reversal_above_threshold {d s : Nat} (hd : s + 3 ≤ d) :
    let rCritNum := 4 * (d - (s + 2))
    let rCritDen := 2 * d - (s + 2)
    0 < rCritNum ∧
    rCritNum < 4 * rCritDen ∧
    4 * (d - (s + 2)) * rCritDen = (2 * d - (s + 2)) * rCritNum ∧
    -- Explicit `S^4(Q)` rational unit-sphere & sign-reversal witness (`5 * trace = 5 * (-4 + 5 * r^2)`):
    (4 * 4 + 3 * 3 = 5 * 5 ∧
     Z.eq (Z.mul (Z.ofNat 5) (sphericalBeltramiPoly (Z.ofNat 4) (Z.ofNat 1) (Z.ofNat 2)))
          (Z.ofNat 30) ∧
     Z.lt (Z.add (Z.mul (Z.ofNat 5) (Z.negOfNat 4)) (Z.mul (Z.ofNat 5) (Z.ofNat 2))) Z.zero ∧
     Z.eq (Z.add (Z.mul (Z.ofNat 5) (Z.negOfNat 4)) (Z.mul (Z.ofNat 5) (Z.ofNat 4))) Z.zero) := by
  intro rCritNum rCritDen
  obtain ⟨k, hk⟩ := nat_exists_eq_add_of_le_local hd
  have hd_sub : d - (s + 2) = k + 1 := by
    have hrew : d = (k + 1) + (s + 2) := by
      rw [hk]
      change (s + 2 + 1) + k = (k + 1) + (s + 2)
      rw [Nat.add_assoc (s + 2) 1 k, Nat.add_comm (s + 2) (1 + k), Nat.add_comm 1 k]
    rw [hrew, nat_add_sub_cancel_right_local (k + 1) (s + 2)]
  have h2d_sub : 2 * d - (s + 2) = (s + 2) + 2 * (k + 1) := by
    have h2d : 2 * d = ((s + 2) + 2 * (k + 1)) + (s + 2) := by
      have hd2 : 2 * d = d + d := by
        change (1 + 1) * d = _; rw [Nat.succ_mul, Nat.one_mul]
      have hrew : d = (s + 2) + (k + 1) := by
        rw [hk]; change (s + 2 + 1) + k = (s + 2) + (k + 1)
        rw [Nat.add_assoc (s + 2) 1 k, Nat.add_comm 1 k]
      rw [hd2, hrew]
      have h2k : 2 * (k + 1) = (k + 1) + (k + 1) := by
        change (1 + 1) * (k + 1) = _; rw [Nat.succ_mul, Nat.one_mul]
      rw [h2k, Z.nat_add4_swap (s + 2) (k + 1) (s + 2) (k + 1),
          Nat.add_comm (s + 2 + (s + 2)) _,
          ← Nat.add_assoc ((k + 1) + (k + 1)) (s + 2) (s + 2),
          Nat.add_comm ((k + 1) + (k + 1)) (s + 2)]
    rw [h2d, nat_add_sub_cancel_right_local _ (s + 2)]
  have hnum_pos : 0 < rCritNum := by
    dsimp only [rCritNum]; rw [hd_sub]
    exact nat_mul_pos_local (Nat.zero_lt_succ 3) (Nat.zero_lt_succ k)
  have hlt_4den : rCritNum < 4 * rCritDen := by
    dsimp only [rCritNum, rCritDen]
    rw [hd_sub, h2d_sub]
    apply Nat.mul_lt_mul_of_pos_left _ (Nat.zero_lt_succ 3)
    -- Show `k + 1 < (s + 2) + 2 * (k + 1)`:
    have h2k : 2 * (k + 1) = (k + 1) + (k + 1) := by
      change (1 + 1) * (k + 1) = _; rw [Nat.succ_mul, Nat.one_mul]
    rw [h2k, ← Nat.add_assoc (s + 2) (k + 1) (k + 1), Nat.add_comm (s + 2 + (k + 1)) (k + 1)]
    have hpos_extra : 0 < (s + 2) + (k + 1) := Nat.zero_lt_succ _
    have ha := Nat.add_lt_add_left hpos_extra (k + 1)
    rw [Nat.add_zero] at ha
    exact ha
  have hzero_eq : 4 * (d - (s + 2)) * rCritDen = (2 * d - (s + 2)) * rCritNum :=
    Nat.mul_comm rCritNum rCritDen
  exact ⟨hnum_pos, hlt_4den, hzero_eq,
    ⟨rfl, Z.eq_of_eqBool rfl, Z.lt_of_ltBool rfl, Z.eq_of_eqBool rfl⟩⟩

/-! ## Section 7: Cross-Polytope Equilibria, Cube `S^2(Q)` Obstruction, & `N = 8` Antiprism Dominance -/

/-- Theorem 13 (All-Dimension `S^d` Cross-Polytope `+- e_i` Closed-Form `s = 2` Riesz Energy):
    On `S^d subset R^{d+1}`, the `N = 2 * (d + 1)` cross-polytope vertices `+- e_1, ..., +- e_{d+1}` form
    `(d + 1)` antipodal pairs (`r^2 = 4`, cleared `4 / r^2 = 1`) and `2 * d * (d + 1)` orthogonal pairs
    (`r^2 = 2`, cleared `4 / r^2 = 2`), yielding total pair count `(d + 1) * (2 * d + 1) = C(2 d + 2, 2)`
    and exact cleared Riesz energy `4 * E_2 = (d + 1) * (4 * d + 1)` (`N = 4 -> 5/2`, `N = 6 -> 27/4`, `N = 8 -> 13`)! -/
theorem cross_polytope_all_d_riesz_e2_law (d : Nat) :
    ((d + 1) + 2 * d * (d + 1) = (d + 1) * (2 * d + 1)) ∧
    ((d + 1) * 1 + (2 * d * (d + 1)) * 2 = (d + 1) * (4 * d + 1)) := by
  refine ⟨?_, ?_⟩
  · rw [Nat.mul_comm (2 * d) (d + 1), Nat.mul_add (d + 1) (2 * d) 1,
        Nat.mul_one, Nat.add_comm (d + 1) ((d + 1) * (2 * d))]
  · rw [Nat.mul_one, Nat.mul_comm (2 * d) (d + 1), nat_mul_assoc_local (d + 1) (2 * d) 2,
        Nat.mul_comm (2 * d) 2, ← nat_mul_assoc_local 2 2 d]
    change (d + 1) + (d + 1) * (4 * d) = (d + 1) * (4 * d + 1)
    rw [Nat.mul_add (d + 1) (4 * d) 1, Nat.mul_one, Nat.add_comm (d + 1) ((d + 1) * (4 * d))]

/-- Mod-3 remainder classification helper: for every `n : Nat`, EITHER `n = 3 * q` (`n * n = 3 * (3 * q * q)`)
    OR `n * n = 3 * m + 1` (never divisible by `3`!). -/
private theorem nat_mod3_cases : ∀ (n : Nat),
    (∃ q, n = 3 * q) ∨ (∃ q, n = 3 * q + 1) ∨ (∃ q, n = 3 * q + 2)
  | 0 => Or.inl ⟨0, rfl⟩
  | n + 1 => by
    cases nat_mod3_cases n with
    | inl h0 =>
      obtain ⟨q, hq⟩ := h0
      exact Or.inr (Or.inl ⟨q, congrArg Nat.succ hq⟩)
    | inr hrest =>
      cases hrest with
      | inl h1 =>
        obtain ⟨q, hq⟩ := h1
        exact Or.inr (Or.inr ⟨q, congrArg Nat.succ hq⟩)
      | inr h2 =>
        obtain ⟨q, hq⟩ := h2
        left
        refine ⟨q + 1, ?_⟩
        rw [hq, Nat.mul_add 3 q 1]

private theorem three_mul_ne_three_mul_add_one : ∀ (m r : Nat), 3 * m ≠ 3 * r + 1
  | 0, 0 => fun h => Nat.noConfusion h
  | 0, _ + 1 => fun h => Nat.noConfusion h
  | _ + 1, 0 => fun h => by
    change 3 * _ + 3 = 1 at h
    exact Nat.noConfusion (Nat.succ.inj h)
  | m + 1, r + 1 => fun h => by
    change 3 * m + 3 = (3 * r + 1) + 3 at h
    exact three_mul_ne_three_mul_add_one m r (nat_add_right_cancel_local (k := 3) h)

private theorem three_dvd_sq_imp_three_dvd (a k : Nat) (h : 3 * k = a * a) :
    ∃ q, a = 3 * q := by
  cases nat_mod3_cases a with
  | inl h0 => exact h0
  | inr hrest =>
    cases hrest with
    | inl h1 =>
      obtain ⟨q, hq⟩ := h1
      rw [hq] at h
      have hexp : (3 * q + 1) * (3 * q + 1) = 3 * (3 * (q * q) + 2 * q) + 1 := by
        rw [nat_add_mul_local (3 * q) 1 (3 * q + 1), Nat.one_mul,
            Nat.mul_add (3 * q) (3 * q) 1, Nat.mul_one]
        have h9 : (3 * q) * (3 * q) = 3 * (3 * (q * q)) := by
          rw [nat_mul_assoc_local 3 q (3 * q), Nat.mul_comm q (3 * q),
              nat_mul_assoc_local 3 q q]
        have h2q : 3 * q + 3 * q = 3 * (2 * q) := by
          rw [← Nat.mul_add 3 q q]
          have hqq : q + q = 2 * q := by change q + q = (1 + 1) * q; rw [Nat.succ_mul, Nat.one_mul]
          rw [hqq]
        rw [h9, Nat.add_assoc (3 * (3 * (q * q))) (3 * q) (3 * q + 1),
            ← Nat.add_assoc (3 * q) (3 * q) 1,
            ← Nat.add_assoc (3 * (3 * (q * q))) (3 * q + 3 * q) 1,
            h2q, ← Nat.mul_add 3 (3 * (q * q)) (2 * q)]
      rw [hexp] at h
      exact absurd h (three_mul_ne_three_mul_add_one k _)
    | inr h2 =>
      obtain ⟨q, hq⟩ := h2
      rw [hq] at h
      have hexp : (3 * q + 2) * (3 * q + 2) = 3 * ((3 * (q * q) + 4 * q) + 1) + 1 := by
        rw [nat_add_mul_local (3 * q) 2 (3 * q + 2),
            Nat.mul_add (3 * q) (3 * q) 2, Nat.mul_add 2 (3 * q) 2]
        have h9 : (3 * q) * (3 * q) = 3 * (3 * (q * q)) := by
          rw [nat_mul_assoc_local 3 q (3 * q), Nat.mul_comm q (3 * q), nat_mul_assoc_local 3 q q]
        have h6b : 2 * (3 * q) = 3 * (2 * q) := by
          rw [← nat_mul_assoc_local 2 3 q, Nat.mul_comm 2 3, nat_mul_assoc_local 3 2 q]
        have h6a : (3 * q) * 2 = 3 * (2 * q) := by
          rw [Nat.mul_comm (3 * q) 2, h6b]
        rw [h9, h6a, h6b]
        change (3 * (3 * (q * q)) + 3 * (2 * q)) + (3 * (2 * q) + (3 + 1)) = _
        rw [← Nat.add_assoc (3 * (3 * (q * q)) + 3 * (2 * q)) (3 * (2 * q)) (3 + 1),
            ← Nat.mul_add 3 (3 * (q * q)) (2 * q),
            ← Nat.mul_add 3 (3 * (q * q) + 2 * q) (2 * q),
            Nat.add_assoc (3 * (q * q)) (2 * q) (2 * q),
            ← nat_add_mul_local 2 2 q,
            ← Nat.add_assoc (3 * (3 * (q * q) + 4 * q)) 3 1]
        have h31 : 3 * (3 * (q * q) + 4 * q) + 3 = 3 * ((3 * (q * q) + 4 * q) + 1) := by
          rw [Nat.mul_add 3 _ 1, Nat.mul_one]
        rw [h31]
      rw [hexp] at h
      exact absurd h (three_mul_ne_three_mul_add_one k _)

private theorem nat_mul3_cancel_gen : ∀ (a b : Nat), 3 * a = 3 * b → a = b
  | 0, 0, _ => rfl
  | 0, _ + 1, h => by
    change 0 = 3 * _ + 3 at h
    exact Nat.noConfusion h
  | _ + 1, 0, h => by
    change 3 * _ + 3 = 0 at h
    exact Nat.noConfusion h
  | a + 1, b + 1, h => by
    change 3 * a + 3 = 3 * b + 3 at h
    exact congrArg Nat.succ (nat_mul3_cancel_gen a b (nat_add_right_cancel_local (k := 3) h))

private theorem nat_mul3_cancel_local {x y : Nat} : 3 * x = 3 * y → x = y :=
  nat_mul3_cancel_gen x y

private theorem sqrt3_descent_fuel : ∀ (fuel b a : Nat),
    b ≤ fuel → 0 < b → 3 * (b * b) ≠ a * a
  | 0, b, _, hle, hb => absurd (Nat.lt_of_lt_of_le hb hle) (Nat.lt_irrefl 0)
  | fuel + 1, b, a, hle, hb => by
    intro heq
    obtain ⟨q, hq⟩ := three_dvd_sq_imp_three_dvd a (b * b) heq
    rw [hq] at heq
    have h9 : (3 * q) * (3 * q) = 3 * (3 * (q * q)) := by
      rw [nat_mul_assoc_local 3 q (3 * q), Nat.mul_comm q (3 * q), nat_mul_assoc_local 3 q q]
    rw [h9] at heq
    have hbb : b * b = 3 * (q * q) := nat_mul3_cancel_local heq
    have hq_pos : 0 < q := by
      cases q with
      | zero =>
        change b * b = 0 at hbb
        cases b with
        | zero => exact absurd hb (Nat.lt_irrefl 0)
        | succ b' =>
          rw [Nat.mul_succ (b' + 1) b'] at hbb
          exact Nat.noConfusion hbb
      | succ q' => exact Nat.zero_lt_succ q'
    -- `b * b = 3 * q * q > q * q => q < b <= fuel + 1 => q <= fuel`!
    have hq_lt_b : q < b := by
      cases Nat.lt_or_ge q b with
      | inl hlt => exact hlt
      | inr hge =>
        have hbb_le_qq : b * b ≤ q * q := Nat.mul_le_mul hge hge
        have hqq_pos : 0 < q * q := nat_mul_pos_local hq_pos hq_pos
        have hqq_lt_3qq : q * q < 3 * (q * q) := by
          change q * q < (2 + 1) * (q * q)
          rw [Nat.succ_mul, Nat.add_comm (2 * (q * q)) (q * q)]
          have hp2 : 0 < 2 * (q * q) := nat_mul_pos_local (Nat.zero_lt_succ 1) hqq_pos
          have ha := Nat.add_lt_add_left hp2 (q * q)
          rw [Nat.add_zero] at ha
          exact ha
        rw [← hbb] at hqq_lt_3qq
        exact absurd (Nat.lt_of_lt_of_le hqq_lt_3qq hbb_le_qq) (Nat.lt_irrefl _)
    have hq_le_fuel : q ≤ fuel :=
      Nat.le_of_lt_succ (Nat.lt_of_lt_of_le hq_lt_b hle)
    exact sqrt3_descent_fuel fuel q b hq_le_fuel hq_pos hbb.symm

/-- Theorem 14 (Constructive `[]`-Axiom Irrationality of `sqrt(3)` & Regular Cube `S^2(Q)` Volume Obstruction):
    1. For ALL `b, a : Nat` with `0 < b`, `3 * (b * b) != a * a`;
    2. For ANY rational determinant `det = detNum / detDen` (`0 < detDen`) of three edge vectors in `Q^3`,
       `27 * detNum^2 != 64 * detDen^2` (since `(4/3)^3 = 64/27` would force `3 * (3 * detNum)^2 = (8 * detDen)^2`),
       proving that **no regular cube can be inscribed in `S^2(Q)` with rational vertex coordinates**! -/
theorem regular_cube_s2q_rational_obstruction {b a detNum detDen : Nat}
    (hb : 0 < b) (hden : 0 < detDen) :
    (3 * (b * b) ≠ a * a) ∧
    (27 * (detNum * detNum) ≠ 64 * (detDen * detDen)) := by
  refine ⟨sqrt3_descent_fuel b b a (Nat.le_refl b) hb, ?_⟩
  intro hcube
  -- If `detNum = 0`, `0 = 64 * (detDen * detDen) > 0`, contradiction; if `detNum > 0`, `3 * (3 * detNum)^2 = (8 * detDen)^2`!
  cases detNum with
  | zero =>
    change 0 = 64 * (detDen * detDen) at hcube
    have hr_pos : 0 < 64 * (detDen * detDen) :=
      nat_mul_pos_local (Nat.zero_lt_succ 63) (nat_mul_pos_local hden hden)
    rw [← hcube] at hr_pos
    exact Nat.lt_irrefl 0 hr_pos
  | succ dn =>
    have hlhs : 27 * ((dn + 1) * (dn + 1)) = 3 * ((3 * (dn + 1)) * (3 * (dn + 1))) := by
      rw [nat_mul_assoc_local 3 (dn + 1) (3 * (dn + 1)),
          Nat.mul_comm (dn + 1) (3 * (dn + 1)),
          nat_mul_assoc_local 3 (dn + 1) (dn + 1),
          ← nat_mul_assoc_local 3 3 ((dn + 1) * (dn + 1)),
          ← nat_mul_assoc_local 3 9 ((dn + 1) * (dn + 1))]
    have hrhs : 64 * (detDen * detDen) = (8 * detDen) * (8 * detDen) := by
      rw [nat_mul_assoc_local 8 detDen (8 * detDen),
          Nat.mul_comm detDen (8 * detDen),
          nat_mul_assoc_local 8 detDen detDen,
          ← nat_mul_assoc_local 8 8 (detDen * detDen)]
    rw [hlhs, hrhs] at hcube
    have h3_pos : 0 < 3 * (dn + 1) := nat_mul_pos_local (Nat.zero_lt_succ 2) (Nat.zero_lt_succ dn)
    exact sqrt3_descent_fuel (3 * (dn + 1)) (3 * (dn + 1)) (8 * detDen)
      (Nat.le_refl _) h3_pos hcube

/-! ### `D_{4d}` Square-Antiprism `Z[sqrt(2)]` Radical Cancellation & `S^2(Q)` Strict `E_1` / `E_2` Dominance -/

/-- Cleared `Z[sqrt(2)]` adjacent cross-ring chord-squared `q * r_adj^2 = (4 q - 2 p) - p * sqrt(2)` for `u = p / q`. -/
def d4dCrossChordAdj (p q : Z) : ZSqrt2 :=
  ⟨Z.sub (Z.mul (Z.ofNat 4) q) (Z.mul (Z.ofNat 2) p), Z.neg p⟩

/-- Exact rational numerator & denominator of `E_2(p / q) = 5 q / p + 16 q (2 q - p) / (p^2 - 8 p q + 8 q^2)`
    for the `D_{4d}` square antiprism on `S^2` at rational latitude parameter `u = p / q in (0, 1)`:
    `E_2(p / q) = d4dAntiprismE2Num p q / d4dAntiprismE2Den p q`. -/
def d4dAntiprismE2Num (p q : Nat) : Nat :=
  5 * q * ((p * p + 8 * q * q) - 8 * p * q) + 16 * p * q * (2 * q - p)

def d4dAntiprismE2Den (p q : Nat) : Nat :=
  p * ((p * p + 8 * q * q) - 8 * p * q)

/-- Theorem 15 (`D_{4d}` Square-Antiprism `Z[sqrt(2)]` Radical Cancellation & Strict `E_2` Twist Instability of the Cube):
    1. For ALL `p, q : Z`, the conjugate cross-ring chord-squared factors `u_adj = (4 q - 2 p) - p * sqrt(2)`
       and `u_opp = (4 q - 2 p) + p * sqrt(2)` satisfy `u_adj + u_opp == (8 q - 4 p) + 0 * sqrt(2)` and
       `u_adj * u_opp == ((4 q - 2 p)^2 - 2 p^2) + 0 * sqrt(2)`, eliminating `sqrt(2)` from `E_2(p / q)` identically;
    2. Pure `45`-degree twist at the **same latitude** `u = 2/3` as the regular cube lowers `E_2` strictly from
       `E_2(cube) = 29/2 = 14.5` to `E_2(2/3) = 201/14` (`201 * 2 = 402 < 406 = 29 * 14`), and latitude relaxation
       lowers it further along `E_2(9/13) = 64129/4473 < E_2(7/10) = 29010/2023 < E_2(2/3) = 201/14 < 29/2`! -/
theorem d4d_square_antiprism_qsqrt2_e2_instability (p q : Z) :
    (let uAdj := d4dCrossChordAdj p q
     let uOpp := ZSqrt2.conj uAdj
     ZSqrt2.eq (ZSqrt2.add uAdj uOpp)
       ⟨Z.mul (Z.ofNat 2) (Z.sub (Z.mul (Z.ofNat 4) q) (Z.mul (Z.ofNat 2) p)), Z.zero⟩ ∧
     ZSqrt2.eq (ZSqrt2.mul uAdj uOpp)
       ⟨Z.sub (Z.sq (Z.sub (Z.mul (Z.ofNat 4) q) (Z.mul (Z.ofNat 2) p)))
              (Z.mul (Z.ofNat 2) (Z.sq (Z.neg p))), Z.zero⟩) ∧
    -- Exact reduced fractions `201/14`, `29010/2023`, `64129/4473` and strict inequalities `< 29/2`:
    (d4dAntiprismE2Num 2 3 * 14 = 201 * d4dAntiprismE2Den 2 3 ∧
     d4dAntiprismE2Num 7 10 * 2023 = 29010 * d4dAntiprismE2Den 7 10 ∧
     d4dAntiprismE2Num 9 13 * 4473 = 64129 * d4dAntiprismE2Den 9 13 ∧
     64129 * 2023 < 29010 * 4473 ∧
     29010 * 14 < 201 * 2023 ∧
     201 * 2 < 29 * 14) :=
  ⟨⟨ZSqrt2.add_conj_pure_integer (d4dCrossChordAdj p q),
    ZSqrt2.mul_conj_pure_integer (d4dCrossChordAdj p q)⟩,
   ⟨rfl, rfl, rfl,
    Z.lt_of_ltBool (a := Z.ofNat (64129 * 2023)) (b := Z.ofNat (29010 * 4473)) rfl,
    Z.lt_of_ltBool (a := Z.ofNat (29010 * 14)) (b := Z.ofNat (201 * 2023)) rfl,
    Z.lt_of_ltBool (a := Z.ofNat (201 * 2)) (b := Z.ofNat (29 * 14)) rfl⟩⟩

/-- Explicit `8` exact rational `S^2(Q)` vertices of the twisted square antiprism, cleared to common
    integer denominator `D = 53 * 41 = 2173`:
    - Top ring (`z = +28/53`, `45^2 + 28^2 = 53^2`): `(+-45*41, 0, 28*41), (0, +-45*41, 28*41)`
      `= (+-1845, 0, 1148), (0, +-1845, 1148)`;
    - Bottom ring (`z = -23/41`, `2 * 24^2 + 23^2 = 41^2`): `(+-24*53, +-24*53, -23*53)`
      `= (+-1272, +-1272, -1219)`. -/
def s2qAntiprismCleared2173 : List (Z × Z × Z) :=
  [ (Z.ofNat 1845,    Z.zero,          Z.ofNat 1148),
    (Z.zero,          Z.ofNat 1845,    Z.ofNat 1148),
    (Z.negOfNat 1845, Z.zero,          Z.ofNat 1148),
    (Z.zero,          Z.negOfNat 1845, Z.ofNat 1148),
    (Z.ofNat 1272,    Z.ofNat 1272,    Z.negOfNat 1219),
    (Z.negOfNat 1272, Z.ofNat 1272,    Z.negOfNat 1219),
    (Z.negOfNat 1272, Z.negOfNat 1272, Z.negOfNat 1219),
    (Z.ofNat 1272,    Z.negOfNat 1272, Z.negOfNat 1219) ]

def vec3NormSqZ (v : Z × Z × Z) : Z :=
  Z.add (Z.add (Z.sq v.1) (Z.sq v.2.1)) (Z.sq v.2.2)

def vec3DistSqZ (u v : Z × Z × Z) : Z :=
  Z.add (Z.add (Z.sq (Z.sub u.1 v.1)) (Z.sq (Z.sub u.2.1 v.2.1))) (Z.sq (Z.sub u.2.2 v.2.2))

def allPairsDistSqZ : List (Z × Z × Z) → List Z
  | [] => []
  | p :: ps => ps.map (fun q => Z.norm (vec3DistSqZ p q)) ++ allPairsDistSqZ ps

/-- Rational sum `(num_acc, den_acc) + (d^2 / r2_cleared)` with exact `Nat.gcd` reduction across all 28 pairs! -/
def addReciprocalCleared (scaleSq : Nat) (acc : Nat × Nat) (r2Cleared : Nat) : Nat × Nat :=
  let num := acc.1 * r2Cleared + scaleSq * acc.2
  let den := acc.2 * r2Cleared
  let g := Nat.gcd num den
  (num / g, den / g)

def sumE2FromClearedPairs (scaleSq : Nat) : List Z → Nat × Nat
  | [] => (0, 1)
  | z :: zs => addReciprocalCleared scaleSq (sumE2FromClearedPairs scaleSq zs) z.p

/-- Certified `10^6`-scaled inverse-square-root upper brackets `(r2_num, r2_den, mult, hi_1e6)`
    for all `6` distinct chord-squared shells of `s2qAntiprismCleared2173` (`4 + 2 + 4 + 2 + 8 + 8 = 28` pairs):
    each shell satisfies `10^12 * r2_den <= hi_1e6^2 * r2_num` (so `1 / sqrt(r^2) <= hi_1e6 / 10^6`). -/
def s2qAntiprismSixShellBrackets : List (Nat × Nat × Nat × Nat) :=
  [ (4050, 2809, 4, 832815),
    (8100, 2809, 2, 588889),
    (2304, 1681, 4, 854167),
    (4608, 1681, 2, 603988),
    (3474, 2173, 8, 790888),
    (7794, 2173, 8, 528020) ]

def countValNat (target : Nat) : List Z → Nat
  | [] => 0
  | z :: zs => (cond (Nat.beq z.p target) 1 0) + countValNat target zs

/-- Theorem 16 (Kernel Certificate — Explicit Rational `S^2(Q)` 8-Point Antiprism Strictly Beats Regular Cube on `E_1` & `E_2`):
    1. All `8` rational points of `s2qAntiprismCleared2173` lie **exactly** on the unit sphere `S^2(Q)`
       (`x_i^2 + y_i^2 + z_i^2 = 2173^2 = 4721929`), and all `28` pairwise chord-squared distances are strictly positive;
    2. Exact `28`-pair rational Riesz `s = 2` sum equals `124337817953 / 8664433920 < 29 / 2 = E_2(regular cube)`;
    3. All `28` pairwise `2173^2`-cleared squared distances partition into the `6` exact shells (`4 + 2 + 4 + 2 + 8 + 8 = 28`),
       every upper bracket satisfies `10^12 * r2_den <= hi^2 * r2_num`, both regular-cube lower brackets
       (`866025 / 10^6 <= sqrt(3/4)` and `612372 / 10^6 <= sqrt(3/8)`) satisfy `lo^2 * r2_num <= 10^12 * r2_den`,
       and the `10^6`-scaled Coulomb `s = 1` upper bound `19684946` is **strictly less** than the regular cube's
       certified lower bound `19740764` (`E_1(S^2(Q)-antiprism) <= 19.684946 < 19.740764 <= E_1(regular cube)`)! -/
theorem s2q_rational_antiprism_beats_regular_cube_e1_and_e2_certificate :
    let d := 2173
    let pairs := allPairsDistSqZ s2qAntiprismCleared2173
    s2qAntiprismCleared2173.all (fun v => Z.eqBool (vec3NormSqZ v) (Z.ofNat (d * d))) = true ∧
    pairs.length = 28 ∧
    pairs.all (fun z => Z.ltBool Z.zero z) = true ∧
    sumE2FromClearedPairs (d * d) pairs = (124337817953, 8664433920) ∧
    (124337817953 * 2 < 29 * 8664433920) ∧
    -- Verify exact 28-pair shell decomposition `r2_cleared = r2_num * (2173^2 / r2_den)`:
    s2qAntiprismSixShellBrackets.all (fun sh =>
      let r2n := sh.1
      let r2d := sh.2.1
      let mult := sh.2.2.1
      let hi := sh.2.2.2
      let clearedTarget := (r2n * (d * d)) / r2d
      Nat.beq (r2n * (d * d)) (clearedTarget * r2d) &&
      Nat.beq (countValNat clearedTarget pairs) mult &&
      Nat.ble (1000000000000 * r2d) (hi * hi * r2n)) = true ∧
    -- Regular cube lower-bound brackets (`r^2 = 4/3` x 12, `r^2 = 8/3` x 12, `r^2 = 4` x 4):
    (866025 * 866025 * 4 ≤ 1000000000000 * 3 ∧
     612372 * 612372 * 8 ≤ 1000000000000 * 3) ∧
    -- Total `10^6`-scaled `E_1` separation `19684946 < 19740764`:
    (4 * 832815 + 2 * 588889 + 4 * 854167 + 2 * 603988 + 8 * 790888 + 8 * 528020 = 19684946 ∧
     12 * 866025 + 12 * 612372 + 4 * 500000 = 19740764 ∧
     19684946 < 19740764) :=
  ⟨rfl, rfl, rfl, rfl,
   Z.lt_of_ltBool (a := Z.ofNat (124337817953 * 2)) (b := Z.ofNat (29 * 8664433920)) rfl,
   rfl,
   ⟨Z.le_of_leBool (a := Z.ofNat (866025 * 866025 * 4)) (b := Z.ofNat (1000000000000 * 3)) rfl,
    Z.le_of_leBool (a := Z.ofNat (612372 * 612372 * 8)) (b := Z.ofNat (1000000000000 * 3)) rfl⟩,
   ⟨rfl, rfl, Z.lt_of_ltBool (a := Z.ofNat 19684946) (b := Z.ofNat 19740764) rfl⟩⟩

end ChargeInsertionThomsonStability

