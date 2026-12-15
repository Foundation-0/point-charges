-- Adapted from Foundation-0/ground0 (3c9ba352), CoreInit/NatArith and IntDiffRing.
-- Combined modules, exposed helpers for auditing and omitted the polynomial normaliser.
/-
SPDX-License-Identifier: Apache-2.0

CoreInit.NatArith — Constructive zero-axiom `Nat` ring, subtraction, cancellation,
and order primitives for Pure-Init Lean 4.36.0.

Every theorem in this module depends on literally [] axioms (zero propext,
zero Classical.choice, zero Quot.sound, no placeholders).
-/

namespace CoreInit

/-- Two-argument congruence helper (zero axioms). -/
theorem congrArg2 {α β γ : Sort _} (f : α → β → γ) {a₁ a₂ : α} {b₁ b₂ : β}
    (ha : a₁ = a₂) (hb : b₁ = b₂) : f a₁ b₁ = f a₂ b₂ := by
  cases ha
  cases hb
  rfl

/-! ## Constructive `Nat` Addition & Multiplication -/

theorem nat_add_zero (n : Nat) : n + 0 = n := rfl

theorem nat_zero_add : ∀ n : Nat, 0 + n = n
  | 0 => rfl
  | n + 1 => congrArg Nat.succ (nat_zero_add n)

theorem nat_add_succ (a b : Nat) : a + (b + 1) = (a + b) + 1 := rfl

theorem nat_succ_add : ∀ a b : Nat, (a + 1) + b = (a + b) + 1
  | _, 0 => rfl
  | a, b + 1 => congrArg Nat.succ (nat_succ_add a b)

theorem nat_add_comm (a : Nat) : ∀ b : Nat, a + b = b + a
  | 0 => (nat_zero_add a).symm
  | b + 1 => Eq.trans (congrArg Nat.succ (nat_add_comm a b)) (nat_succ_add b a).symm

theorem nat_add_assoc (a b : Nat) : ∀ c : Nat, (a + b) + c = a + (b + c)
  | 0 => rfl
  | c + 1 => congrArg Nat.succ (nat_add_assoc a b c)

theorem nat_add_mid_swap (k b l : Nat) : k + (b + l) = b + (k + l) := by
  rw [← nat_add_assoc k b l, nat_add_comm k b, nat_add_assoc b k l]

theorem nat_add_four_swap (a k b l : Nat) : (a + k) + (b + l) = (a + b) + (k + l) := by
  rw [nat_add_assoc a k (b + l), nat_add_mid_swap k b l, ← nat_add_assoc a b (k + l)]

theorem nat_mul_zero (n : Nat) : n * 0 = 0 := rfl

theorem nat_zero_mul : ∀ n : Nat, 0 * n = 0
  | 0 => rfl
  | n + 1 => nat_zero_mul n

theorem nat_mul_succ (a b : Nat) : a * (b + 1) = a * b + a := rfl

theorem nat_succ_mul (a : Nat) : ∀ b : Nat, (a + 1) * b = a * b + b
  | 0 => rfl
  | b + 1 => by
    change (a + 1) * b + (a + 1) = (a * b + a) + (b + 1)
    rw [nat_succ_mul a b]
    change ((a * b + b) + a) + 1 = ((a * b + a) + b) + 1
    apply congrArg Nat.succ
    rw [nat_add_assoc, nat_add_comm b a, ← nat_add_assoc]

theorem nat_mul_comm (a : Nat) : ∀ b : Nat, a * b = b * a
  | 0 => (nat_zero_mul a).symm
  | b + 1 => by
    change a * b + a = (b + 1) * a
    rw [nat_mul_comm a b, nat_succ_mul]

theorem nat_mul_add (a b : Nat) : ∀ c : Nat, a * (b + c) = a * b + a * c
  | 0 => rfl
  | c + 1 => by
    change a * (b + c) + a = a * b + (a * c + a)
    rw [nat_mul_add a b c, nat_add_assoc]

theorem nat_add_mul_af (a b c : Nat) : (a + b) * c = a * c + b * c := by
  rw [nat_mul_comm (a + b) c, nat_mul_add c a b, nat_mul_comm c a, nat_mul_comm c b]

theorem nat_mul_assoc_af (a b : Nat) : ∀ c : Nat, (a * b) * c = a * (b * c)
  | 0 => rfl
  | c + 1 => by
    change (a * b) * c + a * b = a * (b * c + b)
    rw [nat_mul_assoc_af a b c, nat_mul_add]

theorem nat_mul_one (a : Nat) : a * 1 = a := nat_zero_add a

theorem nat_one_mul (a : Nat) : 1 * a = a := by
  rw [nat_mul_comm 1 a]
  exact nat_mul_one a

theorem nat_two_mul_af (n : Nat) : 2 * n = n + n := by
  rw [nat_succ_mul 1 n, nat_one_mul]

theorem nat_pow_zero_af (n : Nat) : n ^ 0 = 1 := rfl

theorem nat_pow_succ_af (n k : Nat) : n ^ (k + 1) = n ^ k * n := rfl

/-! ## Constructive `Nat` Subtraction & Cancellation -/

theorem nat_zero_sub : ∀ n : Nat, 0 - n = 0
  | 0 => rfl
  | n + 1 => by
    change Nat.pred (0 - n) = 0
    rw [nat_zero_sub n]
    rfl

theorem nat_succ_sub_succ (a : Nat) : ∀ b : Nat, (a + 1) - (b + 1) = a - b
  | 0 => rfl
  | b + 1 => by
    change Nat.pred ((a + 1) - (b + 1)) = Nat.pred (a - b)
    rw [nat_succ_sub_succ a b]

theorem nat_add_sub_cancel_af (a : Nat) : ∀ b : Nat, a + b - b = a
  | 0 => rfl
  | b + 1 => by
    change ((a + b) + 1) - (b + 1) = a
    rw [nat_succ_sub_succ]
    exact nat_add_sub_cancel_af a b

theorem nat_sub_self (a : Nat) : a - a = 0 := by
  have h := nat_add_sub_cancel_af 0 a
  rw [nat_zero_add] at h
  exact h

theorem nat_add_left_cancel_af : ∀ {a b c : Nat}, a + b = a + c → b = c
  | 0, b, c, h => by
    rw [nat_zero_add b, nat_zero_add c] at h
    exact h
  | a + 1, b, c, h => by
    rw [nat_succ_add a b, nat_succ_add a c] at h
    exact nat_add_left_cancel_af (Nat.succ.inj h)

theorem nat_add_right_cancel_af {a b k : Nat} (h : a + k = b + k) : a = b := by
  rw [nat_add_comm a k, nat_add_comm b k] at h
  exact nat_add_left_cancel_af h

theorem nat_add_sub_of_le_af : ∀ {a b : Nat}, a ≤ b → a + (b - a) = b
  | 0, b, _ => nat_zero_add b
  | a + 1, 0, h => False.elim (Nat.not_lt_zero a h)
  | a + 1, b + 1, h => by
    rw [nat_succ_sub_succ, nat_succ_add]
    exact congrArg Nat.succ (nat_add_sub_of_le_af (Nat.le_of_succ_le_succ h))

theorem nat_sub_add_cancel_af {a b : Nat} (h : b ≤ a) : (a - b) + b = a := by
  rw [nat_add_comm, nat_add_sub_of_le_af h]

theorem nat_sub_le_af : ∀ (a b : Nat), a - b ≤ a
  | a, 0 => Nat.le_refl a
  | 0, b + 1 => by
    rw [nat_zero_sub]
    exact Nat.le_refl 0
  | a + 1, b + 1 => by
    rw [nat_succ_sub_succ]
    exact Nat.le_trans (nat_sub_le_af a b) (Nat.le_succ a)

/-! ## Constructive `Nat` Order & Monotonicity -/

theorem nat_lt_or_ge_af : ∀ (a b : Nat), a < b ∨ b ≤ a
  | 0, 0 => Or.inr (Nat.le_refl 0)
  | 0, b + 1 => Or.inl (Nat.zero_lt_succ b)
  | a + 1, 0 => Or.inr (Nat.zero_le (a + 1))
  | a + 1, b + 1 =>
    match nat_lt_or_ge_af a b with
    | Or.inl h => Or.inl (Nat.succ_lt_succ h)
    | Or.inr h => Or.inr (Nat.succ_le_succ h)

theorem nat_le_of_add_le_add_left_af : ∀ {k a b : Nat}, k + a ≤ k + b → a ≤ b
  | 0, a, b, h => by
    rw [nat_zero_add a, nat_zero_add b] at h
    exact h
  | k + 1, a, b, h => by
    rw [nat_succ_add k a, nat_succ_add k b] at h
    exact nat_le_of_add_le_add_left_af (Nat.le_of_succ_le_succ h)

theorem nat_le_of_add_le_add_right_af {a b k : Nat} (h : a + k ≤ b + k) : a ≤ b := by
  rw [nat_add_comm a k, nat_add_comm b k] at h
  exact nat_le_of_add_le_add_left_af h

theorem nat_add_le_add_af {a b c d : Nat} (h1 : a ≤ b) (h2 : c ≤ d) : a + c ≤ b + d :=
  Nat.le_trans (Nat.add_le_add_right h1 c) (Nat.add_le_add_left h2 b)

theorem nat_mul_le_mul_left_af : ∀ (k : Nat) {a b : Nat}, a ≤ b → k * a ≤ k * b
  | 0, a, b, _ => by
    rw [nat_zero_mul a, nat_zero_mul b]
    exact Nat.le_refl 0
  | k + 1, a, b, h => by
    rw [nat_succ_mul k a, nat_succ_mul k b]
    exact nat_add_le_add_af (nat_mul_le_mul_left_af k h) h

theorem nat_mul_le_mul_right_af (k : Nat) {a b : Nat} (h : a ≤ b) : a * k ≤ b * k := by
  rw [nat_mul_comm a k, nat_mul_comm b k]
  exact nat_mul_le_mul_left_af k h

theorem nat_mul_lt_mul_right_af {p q d : Nat} (hpq : p < q) (hd : 0 < d) : p * d < q * d := by
  cases d with
  | zero => exact False.elim (Nat.lt_irrefl 0 hd)
  | succ k =>
    have h1 : p * k ≤ q * k := nat_mul_le_mul_right_af k (Nat.le_of_lt hpq)
    rw [nat_mul_succ, nat_mul_succ]
    exact Nat.lt_of_le_of_lt (Nat.add_le_add_right h1 p) (Nat.add_lt_add_left hpq (q * k))

theorem nat_mul_lt_mul_left_af {d p q : Nat} (hd : 0 < d) (hpq : p < q) : d * p < d * q := by
  rw [nat_mul_comm d p, nat_mul_comm d q]
  exact nat_mul_lt_mul_right_af hpq hd

theorem nat_lt_of_mul_lt_mul_left_af {q a b : Nat} (h : q * a < q * b) : a < b := by
  cases nat_lt_or_ge_af a b with
  | inl hlt => exact hlt
  | inr hge =>
    have hle : q * b ≤ q * a := nat_mul_le_mul_left_af q hge
    exact False.elim (Nat.lt_irrefl (q * a) (Nat.lt_of_lt_of_le h hle))

theorem nat_le_of_mul_le_mul_right_pos_af {c a b : Nat} (hc : 0 < c) (h : a * c ≤ b * c) :
    a ≤ b := by
  cases nat_lt_or_ge_af b a with
  | inl hlt =>
    have hstrict : b * c < a * c := nat_mul_lt_mul_right_af hlt hc
    exact False.elim (Nat.lt_irrefl (b * c) (Nat.lt_of_lt_of_le hstrict h))
  | inr hle => exact hle

theorem nat_mul_right_cancel_pos_af {a b c : Nat} (hc : 0 < c) (h : a * c = b * c) : a = b :=
  Nat.le_antisymm
    (nat_le_of_mul_le_mul_right_pos_af hc (Nat.le_of_eq h))
    (nat_le_of_mul_le_mul_right_pos_af hc (Nat.le_of_eq h.symm))

theorem nat_exists_eq_add_of_le {a b : Nat} (h : a ≤ b) : ∃ d : Nat, b = a + d :=
  ⟨b - a, (nat_add_sub_of_le_af h).symm⟩

end CoreInit
/-
SPDX-License-Identifier: Apache-2.0

CoreInit.IntDiffRing — Constructive Grothendieck difference-pair `Int` ring,
order and square inequalities
for Pure-Init Lean 4.36.0.

Every theorem in this module depends on literally [] axioms.
-/


namespace CoreInit

/-! ## Part 1: Grothendieck Difference-Pair Construction `D p n := Int.subNatNat p n` -/

/-- Canonical Grothendieck difference pair encoding `p - n : Int`. -/
def D (p n : Nat) : Int := Int.subNatNat p n

theorem d_pos (p : Nat) : D p 0 = Int.ofNat p := by
  unfold D Int.subNatNat
  rw [nat_zero_sub]
  rfl

theorem d_neg_ofNat (n : Nat) : D 0 (n + 1) = Int.negSucc n := rfl

theorem d_succ_succ (p n : Nat) : D (p + 1) (n + 1) = D p n := by
  unfold D Int.subNatNat
  rw [nat_succ_sub_succ]
  cases h : n - p with
  | zero => rw [nat_succ_sub_succ]
  | succ _ => rfl

theorem d_add_add (p n : Nat) : ∀ k : Nat, D (p + k) (n + k) = D p n
  | 0 => rfl
  | k + 1 => by
    rw [nat_add_succ p k, nat_add_succ n k, d_succ_succ]
    exact d_add_add p n k

theorem d_pos_shift (k n : Nat) : D (n + k) n = Int.ofNat k := by
  rw [nat_add_comm n k]
  have h := d_add_add k 0 n
  rw [nat_zero_add] at h
  rw [h, d_pos]

theorem d_neg_shift (p k : Nat) : D p (p + (k + 1)) = Int.negSucc k := by
  have h := d_add_add 0 (k + 1) p
  rw [nat_zero_add, nat_add_comm (k + 1) p] at h
  rw [h]
  rfl

theorem d_self_zero (p : Nat) : D p p = 0 := by
  have h := d_pos_shift 0 p
  rw [nat_add_zero] at h
  exact h

theorem d_decomp (p n : Nat) :
    (∃ k : Nat, p = n + k ∧ D p n = Int.ofNat k) ∨
    (∃ k : Nat, n = p + (k + 1) ∧ D p n = Int.negSucc k) := by
  cases nat_lt_or_ge_af p n with
  | inl hlt =>
    have hsub : p + (n - p) = n := nat_add_sub_of_le_af (Nat.le_of_lt hlt)
    cases hnp : n - p with
    | zero =>
      rw [hnp, nat_add_zero] at hsub
      rw [hsub] at hlt
      exact False.elim (Nat.lt_irrefl n hlt)
    | succ k =>
      rw [hnp] at hsub
      refine Or.inr ⟨k, hsub.symm, ?_⟩
      rw [← hsub]
      exact d_neg_shift p k
  | inr hle =>
    have hsub : n + (p - n) = p := nat_add_sub_of_le_af hle
    have hdk : D p n = Int.ofNat (p - n) := by
      have h := d_pos_shift (p - n) n
      rw [hsub] at h
      exact h
    exact Or.inl ⟨p - n, hsub.symm, hdk⟩

theorem d_eq_of_cross {a b c d : Nat} (h : a + d = c + b) : D a b = D c d := by
  have h1 : D (a + d) (b + d) = D a b := d_add_add a b d
  have h2 : D (c + b) (d + b) = D c d := d_add_add c d b
  rw [← h1, h, nat_add_comm b d, h2]

theorem int_eq_D (x : Int) : ∃ p n : Nat, x = D p n := by
  cases x with
  | ofNat p => exact ⟨p, 0, (d_pos p).symm⟩
  | negSucc n => exact ⟨0, n + 1, rfl⟩

theorem d_add_ofNat (a b : Nat) : Int.ofNat a + Int.ofNat b = D (a + b) 0 := by
  rw [d_pos]
  rfl

theorem pos_add_neg_d (a b : Nat) : Int.ofNat a + Int.negSucc b = D a (b + 1) := rfl
theorem neg_add_pos_d (a b : Nat) : Int.negSucc a + Int.ofNat b = D b (a + 1) := rfl

theorem neg_add_neg_d (a b : Nat) :
    Int.negSucc a + Int.negSucc b = D 0 ((a + 1) + (b + 1)) := by
  have h1 : (a + 1) + (b + 1) = (a + b + 1) + 1 := by
    rw [nat_add_assoc a 1 (b + 1), nat_add_comm 1 (b + 1), ← nat_add_assoc a (b + 1) 1,
        ← nat_add_assoc a b 1]
  rw [h1, d_neg_ofNat]
  rfl

theorem d_add (a b c d : Nat) : D a b + D c d = D (a + c) (b + d) := by
  cases d_decomp a b with
  | inl h1 =>
    rcases h1 with ⟨k, hk, hdk⟩
    cases d_decomp c d with
    | inl h2 =>
      rcases h2 with ⟨l, hl, hdl⟩
      rw [hdk, hdl, d_add_ofNat]
      apply d_eq_of_cross
      rw [hk, hl, nat_add_zero, nat_add_four_swap b k d l, nat_add_comm (k + l) (b + d)]
    | inr h2 =>
      rcases h2 with ⟨l, hl, hdl⟩
      rw [hdk, hdl, pos_add_neg_d]
      apply d_eq_of_cross
      rw [hk, hl, ← nat_add_assoc k b (c + (l + 1)), nat_add_comm k b,
          ← nat_add_assoc (b + k) c (l + 1)]
  | inr h1 =>
    rcases h1 with ⟨k, hk, hdk⟩
    cases d_decomp c d with
    | inl h2 =>
      rcases h2 with ⟨l, hl, hdl⟩
      rw [hdk, hdl, neg_add_pos_d]
      apply d_eq_of_cross
      rw [hk, hl, nat_add_comm l (a + (k + 1) + d), nat_add_assoc (a + (k + 1)) d l,
          nat_add_assoc a (k + 1) (d + l), nat_add_comm (k + 1) (d + l),
          ← nat_add_assoc a (d + l) (k + 1)]
    | inr h2 =>
      rcases h2 with ⟨l, hl, hdl⟩
      rw [hdk, hdl, neg_add_neg_d]
      apply d_eq_of_cross
      rw [hk, hl, nat_zero_add, nat_add_four_swap a (k + 1) c (l + 1)]

theorem d_neg (a b : Nat) : -(D a b) = D b a := by
  cases d_decomp a b with
  | inl h =>
    rcases h with ⟨k, hk, hdk⟩
    rw [hdk]
    cases k with
    | zero =>
      rw [nat_add_zero] at hk
      rw [hk, d_self_zero]
      rfl
    | succ k =>
      rw [hk, d_neg_shift b k]
      rfl
  | inr h =>
    rcases h with ⟨k, hk, hdk⟩
    rw [hdk, hk, d_pos_shift (k + 1) a]
    rfl

theorem pos_mul_pos_d (a b : Nat) : Int.ofNat a * Int.ofNat b = D (a * b) 0 := by
  rw [d_pos]
  rfl

theorem pos_mul_neg_d (a b : Nat) : Int.ofNat a * Int.negSucc b = D 0 (a * (b + 1)) := by
  cases a with
  | zero =>
    rw [nat_zero_mul, d_pos]
    change Int.negOfNat (0 * (b + 1)) = Int.ofNat 0
    rw [nat_zero_mul]
    rfl
  | succ a =>
    have hmul : (a + 1) * (b + 1) = (a * (b + 1) + b) + 1 := by
      rw [nat_add_mul_af a 1 (b + 1), nat_one_mul, ← nat_add_assoc]
    rw [hmul, d_neg_ofNat]
    change Int.negOfNat ((a + 1) * (b + 1)) = Int.negSucc (a * (b + 1) + b)
    rw [hmul]
    rfl

theorem neg_mul_pos_d (a b : Nat) : Int.negSucc a * Int.ofNat b = D 0 ((a + 1) * b) := by
  cases b with
  | zero =>
    rw [nat_mul_zero, d_pos]
    rfl
  | succ b =>
    have hmul : (a + 1) * (b + 1) = ((a + 1) * b + a) + 1 := by
      rw [nat_mul_succ, ← nat_add_assoc]
    rw [hmul, d_neg_ofNat]
    change Int.negOfNat ((a + 1) * (b + 1)) = Int.negSucc ((a + 1) * b + a)
    rw [hmul]
    rfl

theorem neg_mul_neg_d (a b : Nat) :
    Int.negSucc a * Int.negSucc b = D ((a + 1) * (b + 1)) 0 := by
  rw [d_pos]
  rfl

theorem d_mul (a b c d : Nat) : D a b * D c d = D (a * c + b * d) (a * d + b * c) := by
  cases d_decomp a b with
  | inl h1 =>
    rcases h1 with ⟨k, hk, hdk⟩
    cases d_decomp c d with
    | inl h2 =>
      rcases h2 with ⟨l, hl, hdl⟩
      rw [hdk, hdl, pos_mul_pos_d]
      apply d_eq_of_cross
      rw [hk, hl, nat_add_zero, nat_add_mul_af b k (d + l), nat_mul_add b d l,
          nat_mul_add k d l, nat_add_mul_af b k d]
      have hL : k * l + (b * d + k * d + (b * d + b * l)) =
                (b * d + b * d) + (b * l + (k * d + k * l)) := by
        rw [nat_add_comm (k * l),
            nat_add_assoc (b * d + k * d) (b * d + b * l) (k * l),
            nat_add_assoc (b * d) (k * d) ((b * d + b * l) + k * l),
            nat_add_assoc (b * d) (b * l) (k * l),
            nat_add_mid_swap (k * d) (b * d) (b * l + k * l),
            ← nat_add_assoc (b * d) (b * d) (k * d + (b * l + k * l)),
            nat_add_mid_swap (k * d) (b * l) (k * l)]
      have hR : (b * d + b * l + (k * d + k * l)) + b * d =
                (b * d + b * d) + (b * l + (k * d + k * l)) := by
        rw [nat_add_comm (b * d + b * l + (k * d + k * l)) (b * d),
            ← nat_add_assoc (b * d) (b * d + b * l) (k * d + k * l),
            ← nat_add_assoc (b * d) (b * d) (b * l),
            nat_add_assoc (b * d + b * d) (b * l) (k * d + k * l)]
      rw [hL, hR]
    | inr h2 =>
      rcases h2 with ⟨l, hl, hdl⟩
      rw [hdk, hdl, pos_mul_neg_d]
      apply d_eq_of_cross
      rw [hk, hl, nat_zero_add, nat_add_mul_af b k (c + (l + 1)), nat_mul_add b c (l + 1),
          nat_mul_add k c (l + 1), nat_add_mul_af b k c]
      rw [nat_add_comm (b * c + b * (l + 1) + (k * c + k * (l + 1))) (b * c),
          ← nat_add_assoc (b * c) (b * c + b * (l + 1)) (k * c + k * (l + 1)),
          ← nat_add_assoc (b * c + (b * c + b * (l + 1))) (k * c) (k * (l + 1)),
          nat_add_comm (b * c + (b * c + b * (l + 1))) (k * c),
          ← nat_add_assoc (k * c) (b * c) (b * c + b * (l + 1)),
          nat_add_comm (k * c) (b * c)]
  | inr h1 =>
    rcases h1 with ⟨k, hk, hdk⟩
    cases d_decomp c d with
    | inl h2 =>
      rcases h2 with ⟨l, hl, hdl⟩
      rw [hdk, hdl, neg_mul_pos_d]
      apply d_eq_of_cross
      rw [hk, hl, nat_zero_add, nat_mul_add a d l, nat_add_mul_af a (k + 1) (d + l),
          nat_mul_add a d l, nat_mul_add (k + 1) d l, nat_add_mul_af a (k + 1) d]
      rw [nat_add_comm (a * d) (a * d + a * l + ((k + 1) * d + (k + 1) * l)),
          nat_add_assoc (a * d + a * l) ((k + 1) * d + (k + 1) * l) (a * d),
          nat_add_comm ((k + 1) * d + (k + 1) * l) (a * d),
          ← nat_add_assoc (a * d) ((k + 1) * d) ((k + 1) * l),
          ← nat_add_assoc (a * d + a * l) (a * d + (k + 1) * d) ((k + 1) * l)]
    | inr h2 =>
      rcases h2 with ⟨l, hl, hdl⟩
      rw [hdk, hdl, neg_mul_neg_d]
      apply d_eq_of_cross
      rw [hk, hl, nat_add_zero, nat_mul_add a c (l + 1), nat_add_mul_af a (k + 1) (c + (l + 1)),
          nat_mul_add a c (l + 1), nat_mul_add (k + 1) c (l + 1), nat_add_mul_af a (k + 1) c]
      have hL : (k + 1) * (l + 1) + (a * c + a * (l + 1) + (a * c + (k + 1) * c)) =
                (a * c + a * c) + ((k + 1) * c + (a * (l + 1) + (k + 1) * (l + 1))) := by
        rw [nat_add_comm ((k + 1) * (l + 1)),
            nat_add_assoc (a * c + a * (l + 1)) (a * c + (k + 1) * c) ((k + 1) * (l + 1)),
            nat_add_assoc (a * c) (a * (l + 1)) ((a * c + (k + 1) * c) + (k + 1) * (l + 1)),
            nat_add_assoc (a * c) ((k + 1) * c) ((k + 1) * (l + 1)),
            nat_add_mid_swap (a * (l + 1)) (a * c) ((k + 1) * c + (k + 1) * (l + 1)),
            ← nat_add_assoc (a * c) (a * c) (a * (l + 1) + ((k + 1) * c + (k + 1) * (l + 1))),
            nat_add_mid_swap (a * (l + 1)) ((k + 1) * c) ((k + 1) * (l + 1))]
      have hR : a * c + (a * c + a * (l + 1) + ((k + 1) * c + (k + 1) * (l + 1))) =
                (a * c + a * c) + ((k + 1) * c + (a * (l + 1) + (k + 1) * (l + 1))) := by
        rw [← nat_add_assoc (a * c) (a * c + a * (l + 1)) ((k + 1) * c + (k + 1) * (l + 1)),
            ← nat_add_assoc (a * c) (a * c) (a * (l + 1)),
            nat_add_assoc (a * c + a * c) (a * (l + 1)) ((k + 1) * c + (k + 1) * (l + 1)),
            nat_add_mid_swap (a * (l + 1)) ((k + 1) * c) ((k + 1) * (l + 1))]
      rw [hL, hR]
      exact (nat_add_zero _).symm

/-! ## Part 2: Zero-Axiom `Int` Ring Laws -/

theorem zadd_comm (x y : Int) : x + y = y + x := by
  rcases int_eq_D x with ⟨a, b, rfl⟩
  rcases int_eq_D y with ⟨c, d, rfl⟩
  rw [d_add, d_add, nat_add_comm a c, nat_add_comm b d]

theorem zadd_assoc (x y z : Int) : (x + y) + z = x + (y + z) := by
  rcases int_eq_D x with ⟨a, b, rfl⟩
  rcases int_eq_D y with ⟨c, d, rfl⟩
  rcases int_eq_D z with ⟨e, f, rfl⟩
  rw [d_add, d_add, d_add, d_add, nat_add_assoc a c e, nat_add_assoc b d f]

theorem zzero_add (x : Int) : 0 + x = x := by
  rcases int_eq_D x with ⟨a, b, rfl⟩
  have hz : (0 : Int) = D 0 0 := rfl
  rw [hz, d_add, nat_zero_add, nat_zero_add]

theorem zadd_zero (x : Int) : x + 0 = x := by
  rw [zadd_comm, zzero_add]

theorem zadd_neg_self (x : Int) : x + (-x) = 0 := by
  rcases int_eq_D x with ⟨a, b, rfl⟩
  rw [d_neg, d_add, nat_add_comm b a, d_self_zero]

theorem zneg_add_self (x : Int) : (-x) + x = 0 := by
  rw [zadd_comm, zadd_neg_self]

theorem zsub_eq_add_neg (x y : Int) : x - y = x + (-y) := rfl
theorem zsub_self (x : Int) : x - x = 0 := zadd_neg_self x
theorem zsub_zero (x : Int) : x - 0 = x := zadd_zero x
theorem zzero_sub (x : Int) : 0 - x = -x := zzero_add (-x)
theorem zneg_zero : -(0 : Int) = 0 := rfl

theorem zneg_neg (x : Int) : -(-x) = x := by
  rcases int_eq_D x with ⟨a, b, rfl⟩
  rw [d_neg, d_neg]

theorem zneg_add (x y : Int) : -(x + y) = (-x) + (-y) := by
  rcases int_eq_D x with ⟨a, b, rfl⟩
  rcases int_eq_D y with ⟨c, d, rfl⟩
  rw [d_add, d_neg, d_neg, d_neg, d_add]

theorem zneg_sub (x y : Int) : -(x - y) = y - x := by
  rw [zsub_eq_add_neg, zneg_add, zneg_neg, zadd_comm, ← zsub_eq_add_neg]

theorem zadd_four_swap (a b c d : Int) : (a + b) + (c + d) = (a + c) + (b + d) := by
  rw [zadd_assoc a b (c + d), ← zadd_assoc b c d, zadd_comm b c,
      zadd_assoc c b d, ← zadd_assoc a c (b + d)]

theorem zmul_comm (x y : Int) : x * y = y * x := by
  rcases int_eq_D x with ⟨a, b, rfl⟩
  rcases int_eq_D y with ⟨c, d, rfl⟩
  rw [d_mul, d_mul, nat_mul_comm a c, nat_mul_comm b d,
      nat_mul_comm a d, nat_mul_comm b c, nat_add_comm (d * a) (c * b)]

theorem zmul_zero (x : Int) : x * 0 = 0 := by
  rcases int_eq_D x with ⟨a, b, rfl⟩
  have hz : (0 : Int) = D 0 0 := rfl
  rw [hz, d_mul, nat_mul_zero, nat_mul_zero, nat_add_zero]

theorem zzero_mul (x : Int) : 0 * x = 0 := by
  rw [zmul_comm, zmul_zero]

theorem zmul_one (x : Int) : x * 1 = x := by
  rcases int_eq_D x with ⟨a, b, rfl⟩
  have h1 : (1 : Int) = D 1 0 := rfl
  rw [h1, d_mul, nat_mul_one, nat_mul_zero, nat_mul_zero, nat_mul_one,
      nat_add_zero, nat_zero_add]

theorem zone_mul (x : Int) : 1 * x = x := by
  rw [zmul_comm, zmul_one]

theorem zmul_neg (x y : Int) : x * (-y) = -(x * y) := by
  rcases int_eq_D x with ⟨a, b, rfl⟩
  rcases int_eq_D y with ⟨c, d, rfl⟩
  rw [d_neg, d_mul, d_mul, d_neg, nat_add_comm (a * d) (b * c), nat_add_comm (a * c) (b * d)]

theorem zneg_mul (x y : Int) : (-x) * y = -(x * y) := by
  rw [zmul_comm, zmul_neg, zmul_comm]

theorem zneg_mul_neg (x y : Int) : (-x) * (-y) = x * y := by
  rw [zneg_mul, zmul_neg, zneg_neg]

theorem zmul_add (x y z : Int) : x * (y + z) = x * y + x * z := by
  rcases int_eq_D x with ⟨a, b, rfl⟩
  rcases int_eq_D y with ⟨c, d, rfl⟩
  rcases int_eq_D z with ⟨e, f, rfl⟩
  rw [d_add, d_mul, d_mul, d_mul, d_add,
      nat_mul_add a c e, nat_mul_add b d f, nat_mul_add a d f, nat_mul_add b c e,
      nat_add_four_swap (a * c) (a * e) (b * d) (b * f),
      nat_add_four_swap (a * d) (a * f) (b * c) (b * e)]

theorem zadd_mul (x y z : Int) : (x + y) * z = x * z + y * z := by
  rw [zmul_comm, zmul_add, zmul_comm z x, zmul_comm z y]

theorem zmul_sub (x y z : Int) : x * (y - z) = x * y - x * z := by
  rw [zsub_eq_add_neg, zmul_add, zmul_neg, ← zsub_eq_add_neg]

theorem zsub_mul (x y z : Int) : (x - y) * z = x * z - y * z := by
  rw [zsub_eq_add_neg, zadd_mul, zneg_mul, ← zsub_eq_add_neg]

theorem zmul_assoc (x y z : Int) : (x * y) * z = x * (y * z) := by
  rcases int_eq_D x with ⟨a, b, rfl⟩
  rcases int_eq_D y with ⟨c, d, rfl⟩
  rcases int_eq_D z with ⟨e, f, rfl⟩
  rw [d_mul, d_mul, d_mul, d_mul,
      nat_add_mul_af (a * c) (b * d) e, nat_add_mul_af (a * d) (b * c) f,
      nat_add_mul_af (a * c) (b * d) f, nat_add_mul_af (a * d) (b * c) e,
      nat_mul_add a (c * e) (d * f), nat_mul_add b (c * f) (d * e),
      nat_mul_add a (c * f) (d * e), nat_mul_add b (c * e) (d * f),
      nat_mul_assoc_af a c e, nat_mul_assoc_af b d e, nat_mul_assoc_af a d f, nat_mul_assoc_af b c f,
      nat_mul_assoc_af a c f, nat_mul_assoc_af b d f, nat_mul_assoc_af a d e, nat_mul_assoc_af b c e,
      nat_add_four_swap (a * (c * e)) (b * (d * e)) (a * (d * f)) (b * (c * f)),
      nat_add_comm (b * (d * e)) (b * (c * f)),
      nat_add_four_swap (a * (c * f)) (b * (d * f)) (a * (d * e)) (b * (c * e)),
      nat_add_comm (b * (d * f)) (b * (c * e))]

theorem zmul_swap_pair (a b c d : Int) : (a * b) * (c * d) = (a * c) * (b * d) := by
  rw [zmul_assoc a b (c * d), ← zmul_assoc b c d, zmul_comm b c,
      zmul_assoc c b d, ← zmul_assoc a c (b * d)]

theorem ztwo_mul (x : Int) : 2 * x = x + x := by
  have h2 : (2 : Int) = 1 + 1 := rfl
  rw [h2, zadd_mul, zone_mul]

theorem zadd_left_cancel {x y z : Int} (h : x + y = x + z) : y = z := by
  have h' : (-x) + (x + y) = (-x) + (x + z) := congrArg ((-x) + ·) h
  rw [← zadd_assoc, ← zadd_assoc, zneg_add_self, zzero_add, zzero_add] at h'
  exact h'

theorem zadd_right_cancel {x y z : Int} (h : x + z = y + z) : x = y := by
  rw [zadd_comm x z, zadd_comm y z] at h
  exact zadd_left_cancel h

theorem zeq_of_sub_eq_zero {x y : Int} (h : x - y = 0) : x = y := by
  have h' : (x + -y) + y = 0 + y := congrArg (· + y) h
  rw [zadd_assoc, zneg_add_self, zadd_zero, zzero_add] at h'
  exact h'

theorem zsub_eq_zero_of_eq {x y : Int} (h : x = y) : x - y = 0 := by
  rw [h]
  exact zsub_self y

/-! ## Part 3: Zero-Axiom `Int` Order, Squares, and AM-GM -/

theorem znonneg_elim : ∀ {z : Int}, Int.NonNeg z → ∃ k : Nat, z = Int.ofNat k
  | _, Int.NonNeg.mk k => ⟨k, rfl⟩

theorem znonneg_intro {z : Int} {k : Nat} (h : z = Int.ofNat k) : Int.NonNeg z := by
  rw [h]
  exact Int.NonNeg.mk k

theorem zle_elim {x y : Int} (h : x ≤ y) : ∃ k : Nat, y - x = Int.ofNat k :=
  znonneg_elim h

theorem zle_intro {x y : Int} {k : Nat} (h : y - x = Int.ofNat k) : x ≤ y :=
  znonneg_intro h

theorem zlt_elim {x y : Int} (h : x < y) : ∃ k : Nat, y - (x + 1) = Int.ofNat k :=
  znonneg_elim h

theorem zlt_intro {x y : Int} {k : Nat} (h : y - (x + 1) = Int.ofNat k) : x < y :=
  znonneg_intro h

theorem znonneg_ofNat (n : Nat) : (0 : Int) ≤ Int.ofNat n :=
  zle_intro (zsub_zero (Int.ofNat n))

theorem zpos_of_nat_succ (n : Nat) : (0 : Int) < Int.ofNat (n + 1) := by
  apply zlt_intro (k := n)
  rw [zzero_add]
  change Int.subNatNat (n + 1) 1 = Int.ofNat n
  have h : D (n + 1) 1 = Int.ofNat n := by
    rw [d_succ_succ, d_pos]
  exact h

theorem zle_of_nonneg_diff {x y : Int} (h : (0 : Int) ≤ y - x) : x ≤ y := by
  rcases zle_elim h with ⟨k, hk⟩
  rw [zsub_zero] at hk
  exact zle_intro hk

theorem znonneg_diff_of_le {x y : Int} (h : x ≤ y) : (0 : Int) ≤ y - x := by
  rcases zle_elim h with ⟨k, hk⟩
  exact zle_intro (by rw [zsub_zero, hk])

theorem zsub_pos_of_lt {x y : Int} (h : x < y) : (0 : Int) < y - x := by
  rcases zlt_elim h with ⟨k, hk⟩
  apply zlt_intro (k := k)
  have hd : (y - x) - (0 + 1) = y - (x + 1) := by
    rw [zzero_add, zsub_eq_add_neg, zsub_eq_add_neg, zsub_eq_add_neg, zneg_add, zadd_assoc]
  rw [hd, hk]

theorem zlt_of_sub_pos {x y : Int} (h : (0 : Int) < y - x) : x < y := by
  rcases zlt_elim h with ⟨k, hk⟩
  apply zlt_intro (k := k)
  have hd : y - (x + 1) = (y - x) - (0 + 1) := by
    rw [zzero_add, zsub_eq_add_neg, zsub_eq_add_neg, zsub_eq_add_neg, zneg_add, zadd_assoc]
  rw [hd, hk]

theorem znonneg_add {x y : Int} (hx : (0 : Int) ≤ x) (hy : (0 : Int) ≤ y) : (0 : Int) ≤ x + y := by
  rcases zle_elim hx with ⟨a, ha⟩
  rcases zle_elim hy with ⟨b, hb⟩
  rw [zsub_zero] at ha hb
  have hsum : x + y = Int.ofNat (a + b) := by
    rw [ha, hb]
    rfl
  rw [hsum]
  exact znonneg_ofNat (a + b)

theorem znonneg_mul {x y : Int} (hx : (0 : Int) ≤ x) (hy : (0 : Int) ≤ y) : (0 : Int) ≤ x * y := by
  rcases zle_elim hx with ⟨a, ha⟩
  rcases zle_elim hy with ⟨b, hb⟩
  rw [zsub_zero] at ha hb
  have hprod : x * y = Int.ofNat (a * b) := by
    rw [ha, hb]
    rfl
  rw [hprod]
  exact znonneg_ofNat (a * b)

theorem zpos_of_lt_zero {x : Int} (hx : (0 : Int) < x) : ∃ k : Nat, x = Int.ofNat (k + 1) := by
  rcases zlt_elim hx with ⟨k, hk⟩
  rw [zzero_add] at hk
  have hx_eq : x = (x - 1) + 1 := by
    rw [zsub_eq_add_neg, zadd_assoc, zneg_add_self, zadd_zero]
  refine ⟨k, ?_⟩
  rw [hx_eq, hk]
  rfl

theorem zpos_add_nonneg {x y : Int} (hx : (0 : Int) < x) (hy : (0 : Int) ≤ y) : (0 : Int) < x + y := by
  rcases zpos_of_lt_zero hx with ⟨a, ha⟩
  rcases zle_elim hy with ⟨b, hb⟩
  rw [zsub_zero] at hb
  have hsum : x + y = Int.ofNat ((a + b) + 1) := by
    rw [ha, hb]
    change Int.ofNat ((a + 1) + b) = Int.ofNat ((a + b) + 1)
    rw [nat_succ_add]
  rw [hsum]
  exact zpos_of_nat_succ (a + b)

theorem znonneg_add_pos {x y : Int} (hx : (0 : Int) ≤ x) (hy : (0 : Int) < y) : (0 : Int) < x + y := by
  rw [zadd_comm]
  exact zpos_add_nonneg hy hx

theorem zpos_add_pos {x y : Int} (hx : (0 : Int) < x) (hy : (0 : Int) < y) : (0 : Int) < x + y := by
  rcases zpos_of_lt_zero hy with ⟨b, hb⟩
  have hy0 : (0 : Int) ≤ y := by
    rw [hb]
    exact znonneg_ofNat (b + 1)
  exact zpos_add_nonneg hx hy0

theorem zpos_mul {x y : Int} (hx : (0 : Int) < x) (hy : (0 : Int) < y) : (0 : Int) < x * y := by
  rcases zpos_of_lt_zero hx with ⟨a, ha⟩
  rcases zpos_of_lt_zero hy with ⟨b, hb⟩
  have hprod : x * y = Int.ofNat ((a + 1) * (b + 1)) := by
    rw [ha, hb]
    rfl
  have hsucc : (a + 1) * (b + 1) = (a * b + a + b) + 1 := by
    rw [nat_mul_succ, nat_add_mul_af a 1 b, nat_one_mul, ← nat_add_assoc,
        nat_add_assoc (a * b) b a, nat_add_comm b a, ← nat_add_assoc (a * b) a b]
  rw [hprod, hsucc]
  exact zpos_of_nat_succ (a * b + a + b)

theorem zle_of_lt {x y : Int} (h : x < y) : x ≤ y := by
  rcases zlt_elim h with ⟨k, hk⟩
  apply zle_intro (k := k + 1)
  have hd : y - x = (y - (x + 1)) + 1 := by
    rw [zsub_eq_add_neg, zsub_eq_add_neg, zneg_add, ← zadd_assoc y (-x) (-1),
        zadd_assoc (y + -x) (-1) 1, zneg_add_self, zadd_zero]
  rw [hd, hk]
  rfl

theorem zle_refl (x : Int) : x ≤ x := by
  apply zle_of_nonneg_diff
  rw [zsub_self]
  exact znonneg_ofNat 0

theorem zle_trans {x y z : Int} (h1 : x ≤ y) (h2 : y ≤ z) : x ≤ z := by
  apply zle_of_nonneg_diff
  have hd : z - x = (y - x) + (z - y) := by
    rw [zsub_eq_add_neg, zsub_eq_add_neg, zsub_eq_add_neg,
        zadd_comm y (-x), zadd_assoc (-x) y (z + -y),
        zadd_comm z (-y), ← zadd_assoc y (-y) z, zadd_neg_self, zzero_add, zadd_comm (-x) z]
  rw [hd]
  exact znonneg_add (znonneg_diff_of_le h1) (znonneg_diff_of_le h2)

theorem zlt_of_lt_of_le {x y z : Int} (h1 : x < y) (h2 : y ≤ z) : x < z := by
  rcases zlt_elim h1 with ⟨a, ha⟩
  rcases zle_elim h2 with ⟨b, hb⟩
  apply zlt_intro (k := a + b)
  have hd : z - (x + 1) = (y - (x + 1)) + (z - y) := by
    rw [zsub_eq_add_neg, zsub_eq_add_neg, zsub_eq_add_neg,
        zadd_comm y (-(x + 1)), zadd_assoc (-(x + 1)) y (z + -y),
        zadd_comm z (-y), ← zadd_assoc y (-y) z, zadd_neg_self, zzero_add,
        zadd_comm (-(x + 1)) z]
  rw [hd, ha, hb]
  rfl

theorem zlt_of_le_of_lt {x y z : Int} (h1 : x ≤ y) (h2 : y < z) : x < z := by
  rcases zle_elim h1 with ⟨a, ha⟩
  rcases zlt_elim h2 with ⟨b, hb⟩
  apply zlt_intro (k := a + b)
  have hd : z - (x + 1) = (y - x) + (z - (y + 1)) := by
    rw [zsub_eq_add_neg, zsub_eq_add_neg, zsub_eq_add_neg, zneg_add, zneg_add,
        zadd_comm y (-x), zadd_assoc (-x) y (z + (-y + -1)),
        zadd_comm z (-y + -1), ← zadd_assoc y (-y + -1) z, ← zadd_assoc y (-y) (-1),
        zadd_neg_self, zzero_add, zadd_comm (-1) z, ← zadd_assoc (-x) z (-1),
        zadd_comm (-x) z, zadd_assoc z (-x) (-1)]
  rw [hd, ha, hb]
  rfl

theorem zlt_trans {x y z : Int} (h1 : x < y) (h2 : y < z) : x < z :=
  zlt_of_lt_of_le h1 (zle_of_lt h2)

theorem zlt_irrefl (x : Int) : ¬ (x < x) := by
  intro h
  rcases zlt_elim h with ⟨k, hk⟩
  have hneg : x - (x + 1) = Int.negSucc 0 := by
    rw [zsub_eq_add_neg, zneg_add, ← zadd_assoc, zadd_neg_self, zzero_add]
    rfl
  rw [hneg] at hk
  cases hk

theorem zne_of_lt {x y : Int} (h : x < y) : x ≠ y := by
  intro heq
  rw [heq] at h
  exact zlt_irrefl y h

theorem znot_le_of_lt {x y : Int} (hlt : x < y) (hle : y ≤ x) : False :=
  zlt_irrefl x (zlt_of_lt_of_le hlt hle)

theorem zle_antisymm {x y : Int} (h1 : x ≤ y) (h2 : y ≤ x) : x = y := by
  rcases zle_elim h1 with ⟨a, ha⟩
  rcases zle_elim h2 with ⟨b, hb⟩
  have hsum : Int.ofNat (a + b) = 0 := by
    have hs : (y - x) + (x - y) = Int.ofNat (a + b) := by
      rw [ha, hb]
      rfl
    have h0 : (y - x) + (x - y) = 0 := by
      rw [zsub_eq_add_neg, zsub_eq_add_neg, zadd_four_swap y (-x) x (-y),
          zadd_comm (-x) (-y), zadd_four_swap y x (-y) (-x),
          zadd_neg_self, zadd_neg_self, zadd_zero]
    rw [← hs, h0]
  have hab : a + b = 0 := Int.ofNat.inj hsum
  cases a with
  | zero =>
    have hxy : y - x = 0 := ha
    exact (zeq_of_sub_eq_zero hxy).symm
  | succ a' =>
    rw [nat_succ_add] at hab
    cases hab

theorem zle_add_both {a b c d : Int} (h1 : a ≤ b) (h2 : c ≤ d) : a + c ≤ b + d := by
  apply zle_of_nonneg_diff
  have hd : (b + d) - (a + c) = (b - a) + (d - c) := by
    rw [zsub_eq_add_neg, zsub_eq_add_neg, zsub_eq_add_neg, zneg_add,
        zadd_four_swap b d (-a) (-c)]
  rw [hd]
  exact znonneg_add (znonneg_diff_of_le h1) (znonneg_diff_of_le h2)

theorem zle_add_right {a b : Int} (h : a ≤ b) (c : Int) : a + c ≤ b + c :=
  zle_add_both h (zle_refl c)

theorem zle_add_left {a b : Int} (h : a ≤ b) (c : Int) : c + a ≤ c + b :=
  zle_add_both (zle_refl c) h

theorem zlt_add_right {a b : Int} (h : a < b) (c : Int) : a + c < b + c := by
  apply zlt_of_sub_pos
  have hd : (b + c) - (a + c) = b - a := by
    rw [zsub_eq_add_neg, zneg_add, zadd_four_swap b c (-a) (-c),
        zadd_neg_self, zadd_zero, ← zsub_eq_add_neg]
  rw [hd]
  exact zsub_pos_of_lt h

theorem zlt_add_left {a b : Int} (h : a < b) (c : Int) : c + a < c + b := by
  rw [zadd_comm c a, zadd_comm c b]
  exact zlt_add_right h c

theorem zle_of_add_le_add_left {c a b : Int} (h : c + a ≤ c + b) : a ≤ b := by
  have h' := zle_add_left h (-c)
  rw [← zadd_assoc (-c) c a, ← zadd_assoc (-c) c b, zneg_add_self, zzero_add, zzero_add] at h'
  exact h'

theorem zneg_le_neg {a b : Int} (h : a ≤ b) : -b ≤ -a := by
  apply zle_of_nonneg_diff
  have hd : (-a) - (-b) = b - a := by
    rw [zsub_eq_add_neg, zneg_neg, zadd_comm (-a) b, ← zsub_eq_add_neg]
  rw [hd]
  exact znonneg_diff_of_le h

theorem zle_mul_nonneg_left {a b c : Int} (hc : (0 : Int) ≤ c) (h : a ≤ b) : c * a ≤ c * b := by
  apply zle_of_nonneg_diff
  rw [← zmul_sub]
  exact znonneg_mul hc (znonneg_diff_of_le h)

theorem zle_mul_nonneg_right {a b c : Int} (hc : (0 : Int) ≤ c) (h : a ≤ b) : a * c ≤ b * c := by
  rw [zmul_comm a c, zmul_comm b c]
  exact zle_mul_nonneg_left hc h

theorem zlt_mul_pos_left {a b c : Int} (hc : (0 : Int) < c) (h : a < b) : c * a < c * b := by
  apply zlt_of_sub_pos
  rw [← zmul_sub]
  exact zpos_mul hc (zsub_pos_of_lt h)

theorem zlt_mul_pos_right {a b c : Int} (hc : (0 : Int) < c) (h : a < b) : a * c < b * c := by
  rw [zmul_comm a c, zmul_comm b c]
  exact zlt_mul_pos_left hc h

theorem znonneg_of_pos_mul_nonneg {d x : Int} (hd : (0 : Int) < d) (h : (0 : Int) ≤ d * x) :
    (0 : Int) ≤ x := by
  rcases zpos_of_lt_zero hd with ⟨a, ha⟩
  cases x with
  | ofNat n => exact znonneg_ofNat n
  | negSucc n =>
    have hmul : d * Int.negSucc n = Int.negSucc (a * (n + 1) + n) := by
      rw [ha]
      have hp := pos_mul_neg_d (a + 1) n
      have hsucc : (a + 1) * (n + 1) = (a * (n + 1) + n) + 1 := by
        rw [nat_add_mul_af a 1 (n + 1), nat_one_mul, ← nat_add_assoc]
      rw [hsucc, d_neg_ofNat] at hp
      exact hp
    rcases zle_elim h with ⟨k, hk⟩
    rw [zsub_zero, hmul] at hk
    cases hk

theorem zpos_of_pos_mul_pos {d x : Int} (hd : (0 : Int) < d) (h : (0 : Int) < d * x) :
    (0 : Int) < x := by
  have hx0 : (0 : Int) ≤ x := znonneg_of_pos_mul_nonneg hd (zle_of_lt h)
  rcases zle_elim hx0 with ⟨k, hk⟩
  rw [zsub_zero] at hk
  cases k with
  | zero =>
    have h0 : x = 0 := hk
    rw [h0, zmul_zero] at h
    exact False.elim (zlt_irrefl 0 h)
  | succ m =>
    rw [hk]
    exact zpos_of_nat_succ m

theorem zeq_of_pos_mul_eq {d x y : Int} (hd : (0 : Int) < d) (h : d * x = d * y) : x = y := by
  have h0 : d * (x - y) = 0 := by
    rw [zmul_sub, h, zsub_self]
  have hle1 : (0 : Int) ≤ x - y := by
    apply znonneg_of_pos_mul_nonneg hd
    rw [h0]
    exact zle_refl 0
  have hle2 : (0 : Int) ≤ y - x := by
    apply znonneg_of_pos_mul_nonneg hd
    rw [zmul_sub, h, zsub_self]
    exact zle_refl 0
  exact zle_antisymm (zle_of_nonneg_diff hle2) (zle_of_nonneg_diff hle1)

theorem zsq_nonneg (x : Int) : (0 : Int) ≤ x * x := by
  cases x with
  | ofNat n => exact znonneg_ofNat (n * n)
  | negSucc n =>
    rw [neg_mul_neg_d, d_pos]
    exact znonneg_ofNat ((n + 1) * (n + 1))

theorem zsq_eq_zero_iff (x : Int) : x * x = 0 ↔ x = 0 := by
  constructor
  · intro h
    cases x with
    | ofNat n =>
      cases n with
      | zero => rfl
      | succ m =>
        have hpos : (0 : Int) < Int.ofNat (m + 1) * Int.ofNat (m + 1) :=
          zpos_mul (zpos_of_nat_succ m) (zpos_of_nat_succ m)
        rw [h] at hpos
        exact False.elim (zlt_irrefl 0 hpos)
    | negSucc m =>
      rw [neg_mul_neg_d, d_pos] at h
      have hpos : (0 : Int) < Int.ofNat ((m + 1) * (m + 1)) := by
        have hp := zpos_mul (zpos_of_nat_succ m) (zpos_of_nat_succ m)
        exact hp
      rw [h] at hpos
      exact False.elim (zlt_irrefl 0 hpos)
  · intro h
    rw [h, zmul_zero]

end CoreInit
