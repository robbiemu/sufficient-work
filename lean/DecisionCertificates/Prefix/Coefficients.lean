module

public import DecisionCertificates.Prefix.Squared

/-! Rational arithmetic for the triangular table of replay_tc_c2_packed.py.
The coefficients and their error allowances are independent of the weight
row. The reader only needs the current record and the frozen residuals.
The caller supplies the decoded row and table, with W the positive row
width and U the positive table scale. Byte decoding is outside the proof. -/

@[expose] public section

namespace DecisionCertificates.Prefix.Coefficients

abbrev Vec (n : Nat) := Fin n → Rat

variable {n j : Nat}

def dot : {n : Nat} → Vec n → Vec n → Rat
  | 0, _, _ => 0
  | _ + 1, x, y => x 0 * y 0 + dot (fun i => x i.succ) (fun i => y i.succ)

def normSq (x : Vec n) : Rat := dot x x

theorem sq_nonneg (a : Rat) : 0 ≤ a ^ 2 := by
  rcases Rat.nonneg_total a with h | h
  · exact Rat.pow_nonneg h
  · have : 0 ≤ (-a) ^ 2 := Rat.pow_nonneg h
    grind

theorem normSq_nonneg (x : Vec n) : 0 ≤ normSq x := by
  induction n with
  | zero => exact Rat.le_refl
  | succ n ih =>
    rw [normSq, dot]
    exact Rat.add_nonneg (by have := sq_nonneg (x 0); grind) (ih _)

theorem dot_comm (x y : Vec n) : dot x y = dot y x := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [dot, dot, Rat.mul_comm, ih]

theorem dot_linear (a b : Rat) (x y z : Vec n) :
    dot z (fun i => a * x i + b * y i) = a * dot z x + b * dot z y := by
  induction n with
  | zero => simp [dot, Rat.add_zero]
  | succ n ih =>
    simp only [dot]
    rw [ih]
    grind

theorem dot_sub_mul (x y z : Vec n) (a : Rat) :
    dot z (fun i => x i - a * y i) = dot z x - a * dot z y := by
  simpa only [Rat.one_mul, Rat.neg_mul, ← Rat.sub_eq_add_neg] using dot_linear 1 (-a) x y z

theorem normSq_linear (a b : Rat) (x y : Vec n) :
    normSq (fun i => a * x i + b * y i) =
      a ^ 2 * normSq x + 2 * a * b * dot x y + b ^ 2 * normSq y := by
  unfold normSq
  rw [dot_linear, dot_comm _ x, dot_comm _ y, dot_linear, dot_linear, dot_comm y x]
  grind

/-- The increment in the Cauchy–Schwarz slack is the sum over the tail
of the squares (x₀ yᵢ − y₀ xᵢ)². This includes zero residuals. -/
theorem cauchy_schwarz (x y : Vec n) : dot x y ^ 2 ≤ normSq x * normSq y := by
  induction n with
  | zero =>
    change (0 : Rat) ^ 2 ≤ 0 * 0
    decide +kernel
  | succ n ih =>
    have htail := ih (fun i => x i.succ) (fun i => y i.succ)
    have h := normSq_nonneg (fun i : Fin n => -y 0 * x i.succ + x 0 * y i.succ)
    rw [normSq_linear] at h
    simp only [normSq, dot] at htail h ⊢
    grind

theorem normSq_scale (a : Rat) (x : Vec n) :
    normSq (fun i => a * x i) = a ^ 2 * normSq x := by
  simpa only [Rat.zero_mul, Rat.mul_zero, Rat.add_zero, show (0 : Rat) ^ 2 = 0 from rfl]
    using normSq_linear a 0 x x

theorem normSq_sub_le {x y : Vec n} {p q : Rat} (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hx : normSq x ≤ p ^ 2) (hy : normSq y ≤ q ^ 2) :
    normSq (fun i => x i - y i) ≤ (p + q) ^ 2 := by
  have h := Rat.le_trans (cauchy_schwarz x y) (Rat.le_trans
    (Rat.mul_le_mul_of_nonneg_right hx (normSq_nonneg y))
    (Rat.mul_le_mul_of_nonneg_left hy (sq_nonneg p)))
  have hxy : -(p * q) ≤ dot x y := by
    rw [← Rat.not_lt]
    intro hlt
    have := Rat.mul_nonneg hp hq
    have ha : 0 < -dot x y - p * q := by grind
    have hb : 0 < -dot x y + p * q := by grind
    have := Rat.mul_pos ha hb
    grind
  have heq := normSq_linear 1 (-1) x y
  simp only [Rat.one_mul, Rat.neg_mul, ← Rat.sub_eq_add_neg] at heq
  rw [heq]
  grind

/-- Entry j stores j signed coefficients and one allowance. U is the
table scale (2^bits). Integers are interpreted as exact rationals. -/
structure Entry (j : Nat) where
  t : Vec j
  e : Rat

def Entry.Valid (r : Entry j) (U : Rat) (g : Vec j) : Prop :=
  normSq (fun i => r.t i - U * g i) ≤ r.e ^ 2

/-! ## Packed reader and prefix -/

def Entry.numerator (r : Entry j) (U b : Rat) (f : Vec j) : Rat :=
  3 * U * b + dot r.t f

def Entry.errorNumerator (r : Entry j) (f : Vec j) : Rat :=
  r.e ^ 2 * normSq f

private theorem unscale {x N y s : Rat} (hn : 0 < N) (h : x * N = -y)
    (hs : y ^ 2 ≤ s) : x ^ 2 ≤ s / N ^ 2 := by
  rw [← Rat.not_lt, Rat.div_lt_iff (Rat.pow_pos hn), Rat.not_lt]
  have : x ^ 2 * N ^ 2 = y ^ 2 := by grind
  rwa [this]

/-- With fᵢ = W qᵢ − 3 bᵢ, the exact affine correction is gᵀ f / W.
Multiplying the reader error by WU cancels the direct weight term. -/
theorem reader_bound {r : Entry j} {W U : Rat} {g : Vec j} (b : Rat) (f : Vec j)
    (hW : 0 < W) (hU : 0 < U) (hr : r.Valid U g) :
    ((3 * b + dot g f) / W - r.numerator U b f / (W * U)) ^ 2 ≤
      r.errorNumerator f / (W * U) ^ 2 := by
  let δ := fun i => r.t i - U * g i
  have hd : dot δ f = dot r.t f - U * dot g f := by
    rw [dot_comm, dot_sub_mul, dot_comm f, dot_comm f]
  have hn := Rat.mul_pos hW hU
  have hdiff :
      ((3 * b + dot g f) / W - r.numerator U b f / (W * U)) * (W * U) = -dot δ f := by
    have h₁ := Rat.div_mul_cancel (a := 3 * b + dot g f) (Rat.ne_of_gt hW)
    have h₂ := Rat.div_mul_cancel (a := r.numerator U b f) (Rat.ne_of_gt hn)
    unfold Entry.numerator at h₂ ⊢
    grind
  have hdot := Rat.le_trans (cauchy_schwarz δ f)
    (Rat.mul_le_mul_of_nonneg_right hr (normSq_nonneg f))
  exact unscale hn hdiff hdot

/-- The script calls decide with energy one and additionally requires a
positive gap, including when the squared error vanishes. -/
theorem reader_passes_iff (r : Entry j) {W U : Rat} (b : Rat) (f : Vec j)
    (hW : 0 < W) (hU : 0 < U) :
    let c := r.numerator U b f
    let s := r.errorNumerator f
    Squared.Passes (c / (W * U)) (s / (W * U) ^ 2) ↔
      0 < Squared.gap c (W * U) ∧ 4 * s < Squared.gap c (W * U) ^ 2 :=
  Squared.packed_iff _ (Rat.mul_pos hW hU)
    (Rat.mul_nonneg (sq_nonneg r.e) (normSq_nonneg f))

structure Row where
  b : Nat → Rat
  W : Rat

def Row.residuals (row : Row) (p : Codes) : Vec p.length :=
  fun i => row.W * (p.get i : Rat) - 3 * row.b i

/-- The C2 identification of this reference uses `affine_of_normal_equations`
in Prefix.Residual with the same frozen prefix and activation columns. -/
def Row.affine (row : Row) (g : ∀ j, Vec j) : Next :=
  fun p => (3 * row.b p.length + dot (g p.length) (row.residuals p)) / row.W

structure Table where
  U : Rat
  entry : ∀ j, Option (Entry j)

def Table.Valid (table : Table) (g : ∀ j, Vec j) (d : Nat) : Prop :=
  ∀ j, 0 < j → j < d → ∀ r, table.entry j = some r → r.Valid table.U (g j)

/-- An absent record (e.g. at the table cap) returns a singleton tie. -/
def Table.read (table : Table) (row : Row) (p : Codes) : Rat × Rat :=
  match table.entry p.length with
  | none => (1 / 2, 0)
  | some r =>
    let f := row.residuals p
    let N := row.W * table.U
    (r.numerator table.U (row.b p.length) f / N, r.errorNumerator f / N ^ 2)

def Table.center (table : Table) (row : Row) : Next := fun p => (table.read row p).1
def Table.square (table : Table) (row : Row) : Next := fun p => (table.read row p).2

variable {table : Table} {row : Row} {g : ∀ j, Vec j} {d : Nat}

theorem sound (hW : 0 < row.W) (hU : 0 < table.U) (ht : table.Valid g d) :
    Squared.Sound (row.affine g) (table.center row) (table.square row) d := by
  intro k hk hd _ p hp
  have hlen : p.length = k := dense_length _ _
  unfold Table.center Table.square Table.read at hp ⊢
  cases he : table.entry p.length with
  | none =>
    rw [he] at hp
    exact False.elim ((by decide +kernel : ¬ Squared.Passes (1 / 2) 0) hp)
  | some r =>
    exact reader_bound _ _ hW hU (ht p.length (by omega) (by omega) r he)

/-- The first weight is rounded directly. Every subsequent tested step
uses the certified table, and any shared restart cut up to the certified
length reproduces the affine path exactly. -/
theorem screen_certified (hW : 0 < row.W) (hU : 0 < table.U) (ht : table.Valid g d) :
    let full := row.affine g
    let estimate := Squared.sketch (table.center row) (table.square row)
    let p := screen (3 * row.b 0 / row.W) estimate d
    Certified full estimate d p ∧
      ∀ k, k ≤ p.length → fallback full d k p = dense full d := by
  exact Squared.screen_certified (by simp [Row.affine, dot, Rat.add_zero]) (sound hW hU ht)

end DecisionCertificates.Prefix.Coefficients
