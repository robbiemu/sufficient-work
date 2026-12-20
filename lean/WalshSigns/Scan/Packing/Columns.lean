module

public import WalshSigns.Scan.Packing.Scatter

/-! The packed columns are materialized once. In the matrix orientation every
`j`-th column uses the entire vector of matrix entries at that column. -/

@[expose] public section

namespace WalshSigns.Scan.Packing

variable {a b d n U V Q : ℕ} {c : Codes (Fin a)}
  {C : Rows (Fin a) (Fin d)} {D : Rows (Fin b) (Fin d)}
  {s : Blocks (Fin d) (Fin n)}

def encodeOne (e : Fin a → ℕ) (x : Fin a → ℤ) : Run ℤ :=
  let v := Vector.ofFn fun i => (e i : ℤ) * x i
  let r := accumulate v
  ⟨r.out, r.work + 8*a + 4, r.peak⟩

theorem encodeOne_eq (c : Codes (Fin a)) (x : Fin a → ℤ) :
    (encodeOne c.e x).out = c.pack x := by simp [encodeOne, accumulate, Codes.pack]

theorem encodeOne_within {e : Fin a → ℕ} (he : ∀ i, e i ≤ Q)
    {x : Fin a → ℤ} (hx : ∀ i, (x i).natAbs ≤ U) :
    (encodeOne e x).Within (4+6*a + 8*a + 4) (a * (Q*U)) := by
  have hm (i : Fin a) : ((e i : ℤ) * x i).natAbs ≤ Q * U := by
    rw [Int.natAbs_mul, Int.natAbs_natCast]
    exact Nat.mul_le_mul (he i) (hx i)
  exact ⟨le_rfl, (accumulate_within hm).peak⟩

def encode (c : Codes (Fin a)) (C : Rows (Fin a) (Fin d)) : Run (Fin d → ℤ × ℤ) :=
  batch fun j =>
    let x := encodeOne c.e (fun i => C.zero i j)
    let y := encodeOne c.e (fun i => C.one i j)
    ⟨(x.out, y.out), x.work+y.work+4, max x.peak y.peak⟩

def encodeWork (a d : ℕ) : ℕ := 4 + d*((4+6*a+8*a+4) + (4+6*a+8*a+4) + 4 + 6)

def PairBound (v : Fin d → ℤ × ℤ) (U : ℕ) : Prop :=
  ∀ j, (v j).1.natAbs ≤ U ∧ (v j).2.natAbs ≤ U

theorem encode_eq (c : Codes (Fin a)) (C : Rows (Fin a) (Fin d)) (j : Fin d) :
    (encode c C).out j =
    (c.pack (fun i => C.zero i j), c.pack (fun i => C.one i j)) := by
  simp only [encode, batch_out, encodeOne_eq]

theorem encode_spec (he : ∀ i, c.e i ≤ Q) (hC : C.Bounded U) :
    PairBound (encode c C).out (a * (Q*U)) ∧
    (encode c C).Within (encodeWork a d) (a * (Q*U)) := by
  constructor
  · intro j
    rw [encode_eq]
    simpa only [Fintype.card_fin] using
      And.intro (Codes.pack_bound he (fun i => (hC i j).1)) (Codes.pack_bound he (fun i => (hC i j).2))
  · apply batch_within
    intro j
    exact ⟨le_rfl, max_le (encodeOne_within he fun i => (hC i j).1).peak
      (encodeOne_within he fun i => (hC i j).2).peak⟩

def mix (x : Fin d → ℤ × ℤ) (D : Rows (Fin b) (Fin d)) (l : Fin b) : Run (Fin d → ℤ) :=
  batch fun j =>
    let u := x j
    let y := u.1 * D.zero l j
    let z := u.2 * D.one l j
    ⟨y + z, 10, y.natAbs + z.natAbs⟩

theorem mix_eq (c : Codes (Fin a)) (C : Rows (Fin a) (Fin d))
    (D : Rows (Fin b) (Fin d)) (l : Fin b) :
    (mix (encode c C).out D l).out = c.packed C D l := by
  funext j
  simp only [mix, batch_out, encode_eq, Codes.packed]

theorem mix_spec {x : Fin d → ℤ × ℤ} (hx : PairBound x U) (hD : D.Bounded V) (l : Fin b) :
    (∀ j, ((mix x D l).out j).natAbs ≤ 2*(U*V)) ∧ (mix x D l).Within (4+d*16) (2*(U*V)) := by
  have h (j : Fin d) :
      ((x j).1 * D.zero l j).natAbs + ((x j).2 * D.one l j).natAbs ≤ 2*(U*V) := by
    rw [Int.natAbs_mul, Int.natAbs_mul, Nat.two_mul]
    exact Nat.add_le_add (Nat.mul_le_mul (hx j).1 (hD l j).1)
      (Nat.mul_le_mul (hx j).2 (hD l j).2)
  refine ⟨?_, batch_within (W := 10) (fun j => ⟨le_rfl, h j⟩)⟩
  intro j
  simp only [mix, batch_out]
  exact (Int.natAbs_add_le ..).trans (h j)

/-- One output index on the unpacked axis. No reduction occurs inside
the scan, even when a signed block sum is negative. -/
def scan (x : Fin d → ℤ × ℤ) (D : Rows (Fin b) (Fin d)) (l : Fin b)
    (s : Blocks (Fin d) (Fin n)) (k : ℕ) : Run ℤ :=
  let y := mix x D l
  let z := scatter s y.out (List.finRange d)
  let t := tally k z.out
  ⟨t.out, y.work + z.work + t.work + 6, max y.peak (max z.peak t.peak)⟩

def scanWork (d n k : ℕ) : ℕ :=
  (4+d*16) + (4+4*n+18*d) + (4+6*n+n*(4*k+8)+4) + 6

theorem scan_eq (c : Codes (Fin a)) (C : Rows (Fin a) (Fin d))
    (D : Rows (Fin b) (Fin d)) (l : Fin b) (s : Blocks (Fin d) (Fin n)) (k : ℕ) :
    (scan (encode c C).out D l s k).out = s.power (c.packed C D l) k := by
  simp only [scan, tally_eq, scatter_full, mix_eq, Blocks.power]

def scanPeak (d n k R : ℕ) : ℕ := max R (max (d*R) (max 1 (n*(d*R)^k)))

theorem scan_spec {x : Fin d → ℤ × ℤ} (hx : PairBound x U) (hD : D.Bounded V)
    (hs : s.Valid) (l : Fin b) (k : ℕ) :
    let r := scan x D l s k
    r.out.natAbs ≤ n * (d * (2*(U*V)))^k ∧
    r.Within (scanWork d n k) (scanPeak d n k (2*(U*V))) := by
  obtain ⟨hy, wy⟩ := mix_spec hx hD l
  have wz := scatter_within hs hy (List.finRange d)
  rw [List.length_finRange] at wz
  have hz (i : Fin n) := (scatter_peak _ _ _ i).trans wz.peak
  have wt := tally_within hz k
  refine ⟨?_, ⟨Nat.add_le_add_right (Nat.add_le_add
    (Nat.add_le_add wy.work wz.work) wt.work) _, max_le_max wy.peak (max_le_max wz.peak wt.peak)⟩⟩
  simpa only [scan, tally_eq, scatter_full, Blocks.power, Fintype.card_fin] using
    hs.power_bound hy k

/-- One supplied encoding step. The circuit implementation can replace
the two table products without changing the rest of the run. -/
abbrev Encoder (a d : ℕ) := Codes (Fin a) → Run (Fin d → ℤ × ℤ)

def Encodes (C : Rows (Fin a) (Fin d)) (U e : ℕ) (encoder : Encoder a d) : Prop :=
  ∀ (c : Codes (Fin a)) (Q : ℕ), (∀ i, c.e i ≤ Q) →
    (encoder c).out = (encode c C).out ∧ (encoder c).Within e (a*(Q*U))

def tableEncoder (C : Rows (Fin a) (Fin d)) : Encoder a d := fun c => encode c C

theorem tableEncoder_spec (hC : C.Bounded U) :
    Encodes C U (encodeWork a d) (tableEncoder C) :=
  fun _ _ he => ⟨rfl, (encode_spec he hC).2⟩

end WalshSigns.Scan.Packing
