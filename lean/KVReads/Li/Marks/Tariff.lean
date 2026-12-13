module

public import KVReads.Li.Marks.Attempt

/-!
# Prefix and operation bills for an attempt

A block can use an addressed word or a directed-box program whose cost
is bounded by `width ^ d` at this precision. The gap inversion already
has its own schoolbook bit meter. The tariff below covers that meter,
prefix reading, local work, and list administration. In particular a
failed attempt reserves the entire block, even for partially read lists.
-/

@[expose] public section

namespace KVReads.Li.Marks

open SharedMarks ChargedBits ChargedRefinement

variable {m H p d r : ℕ} {c : ℚ} {z : Seed m}
  {box : Boxes m H} {cut : Fin m → Fin H → ℝ}

def width (m H p r : ℕ) := p + 12 * addressBits m + H + 29 + r

theorem width_pos (m H p r : ℕ) : 0 < width m H p r := by unfold width; omega

theorem precision_lt (m H p r : ℕ) : precision m r < width m H p r := by
  unfold width precision
  omega

theorem width_succ (m H p r : ℕ) : width m H p (r+1) = base m H p + r := by
  unfold width base
  omega

/-- The verified meter from the integer power and search loop is covered
at every possible live suffix. In particular the final empty outcome is
priced the same way as an ordinary gap. -/
theorem packed_draw_bill (hv : Valid c p cut box) (hd : 4 ≤ d) (hz : Coupled c z)
    (r : ℕ) (j : Fin (m+1)) {s : ℕ} (hs : s ≤ m) :
    let b := precision m r
    let code := readPrefix ((digits z).gap j) b
    (packedStage (1-c) s b code).2 ≤ 640 * width m H p r ^ d := by
  let b := precision m r
  let w := width m H p r
  have haddr : addressBits s ≤ addressBits m := Nat.clog_mono_right _ (Nat.succ_le_succ hs)
  have hsize : p + 2*b + 2*addressBits s + 8 ≤ 2*w := by
    dsimp only [w, width, b, precision]
    omega
  have hp := (packedStage_spec (survival_nonneg hv.unit) (survival_unit hv.positive)
    s b p hv.num hv.den (prefixWord_width (hz.gap j) b)).2
  simp only [digits, readPrefix_uniform _ (hz.gap j)]
  apply hp.trans
  calc
    _ ≤ 40 * (2*w)^4 := Nat.mul_le_mul_left _ (Nat.pow_le_pow_left hsize _)
    _ = 640 * w^4 := by ring
    _ ≤ _ := Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (width_pos _ _ _ _) hd)

/-- Each of the b addressed bits costs one read. Prefix formation also
reserves cubic work for the repeated shifts and additions. -/
theorem prefix_bill (hd : 4 ≤ d) (m H p r : ℕ) :
    let b := precision m r
    b ≤ 4 * (b+1)^3 ∧ 4 * (b+1)^3 ≤ 4 * width m H p r ^ d := by
  let b := precision m r
  have hb : b+1 ≤ width m H p r := precision_lt m H p r
  have ha : b+1 ≤ (b+1)^3 := by
    simpa using Nat.pow_le_pow_right (show 0 < b+1 by omega) (show 1 ≤ 3 by decide)
  refine ⟨show b ≤ 4*(b+1)^3 by omega, Nat.mul_le_mul_left _ ?_⟩
  exact (Nat.pow_le_pow_left hb _).trans (Nat.pow_le_pow_right (width_pos _ _ _ _) (by omega))

/-- The charged dimensions of a pass. A failed pass uses the respective
maximums instead of discarding the partial work. -/
structure Counts where
  gaps : ℕ
  rows : ℕ
  deriving Repr

def Counts.fits (k : Counts) (m : ℕ) : Prop :=
  k.gaps ≤ k.rows + 1 ∧ k.rows ≤ m

def counts : Option (Report m H × ℕ) → Counts
  | some (a,g) => ⟨g, a.proposals.card⟩
  | none => ⟨m+1,m⟩

theorem counts_fit (hv : Valid c p cut box) (hz : Coupled c z) (r : ℕ) :
    (counts (attempt c box (digits z) r)).fits m := by
  rcases attempt_spec hv hz r with hs | ⟨hs,_⟩
  · rw [hs]
    refine ⟨?_, ?_⟩
    · simpa only [counts, target_card] using requests_le hv.positive hv.unit z
    · simpa only [counts, Fintype.card_fin] using
        Finset.card_le_univ (target c cut z).proposals
  · rw [hs]
    exact ⟨le_rfl, le_rfl⟩

/-- A pass reserves prefixes at every gap and every installed row. -/
def Counts.fairBits (k : Counts) (m r : ℕ) := (k.gaps + k.rows) * precision m r

/-- Packing and prefix costs, one physical row plus an oracle call per
test, and a generous list allowance. Each bookkeeping operation may use
a linear search over H test tags within the polynomial tariff. The
quadratic list term pays for sparse-set insertion and repeated ID
membership checks, without initializing a population-sized bitmap. -/
def Counts.budget (k : Counts) (m H p d r : ℕ) :=
  let a := width m H p r ^ d
  let g := k.gaps
  let n := k.rows
  g * (640*a) + (g+n) * (4*(precision m r+1)^3) +
    n * (1+H) * a + 32 * (H+1) * (1+g+n+n*n) * a

def rate (m H p d r : ℕ) := 2048 * (H+1) * width m H p r ^ d

def charge (m H p d r n : ℕ) := rate m H p d r * (1+m*n)

theorem rate_pos (m H p d r : ℕ) : 0 < rate m H p d r :=
  Nat.mul_pos (by positivity) (Nat.pow_pos (width_pos _ _ _ _))

theorem charge_covers (m H p d r n : ℕ) : 1 + m * n ≤ charge m H p d r n :=
  Nat.le_mul_of_pos_left _ (rate_pos _ _ _ _ _)

private theorem accounting {g n m H a : ℕ} (hg : g ≤ n+1) (hn : n ≤ m) :
    g * (640*a) + (g+n)*(4*a) + n*(1+H)*a + 32*(H+1)*(1+g+n+n*n)*a ≤
      2048 * (H+1) * a * (1+m*n) := by
  let t := 1 + m*n
  have hnn : n*n ≤ m*n := Nat.mul_le_mul_right _ hn
  have hn' : n ≤ m*n := by nlinarith
  have h₁ : g ≤ t := by unfold t; omega
  have h₂ : g+n ≤ 2*t := by unfold t; omega
  have h₃ : n ≤ t := by unfold t; omega
  have h₄ : 1+g+n+n*n ≤ 3*t := by unfold t; omega
  calc
    _ ≤ t*(640*a) + 2*t*(4*a) + t*(1+H)*a + 32*(H+1)*(3*t)*a := by gcongr
    _ ≤ 2048 * (H+1) * a * t := by
      nlinarith only [Nat.zero_le (t*a), Nat.zero_le (t*H*a)]

/-- Both the random bits and the other listed costs of the very same
pass fit the receipt's single debit. -/
theorem pass_bill (hv : Valid c p cut box) (hd : 4 ≤ d) (hz : Coupled c z) (r : ℕ) :
    let k := counts (attempt c box (digits z) r)
    k.fairBits m r ≤ k.budget m H p d r ∧
    k.budget m H p d r ≤ charge m H p d r k.rows := by
  let k := counts (attempt c box (digits z) r)
  have h := counts_fit hv hz r
  have hb := prefix_bill hd m H p r
  constructor
  · have hp := Nat.mul_le_mul_left (k.gaps + k.rows) hb.1
    apply hp.trans
    unfold Counts.budget
    dsimp only [k]
    omega
  · apply le_trans _ (accounting (H:=H) (a:=width m H p r ^ d) h.1 h.2)
    exact Nat.add_le_add (Nat.add_le_add (Nat.add_le_add le_rfl
      (Nat.mul_le_mul_left _ hb.2)) le_rfl) le_rfl

end KVReads.Li.Marks
