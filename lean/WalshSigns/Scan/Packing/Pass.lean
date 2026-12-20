module

public import WalshSigns.Scan.Packing.Tree
import Mathlib.Tactic.Ring

/-! Two downward passes on the same stored tree. Each subtree is visited once.
Reading one leaf of the resulting table takes at most `h` further branch steps. -/

@[expose] public section

namespace WalshSigns.Scan.Packing.Tree

def passWork (b h : ℕ) : ℕ := 128 * 2^h * (h+1) * (b+1)

/-- Joining stores the two subtree pointers and a branching index. The local
allowance also covers the two recursive calls and reading the child products. -/
def join (n : ℕ) (l r : Run Cell) (x y : Run (ℕ → Cell)) : Run (ℕ → Cell) :=
  ⟨fun i => if i < n then x.out i else y.out (i-n),
    l.work + r.work + x.work + y.work + 24,
    max (max l.peak r.peak) (max x.peak y.peak)⟩

def pass (b : ℕ) (cof : Bool) : Tree → Cell → Run (ℕ → Cell)
  | leaf _, s => ⟨fun _ => s, 4, max s.c s.w⟩
  | fork w _ l r, s =>
    let e := w*b
    let x := child cof (e+e+1) l.root r.root s
    let y := child cof (e+e+1) r.root l.root s
    join l.width x y (pass b cof l x.out) (pass b cof r y.out)

variable {q : ℕ → ℕ} {b Q h : ℕ} {cof : Bool} {Z : ℤ} {s : Cell}

structure Passed (t : Run (ℕ → Cell)) (q : ℕ → ℕ) (b h Q : ℕ) (cof : Bool) (Z : ℤ) : Prop where
  atLeaf : ∀ i, i < 2^h → (t.out i).Valid cof Z Q (q i)
  within : t.Within (passWork b h) (2*(Q*Q))

theorem pass_work_succ (b h : ℕ) :
    2 * (32 * bits b (h+1) + 30) + 2 * passWork b h + 24 ≤ passWork b (h+1) := by
  have e : passWork b (h+1) = 2 * passWork b h + 128 * bits b (h+1) + 128 * 2^(h+1) := by
    unfold passWork bits
    rw [pow_succ]
    ring
  rw [e]
  have := Nat.two_pow_pos (h+1)
  omega

theorem join_passed {l r : Run Cell} {x y : Run (ℕ → Cell)}
    (hl : l.Within (32 * bits b (h+1) + 30) (2*(Q*Q)))
    (hr : r.Within (32 * bits b (h+1) + 30) (2*(Q*Q)))
    (hx : Passed x q b h Q cof Z)
    (hy : Passed y (fun i => q (2^h+i)) b h Q cof Z) :
    Passed (join (2^h) l r x y) q b (h+1) Q cof Z := by
  refine ⟨?_, ⟨?_, max_le (max_le hl.peak hr.peak) (max_le hx.within.peak hy.within.peak)⟩⟩
  · intro i hi
    rw [pow_succ] at hi
    change (if i < 2^h then x.out i else y.out (i-2^h)).Valid cof Z Q (q i)
    split
    next e => exact hx.atLeaf i e
    next e =>
      have h₁ := hy.atLeaf (i-2^h) (by omega)
      rwa [Nat.add_sub_of_le (Nat.le_of_not_lt e)] at h₁
  · have h₁ := hl.work
    have h₂ := hr.work
    have h₃ := hx.within.work
    have h₄ := hy.within.work
    exact le_trans (by dsimp only [join]; omega) (pass_work_succ b h)

theorem pass_spec (h : ℕ) (hq : Small q b) (hb : (build h q).out.root ≤ Q)
    (hs : s.Valid cof Z Q (build h q).out.root) :
    Passed (pass b cof (build h q).out s) q b h Q cof Z := by
  induction h generalizing q s with
  | zero =>
    have hl : s.w < q 0 := hs.lt
    have hQ : 0 < Q := ((hq 0).1.trans_le hb)
    have hc := hs.c_le hQ
    have h1 : q 0 ≤ Q := hb
    have h2 := Nat.le_mul_of_pos_right Q hQ
    refine ⟨fun i hi => ?_, ⟨?_, ?_⟩⟩
    · rw [show i = 0 by simpa using hi]
      exact hs
    · change 4 ≤ passWork b 0
      simp only [passWork, pow_zero, Nat.zero_add, Nat.mul_one]
      omega
    · change max s.c s.w ≤ _
      omega
  | succ h ih =>
    let l := (build h q).out
    let r := (build h (fun i => q (2^h+i))).out
    have hprod : (build (h+1) q).out.root = l.root * r.root := by
      rw [build, root]
      simp only [build_width, l, r]
    have hQ := (build_spec hq (h+1)).pos.trans_le hb
    have he := (build_spec hq (h+1)).root
    rw [hprod] at hs hb he
    have hl : 0 < l.root := (build_spec hq h).pos
    have hr : 0 < r.root := (build_spec (hq.shift _) h).pos
    have hx := child_valid hs hl hr he
    have wx := child_within hs hl hr he hQ hb
    have tx := ih hq ((Nat.le_mul_of_pos_right _ hr).trans hb) hx
    rw [Nat.mul_comm l.root r.root] at hs hb he
    have hy := child_valid hs hr hl he
    have wy := child_within hs hr hl he hQ hb
    have ty := ih (hq.shift _) ((Nat.le_mul_of_pos_right _ hl).trans hb) hy
    rw [build, pass]
    simp only [build_width, show 2^h + 2^h = (2:ℕ)^(h+1) by rw [pow_succ, Nat.mul_two]]
    exact join_passed wx wy tx ty

/-- The root cofactor is one. A product of one occurs for empty or all-padding
input. The residue at that root is zero. -/
def cofactor (b : ℕ) (t : Tree) : Run (ℕ → Cell) :=
  let r := pass b true t ⟨1, if t.root = 1 then 0 else 1⟩
  {r with work := r.work + 4}

theorem cofactor_spec (h : ℕ) (hq : Small q b) :
    let t := (build h q).out
    let r := cofactor b t
    (∀ i, i < 2^h → (r.out i).Valid true 1 t.root (q i)) ∧
    r.Within (passWork b h + 4) (2*(t.root*t.root)) := by
  let t := (build h q).out
  have hp : 0 < t.root := (build_spec hq h).pos
  have hs : (Cell.mk 1 (if t.root = 1 then 0 else 1)).Valid true 1 t.root t.root := by
    refine ⟨by simp, ?_, ?_⟩
    · dsimp only
      split <;> omega
    · dsimp only
      split
      next e => simp [e, Int.ModEq]
      next => simp
  have r := pass_spec h hq le_rfl hs
  exact ⟨r.atLeaf, ⟨Nat.add_le_add_right r.within.work _, r.within.peak⟩⟩

/-- One signed reduction at the root of the stored tree, followed by the
remainder pass. There is no per-leaf division of the full input. -/
def decode (b w : ℕ) (t : Tree) (Z : ℤ) : Run (ℕ → Cell) :=
  let u := residue (w+1) Z t.root
  let r := pass b false t ⟨1, u.out⟩
  ⟨r.out, u.work + r.work + 4, max u.peak r.peak⟩

theorem decode_spec {w : ℕ} (h : ℕ) (hq : Small q b) (hz : Z.natAbs ≤ 2^w) :
    let t := (build h q).out
    let r := decode b w t Z
    (∀ i, i < 2^h → ((r.out i).w : ℤ) = Z % q i) ∧
    r.Within (16*(w+1) + 14 + passWork b h) (max (2*Z.natAbs) (2*(t.root*t.root))) := by
  let t := (build h q).out
  have hp : 0 < t.root := (build_spec hq h).pos
  have hu := fuel_ok hz hp
  have he := residue_spec hu
  have hs : (Cell.mk 1 (residue (w+1) Z t.root).out).Valid false Z t.root t.root := by
    refine ⟨by simp, ?_, ?_⟩
    · have hl := Int.emod_lt_of_pos Z (show 0 < (t.root : ℤ) by omega)
      dsimp only
      omega
    · dsimp only
      rw [he, Int.natCast_one, mul_one]
      exact Int.mod_modEq _ _
  have r := pass_spec h hq le_rfl hs
  refine ⟨fun i hi => ?_, ⟨?_, ?_⟩⟩
  · have hv := r.atLeaf i hi
    have h₁ := hv.product
    simp [factor] at h₁
    have h₂ := hv.residue.eq
    rw [h₁, Int.natCast_one, mul_one, Int.emod_eq_of_lt (by omega) (by exact_mod_cast hv.lt)] at h₂
    exact h₂
  · refine (Nat.add_le_add_right (Nat.add_le_add (residue_within hu).work r.within.work) 4).trans ?_
    omega
  · have hh := Nat.le_mul_of_pos_right t.root hp
    change _ ≤ max (2*Z.natAbs) (2*(t.root*t.root))
    exact max_le ((residue_within hu).peak.trans (by omega))
      (r.within.peak.trans (le_max_right ..))

end WalshSigns.Scan.Packing.Tree
