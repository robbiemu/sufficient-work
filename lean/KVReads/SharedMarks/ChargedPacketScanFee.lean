module

public import KVReads.SharedMarks.ChargedPacketScanShape

/-! Width-priced bounds for actual sparse cache touches. Payload lane access
uses a single address comparison per scanned association; whole-row control
and list operations may be conservatively charged squared address width. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPayloadCache

open ChargedPacketReader ChargedSeedCall ChargedFixedTariffs ChargedReader ChargedBits
open ChargedPayloadWork (sum_map_le_mul)

variable {H V n d k : ℕ}

def across {α : Type*} (xs : List α) (f : α → ℕ) := (xs.map f).sum

theorem fill_misses_le {α X : Type*} [DecidableEq α] (source : α → X) (qs : List α) (xs : Bank α X) :
    (fill source qs xs).2.length ≤ qs.length := by
  induction qs generalizing xs with
  | nil => rfl
  | cons a qs ih =>
    cases h : lookup xs a with
    | none => simpa [fill,h] using ih ((a,source a)::xs)
    | some v => simpa [fill,h] using (ih xs).trans (Nat.le_succ qs.length)

/-- The first component counts address and head scans, loop steps, and the
paid-list deduplication. The second counts scalar payload-lane lookups and
16-bit lane copies. Row lookups at every lane are charged even when the
compiler shares a previously applied row accessor. -/
def bandScans (input : Input H V n d) (s : CachedState H n d V k) (prev : List (RowRecord n k))
    (b : Band (Fin H) n d V k) (paid : List ℕ) : ℕ × ℕ :=
  let rows := paidFinRows n paid
  let needed := neededScan b.heads b.records rows
  let keys := fillScan (fun i => copyRow (input.poolKey i)) rows s.2.keys
  let vals := fillScan (fun i => copyRow (input.value (some i))) needed.1 s.2.values
  let serve := across rows (fun i => (locate prev i).2+(probe b.store.keys i).2+1)
  let head := across b.heads (fun h =>
    (filterScan (maskScan b.heads b.records h) rows).2 + (paidListRun n paid (b.mask h)).2)
  let lanes := across b.heads (fun h =>
    d*across rows (fun i => (probe b.store.keys i).2) +
    V*across (paidListRun n paid (b.mask h)).1 (fun i => (probe b.store.values i).2))
  (keys.2+vals.2+needed.2+serve+head,
    lanes + 16 * (d * keys.1.2.length + V * vals.1.2.length))

theorem bandScans_bounds (input : Input H V n d) (s : CachedState H n d V k)
    (prev : List (RowRecord n k)) (b : Band (Fin H) n d V k) (paid : List ℕ) (A : ℕ)
    (hp : paid.length ≤ A) (hr : b.records.length ≤ A) (hh : b.heads.length ≤ H)
    (hprev : prev.length ≤ A) (hok : s.2.keys.length ≤ A) (hov : s.2.values.length ≤ A)
    (hk : b.store.keys.length ≤ A) (hv : b.store.values.length ≤ A) :
    (bandScans input s prev b paid).1 ≤ 16*(H+1)^2*(A+2)^2 ∧
    (bandScans input s prev b paid).2 ≤ 48*(H+1)^2*(A+2)^2*workWidth H V n d := by
  let rows := paidFinRows n paid
  let needed := neededScan b.heads b.records rows
  have hrows : rows.length ≤ A := (paidFinRows_length_le n paid).trans hp
  obtain ⟨norm,nh⟩ := neededScan_spec b.heads b.records rows
  have hneed : needed.1.length ≤ A := by
    change (neededScan _ _ _).1.length ≤ A
    rw [norm]
    exact (List.length_filter_le ..).trans hrows
  have hn : needed.2 ≤ A*(H*(A+H+1)+1) := nh.trans (Nat.mul_le_mul hrows
    (Nat.succ_le_succ (Nat.mul_le_mul hh (Nat.succ_le_succ (Nat.add_le_add hr hh)))))
  let srcK := fun i => copyRow (input.poolKey i)
  let srcV := fun i => copyRow (input.value (some i))
  let keys := fillScan srcK rows s.2.keys
  let vals := fillScan srcV needed.1 s.2.values
  have kscan : keys.2 ≤ A*(A+A+1) := (fillScan_spec srcK rows s.2.keys).2.trans
    (Nat.mul_le_mul hrows (Nat.succ_le_succ (Nat.add_le_add hok hrows)))
  have vscan : vals.2 ≤ A*(A+A+1) := (fillScan_spec srcV needed.1 s.2.values).2.trans
    (Nat.mul_le_mul hneed (Nat.succ_le_succ (Nat.add_le_add hov hneed)))
  have serve := sum_map_le_mul rows (fun i => (locate prev i).2+(probe b.store.keys i).2+1) hrows
    (fun i _ => Nat.succ_le_succ (Nat.add_le_add ((locate_spec prev i).2.trans hprev) ((probe_spec _ i).2.trans hk)))
  have pd (h : Fin H) := paidListRun_spec paid (k:=0) (fun _ => b.mask) 0 h
  have hs (h : Fin H) : (filterScan (maskScan b.heads b.records h) rows).2 ≤ A*(A+H+1) :=
    (filterScan_spec _ rows _ (fun i => (maskScan_spec _ _ h i).2)).2.trans
      (Nat.mul_le_mul hrows (Nat.succ_le_succ (Nat.add_le_add hr hh)))
  have hd (h : Fin H) : (paidListRun n paid (b.mask h)).2 ≤ (A+2)^2 :=
    (pd h).2.2.2.trans (Nat.pow_le_pow_left (Nat.add_le_add_right hp 2) 2)
  have head := sum_map_le_mul b.heads _ hh (fun h _ => Nat.add_le_add (hs h) (hd h))
  have hits (h : Fin H) : (paidListRun n paid (b.mask h)).1.length ≤ A := (pd h).2.2.1.trans hp
  have rowK := sum_map_le_mul rows (fun i => (probe b.store.keys i).2) hrows (fun i _ => (probe_spec _ i).2.trans hk)
  have rowV (h : Fin H) := sum_map_le_mul (paidListRun n paid (b.mask h)).1 (fun i => (probe b.store.values i).2)
    (hits h) (fun i _ => (probe_spec _ i).2.trans hv)
  have lanes := sum_map_le_mul b.heads _ hh (fun h _ =>
    Nat.add_le_add (Nat.mul_le_mul_left d rowK) (Nat.mul_le_mul_left V (rowV h)))
  have nk : keys.1.2.length ≤ A := by
    change (fillScan srcK rows s.2.keys).1.2.length ≤ A
    rw [(fillScan_spec srcK rows s.2.keys).1]
    exact (fill_misses_le ..).trans hrows
  have nv : vals.1.2.length ≤ A := by
    change (fillScan srcV needed.1 s.2.values).1.2.length ≤ A
    rw [(fillScan_spec srcV needed.1 s.2.values).1]
    exact (fill_misses_le ..).trans hneed
  let W := workWidth H V n d
  have wd : d ≤ W := by dsimp [W,workWidth]; omega
  have wv : V ≤ W := by dsimp [W,workWidth]; omega
  constructor
  · refine (Nat.add_le_add (Nat.add_le_add (Nat.add_le_add (Nat.add_le_add kscan vscan) hn) serve) head).trans ?_
    nlinarith only [Nat.zero_le A,Nat.zero_le H,Nat.zero_le (H*A),Nat.zero_le (H^2*A),Nat.zero_le (H*A^2),
      Nat.zero_le (H^2*A^2),Nat.zero_le (H^2),Nat.zero_le (A^2)]
  · have lane' : _ ≤ H*(W*(A*A)+W*(A*A)) := lanes.trans (Nat.mul_le_mul_left H
      (Nat.add_le_add (Nat.mul_le_mul_right (A*A) wd) (Nat.mul_le_mul_right (A*A) wv)))
    have copies := Nat.mul_le_mul_left 16 (Nat.add_le_add (Nat.mul_le_mul wd nk) (Nat.mul_le_mul wv nv))
    refine (Nat.add_le_add lane' copies).trans ?_
    change _ ≤ 48*(H+1)^2*(A+2)^2*W
    calc
      _ = (2*H*A^2+32*A)*W := by ring
      _ ≤ _ := Nat.mul_le_mul_right W (by
        nlinarith only [Nat.zero_le A,Nat.zero_le H,Nat.zero_le (H*A),Nat.zero_le (H^2*A),Nat.zero_le (H*A^2),
          Nat.zero_le (H^2*A^2),Nat.zero_le (H^2),Nat.zero_le (A^2)])

end KVReads.SharedMarks.ChargedPayloadCache

