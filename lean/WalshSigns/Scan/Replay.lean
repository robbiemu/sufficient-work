module

public import WalshSigns.Scan.Circuit.Run
public import WalshSigns.Scan.Hash.Cache
public import WalshSigns.Scan.Packing.Layout
meta import WalshSigns.Scan.Circuit.Run
meta import WalshSigns.Scan.Hash.Cache
meta import WalshSigns.Scan.Packing.Layout
import WalshSigns.Scan.Replay.Boundaries
import all Lean.Shell

/-!
# Small integer replays for the table and circuit scan

From the Lean package directory, run

```bash
set -o pipefail
lake --wfail build WalshSigns.Scan.Replay
lake env lean --run WalshSigns/Scan/Replay.lean \
  | python3 -B WalshSigns/Scan/Replay/reference.py --check
```

Inputs start at the two integer channels of the affine rows. We compare
recovered numerators before rescaling. The field and packing widths are
small fixture parameters. The real walks, cost bounds and final peak
guarantee are outside this replay. Replay.Boundaries checks selected
real-valued cases separately by proof.
-/

public section

namespace WalshSigns.Scan.Replay

open Padding
open Packing (Rows power reindex tableEncoder)

private def line {α : Type} [ToString α] (name : String) (xs : List α) : IO Unit :=
  IO.println s!"{name}\t{xs}"

private def setup : IO Unit := do
  line "prime-flags" ((Primes.flags 25 25).toList.map Bool.toNat)
  line "primes" (Primes.emit 29)
  line "prefix" (List.ofFn (Primes.first (show 3 ≤ 2^2 by decide)))
  line "thresholds" ([1, 2, 4, 11, 25].map Primes.nextPrime)
  line "heights" ([1, 2, 3, 4, 5].map fun d => (Setup.doubling d).1)
  line "padded" ((slots 2).map (pad fun j : Fin 3 => j.val+1))
  let labels := (labelTable 2).toList.filterMap id
  line "labels" (labels.map fun l => [l.1.val, l.2.toNat])
  let slots := (slotTable 3).toList.filterMap id
  line "slots" (slots.map fun j => [j.1.toNat, j.2.1.toNat, j.2.2.1.toNat])
  let bins := Hash.cache (Hash.maps (q := 5) 3)
  line "bins" (List.ofFn fun t => slots.map fun j => (bins t j).val)

/-- A nonsymmetric non-Hadamard table with a repeated output. -/
private def matrix : Rows (Fin 3) (Fin 4) :=
  reindex (Equiv.refl _) (slotsEquiv 2)
    ⟨fun _ _ => 1, fun i => pad (d := 3) fun j => if j = 1 ∨ (i = 1 ∧ j = 0) then -1 else 1⟩

private def circuit : Circuit.ProgramData ℤ 3 :=
  ⟨5, .gate (.gate .inputs [⟨0, 1⟩, ⟨1, -1⟩, ⟨2, 1⟩])
    [⟨3, 1⟩, ⟨0, -2⟩], #v[3, 4, 3]⟩

/-- Link the integer transpose pass to the packed query. The sum of the
nonnegative selectors bounds the magnitudes of both returned channels. -/
private def viaCircuit : Packing.Encoder 3 4 := fun c =>
  let total := Packing.encodeOne c.e (fun _ => 1)
  let t := Circuit.transposeRun circuit (fun i => (c.e i : ℤ))
  ⟨fun j => (total.out, if h : j.val < 3 then t.out[j.val] else 0),
    total.work + t.work, max total.peak total.out.natAbs⟩

private def bank (m : ℕ) : Rows (Fin (2*m)) (Fin 4) :=
  let u : Fin m → Vector ℤ 3 := fun i => if i.val = 0 then #v[1, 0, -1] else #v[0, -1, 1]
  let v : Fin m → Vector ℤ 3 := fun i => if i.val = 0 then #v[-3, 2, 1] else #v[2, 1, 3]
  reindex (labelEquiv m) (slotsEquiv 2)
    ⟨fun l => pad (d := 3) fun j => (u l.1)[j.val],
      fun l => pad (d := 3) fun j => if l.2 then (v l.1)[j.val] else -(v l.1)[j.val]⟩

-- The table packs the shorter axis. The circuit always packs the matrix.
-- Restore label-major order before comparing every row of each answer.
private def comparePowers {n : ℕ} (tag : String) (k : ℕ)
    (s : Packing.Blocks (Fin 4) (Fin n)) : IO Unit := do
  let p₂ := Primes.first (show 2 ≤ 2^2 by decide)
  let p₃ := Primes.first (show 3 ≤ 2^2 by decide)
  let x := power 3 3 1 k p₂ (tableEncoder (bank 1)) matrix s
  let y := power 3 1 3 k p₃ (tableEncoder matrix) (bank 2) s
  let c := power 3 1 3 k p₃ viaCircuit (bank 1) s
  line s!"{tag}/bank" (List.ofFn fun i => List.ofFn (x.out i))
  line s!"{tag}/matrix" (List.ofFn fun i => List.ofFn fun j => y.out j i)
  line s!"{tag}/circuit" (List.ofFn fun i => List.ofFn fun j => c.out j i)

def run : IO Unit := do
  setup
  let w : Fin 3 → ℤ := fun i => (#v[2, -3, 5] : Vector ℤ 3)[i.val]
  line "forward" (Circuit.forwardRun circuit w).out.toList
  line "transpose" (Circuit.transposeRun circuit w).out.toList
  let signs : Fin 4 → ℤ := fun j => if j = 1 then -1 else 1
  let pairs : Fin 4 → Fin 2 := fun j => if j.val < 2 then 0 else 1
  comparePowers (n := 1) "root" 1 ⟨fun _ => 0, signs⟩
  comparePowers "singletons" 2 ⟨id, signs⟩
  comparePowers "pairs" 3 ⟨pairs, signs⟩
  comparePowers "empty" 2 ⟨pairs, fun _ => 0⟩

end WalshSigns.Scan.Replay

def main : IO Unit := do
  Lean.Internal.setExitOnPanic true
  WalshSigns.Scan.Replay.run
