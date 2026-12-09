module

public import KVReads.SharedMarks.ChargedPacketReader
public meta import KVReads.SharedMarks.ChargedPacketReader

/-! Closed numerical replays of the packet reader. The zero-dimensional raw
call keeps the global header precision small. A separately supplied bank
exercises the one-dimensional sparse and dense arithmetic on actual BF16 rows. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedPacketReader.Fixtures

open KVReads.Moments.Parity (FiniteBF16)
open ChargedFixedTariffs ChargedPayloadCache

private def sample (n d : ℕ) : Input 1 1 n d :=
  let z := fun _ : Fin d => FiniteBF16.encodeSmall 0
  ⟨fun _ => z,z,fun _ => z,fun i _ => FiniteBF16.encodeSmall (i.elim 1 fun _ => 3),⟨z,z⟩⟩

private def stored (K : ℕ) : Installed (shape 1 1 1 0 1) :=
  let one : ChargedExp.Interval := ⟨1,1,0⟩
  ⟨[((one,one),0)],rfl,((⟨1,1⟩,K,4*K+6),77)⟩

private def observe {n d : ℕ} (r : Receipt 1 1 n d 0) :=
  (r.short,(r.bits 0).map (fun w => (w 0).toNat),r.visits.length,r.attempts.length,
    decide (0<r.setupWork),decide (0<r.headWork),decide (0<r.denseWork))

-- Reference-only raw call through its concrete finite-index setup.
/-- info: some (true, some 1065353216, 0, 0, true, false, true) -/
#guard_msgs in
#eval (readCall (sample 0 0) 1 0 0 0 (fun _ _ _ => false) (fun _ _ _ => false)).map observe

-- A final sparse issue from a prepared bank reads the saved reference.
/-- info: some (false, some 1065353216, 1, 0, true, true, false) -/
#guard_msgs in
#eval (readPrepared (sample 0 1) (stored 1) (boot (sample 0 1)) 0 0
  (fun _ _ _ => false) (fun _ _ _ => false)).map observe

-- A shared dense image computes (1 + 3)/2 in the positive-dimensional case.
/-- info: some (true, some 1073741824, 0, 0, true, false, true) -/
#guard_msgs in
#eval (readPrepared (sample 1 1) (stored 3) (boot (sample 1 1)) 0 0
  (fun _ _ _ => false) (fun _ _ _ => false)).map observe


private def paidExample (g m : Bool) :=
  let result := readCall (sample 1 0) 100000 0 8 8 (fun _ _ _ => g) (fun _ _ _ => m)
  result.map fun r => (observe r,r.sparseKeyReads.map Fin.val,r.sparseValueReads.map Fin.val,
    decide (0<r.gapWork),decide (0<r.markWork),r.rankSteps)

/-- info: some ((false, some 1065353216, 1, 1, true, true, false), [], [], true, false, 0) -/
#guard_msgs in
#eval paidExample false false

/-- info: some ((false, some 1075196991, 1, 1, true, true, false), [0], [0], true, true, 0) -/
#guard_msgs in
#eval paidExample true false

/-- info: some ((false, some 1065353216, 1, 1, true, true, false), [0], [], true, true, 0) -/
#guard_msgs in
#eval paidExample true true

/-- info: true -/
#guard_msgs in
#eval (readCall (sample 1 0) 100000 0 0 8 (fun _ _ _ => true) (fun _ _ _ => false)).isNone

-- The funded prefix is retained while the triggering proposal stays unread.
private def overrunExample :=
  let call := readCall (sample 31 0) 100000 0 8 0 (fun _ _ _ => true) (fun _ _ _ => false)
  call.map fun r => (observe r,r.sparseKeyReads.length,r.sparseKeyReads.map Fin.val == List.range 22,
    r.sparseValueReads.length,r.visits.head?.bind fun v => v.outcome.elim some (fun _ => none))

/-- info: some ((false, some 1077673984, 1, 23, true, false, true), 22, true, 0, some 22) -/
#guard_msgs in
#eval overrunExample

end KVReads.SharedMarks.ChargedPacketReader.Fixtures
