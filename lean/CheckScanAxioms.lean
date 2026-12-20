module

import all WalshSigns.Scan.Product
import all WalshSigns.Scan.Taylor
import all WalshSigns.Scan.Replay.Boundaries
import all WalshSigns.Scan.Replay
import all WalshSigns.Scan.Packing.Replay
import all WalshSigns.Research.RectangularTrades
meta import KVReads.AxiomAudit

open Lean Elab Command

/- Ensure no source under either prefix has silently dropped out of the audit.
The existing project auditor checks each declaration's transitive dependencies. -/
run_cmd do
  let env ← getEnv
  for dir in ["WalshSigns/Scan", "WalshSigns/Research"] do
    let files ← liftIO (System.FilePath.mk dir).walkDir
    let sources := files.filter fun path => path.extension == some "lean"
    for path in sources do
      let mod := (path.withExtension "").components.foldl Name.str Name.anonymous
      unless env.allImportedModuleNames.contains mod do
        throwError "{mod} is missing from the scan audit"
    logInfo m!"Found {sources.size} source modules under {dir}"
  KVReads.auditAxioms #[`WalshSigns.Scan, `WalshSigns.Research]

#print axioms WalshSigns.CappedEnergy.select_spec
#print axioms WalshSigns.RectangularTrades.counterexample
#print axioms WalshSigns.Scan.Taylor.product_le
#print axioms WalshSigns.Scan.Grid.gap_pair
#print axioms WalshSigns.Scan.table_selection
#print axioms WalshSigns.Scan.large_bank
#print axioms WalshSigns.Scan.product_selection
#print axioms WalshSigns.Scan.product_entry
#print axioms WalshSigns.Scan.circuit_selection
#print axioms WalshSigns.Scan.circuit_outputs
#print axioms WalshSigns.Scan.table_spec
#print axioms WalshSigns.Scan.circuit_spec
#print axioms WalshSigns.Scan.table_registers
#print axioms WalshSigns.Scan.circuit_registers
#print axioms WalshSigns.Scan.Accounting.signedWidth
#print axioms WalshSigns.Scan.Margin.meets
#print axioms WalshSigns.Scan.Access.check
#print axioms WalshSigns.Scan.Access.run
#print axioms WalshSigns.Scan.Accounting.uniform
#print axioms WalshSigns.Scan.Accounting.register_le
#print axioms WalshSigns.Scan.Direction.good
#print axioms WalshSigns.Scan.Direction.within
#print axioms WalshSigns.Scan.Outer.run_spec
#print axioms WalshSigns.Scan.Outer.Meter.run_within
#print axioms WalshSigns.Scan.Parameters.compute_eq
#print axioms WalshSigns.Scan.Outer.Search.threshold_examples
#print axioms WalshSigns.Scan.Setup.direction
#print axioms WalshSigns.Scan.Hash.scattered
#print axioms WalshSigns.Scan.Primes.emit_eq
#print axioms WalshSigns.Scan.Primes.first_spec
#print axioms WalshSigns.Scan.Primes.nextPrime_spec
#print axioms WalshSigns.Scan.Primes.work_bound
#print axioms WalshSigns.Scan.Rough.solve_spec
#print axioms WalshSigns.Scan.Blocks.run_spec
#print axioms WalshSigns.Scan.Padding.transport
#print axioms WalshSigns.Scan.Padding.parentTable_read
#print axioms WalshSigns.Scan.Blocks.mask_request
#print axioms WalshSigns.Scan.Evaluate.bank_spec
#print axioms WalshSigns.Scan.Evaluate.matrix_spec
#print axioms WalshSigns.Scan.Packing.power_spec
#print axioms WalshSigns.Scan.Packing.ask_spec
#print axioms WalshSigns.Scan.Packing.divide_spec
#print axioms WalshSigns.Scan.Packing.inverse_spec
#print axioms WalshSigns.Scan.Packing.Replay.inverse_schedule
#print axioms WalshSigns.Scan.Packing.prepare_spec
#print axioms WalshSigns.Scan.Circuit.transpose_spec
#print axioms WalshSigns.Scan.Circuit.encoder_registers
#print axioms WalshSigns.Scan.Circuit.encoder_spec
#print axioms WalshSigns.Scan.Circuit.report_spec
#print axioms WalshSigns.Scan.Certificate.meets_of_run
#print axioms WalshSigns.Scan.Certificate.run_of_margin
