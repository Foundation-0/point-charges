import Lean
import HypAtiyahSutcliffe

open Lean in
run_cmd do
  let env ← getEnv
  let mut count : Nat := 0
  let some idx := env.getModuleIdx? `HypAtiyahSutcliffe | throwError "missing module"
  for n in env.header.moduleData[idx.toNat]!.constNames do
    if let some (.thmInfo _) := env.find? n then
      let deps := (← collectAxioms n).toList
      logInfo m!"{n} {deps}"
      unless deps.isEmpty do throwError "unexpected axioms {deps}"
      count := count + 1
  if count = 0 then throwError "incomplete scan"
  logInfo m!"{count} theorem declarations checked"
