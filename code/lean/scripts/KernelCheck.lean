module

meta import Lean.Elab.Command

/-
Run with `KERNEL_CHECK_MODULE=Module.Name lake env lean code/lean/scripts/KernelCheck.lean`.

Lean 4.36.0-rc1's leanchecker crashes locally when replaying a second module in one process.
Its CLI also expands namespace prefixes, so invoking it once per module is not exact selection.
Call the unchanged bundled replay routine once instead: it checks all declaration data parts
with the same kernel and imported environment. A separate process bounds each replay's lifetime.
LeanChecker is not a module, so a module cannot import it: its routine is loaded at run time.
-/

open Lean

/-- The routine `replayFromImports` of the LeanChecker bundled with the toolchain. -/
meta unsafe def bundledReplay : IO (Name → IO Unit) := do
  enableInitializersExecution
  let env ← importModules #[{ module := `LeanChecker }] {} (loadExts := true)
  IO.ofExcept <| env.evalConst (Name → IO Unit) {} `replayFromImports

#eval show IO Unit from do
  let some module ← IO.getEnv "KERNEL_CHECK_MODULE"
    | throw <| IO.userError "KERNEL_CHECK_MODULE is required"
  if module.toName.isAnonymous then
    throw <| IO.userError "KERNEL_CHECK_MODULE must name a module"
  initSearchPath (← findSysroot)
  IO.println s!"replaying {module}"
  (← bundledReplay) module.toName
