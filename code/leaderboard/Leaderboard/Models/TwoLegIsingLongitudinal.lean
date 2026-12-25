/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Ring.Gap
public import CertifiedGaps.Local.Pauli

/-!
# The two-leg Ising ladder in transverse and longitudinal fields

`H_L = -∑_{legs} ZᵢZⱼ - ∑_{rungs} ZᵢZⱼ - g ∑ᵢ Xᵢ - h ∑ᵢ Zᵢ` (Pauli matrices) on a periodic ring
of `L` two-spin rungs (`2L` spins). It is a reflection-positive ring of rungs (`model g h`) with
cell space `Fin 2 × Fin 2` (leg `1` ⊗ leg `2`), bond factors `Z ⊗ 1` and `1 ⊗ Z` (so
`-h_bond = ∑_{legs} Z ⊗ Z`), and the rung interaction plus transverse and longitudinal fields as
the real symmetric on-site term `o = -Z ⊗ Z - g (X ⊗ 1 + 1 ⊗ X) - h (Z ⊗ 1 + 1 ⊗ Z)`. No basis
change is needed.

## Main results

* `Leaderboard.Models.TwoLegIsingLongitudinal.model`: the two-leg Ising ladder in transverse
  field `g` and longitudinal field `h` as an `RPRing`.
-/

@[expose] public section

open Matrix Real
open scoped Kronecker

namespace Leaderboard.Models.TwoLegIsingLongitudinal

open CertifiedGaps

/-- The two-leg Ising ladder in transverse field `g` and longitudinal field `h`, as a
reflection-positive ring of rungs in the physical `Z` basis. -/
noncomputable def model (g h : ℝ) : RPRing (Fin 2 × Fin 2) (Fin 2) where
  C := ![pauliZ ⊗ₖ 1, 1 ⊗ₖ pauliZ]
  o := -(pauliZ ⊗ₖ pauliZ) - g • (pauliX ⊗ₖ 1 + 1 ⊗ₖ pauliX) - h • (pauliZ ⊗ₖ 1 + 1 ⊗ₖ pauliZ)
  C_symm α := by
    left
    fin_cases α <;> simp [← kroneckerMap_transpose, pauliZ_transpose]
  o_symm := by
    simp [transpose_sub, transpose_add, transpose_smul, ← kroneckerMap_transpose,
      pauliZ_transpose, pauliX_transpose]

end Leaderboard.Models.TwoLegIsingLongitudinal
