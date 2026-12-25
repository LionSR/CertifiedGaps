/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.Local.SpinOne
public import CertifiedGaps.Local.SpinTwoCartesian
public import CertifiedGaps.Transfer.SingleSiteA4

/-!
# Tetrahedral symmetry of the spin-two generators

The half turns act on the three bond labels by the usual Cartesian signs. On the site
basis they fix both diagonal quadrupoles. Cycling the axes permutes the off-diagonal
quadrupoles and rotates the plane of the diagonal ones by a third of a turn.
-/

@[expose] public section

noncomputable section

namespace CertifiedGaps.SpinTwoHeisenberg

open Matrix Real SingleSite SpinTwo

/-- Site action of the cyclic permutation of the three Cartesian axes. -/
def axisCycle : Matrix (Fin 5) (Fin 5) ℝ :=
  !![0, 0, 1, 0, 0;
     1, 0, 0, 0, 0;
     0, 1, 0, 0, 0;
     0, 0, 0, -1 / 2, √3 / 2;
     0, 0, 0, -√3 / 2, -1 / 2]

/-- Cycling the site basis intertwines the generators with the label cycle. -/
theorem axisCycle_mul_G (α : Fin 3) : axisCycle * G α = G (finRotate 3 α) * axisCycle :=
  Matrix.ext fun i j ↦ by
    fin_cases α <;> fin_cases i <;> fin_cases j <;>
      norm_num [Matrix.mul_apply, Fin.sum_univ_five, axisCycle, G]
    all_goals linarith [Real.sq_sqrt (show (0 : ℝ) ≤ 3 by norm_num)]

theorem axisCycle_orthogonal : axisCycle * star axisCycle = 1 :=
  Matrix.ext fun i j ↦ by
    fin_cases i <;> fin_cases j <;>
      norm_num [Matrix.mul_apply, Fin.sum_univ_five, axisCycle, star_eq_conjTranspose,
        Matrix.one_apply]
    all_goals linarith [Real.sq_sqrt (show (0 : ℝ) ≤ 3 by norm_num)]

def cycleUnitary : unitary (Matrix (Fin 5) (Fin 5) ℝ) :=
  ⟨axisCycle, Unitary.mem_iff.mpr
    ⟨mul_eq_one_comm.mp axisCycle_orthogonal, axisCycle_orthogonal⟩⟩

def cycleSymmetry : LabelSymmetry G (0 : Matrix (Fin 5) (Fin 5) ℝ) where
  perm := finRotate 3
  map := conjAlgHom cycleUnitary
  trace_map := trace_conjAlgHom _
  map_C α := show axisCycle * G α * star axisCycle = G (finRotate 3 α) by
    rw [axisCycle_mul_G, Matrix.mul_assoc, axisCycle_orthogonal, Matrix.mul_one]
  map_o := map_zero _

-- The signs on the three bond labels and the five site coordinates are different.
def axisSymmetry (s : Fin 3 → ℝ) (r : Fin 5 → ℝ)
    (hs : ∀ α, s α * s α = 1) (hr : ∀ i, r i * r i = 1)
    (h : ∀ α i j, r i * r j * G α i j = s α * G α i j) :
    SignSymmetry G (0 : Matrix (Fin 5) (Fin 5) ℝ) where
  sign := s
  sign_sq := hs
  map := conjAlgHom (signUnitary r hr)
  trace_map := trace_conjAlgHom _
  map_C α := (conjAlgHom_signUnitary_apply r hr (G α)).trans (Matrix.ext (h α))
  map_o := map_zero _

/-- Two Cartesian half turns and a cyclic axis permutation supply the tetrahedral
symmetry used by `SingleSite.A4Symmetry.sectorApprox_ion`. -/
def spinTwoA4 : A4Symmetry G (0 : Matrix (Fin 5) (Fin 5) ℝ) where
  x := axisSymmetry SpinOne.rotX ![1, -1, -1, 1, 1]
    (by norm_num [Fin.forall_fin_succ, SpinOne.rotX])
    (by norm_num [Fin.forall_fin_succ])
    (by norm_num [Fin.forall_fin_succ, SpinOne.rotX, G])
  y := axisSymmetry SpinOne.rotY ![-1, 1, -1, 1, 1]
    (by norm_num [Fin.forall_fin_succ, SpinOne.rotY])
    (by norm_num [Fin.forall_fin_succ])
    (by norm_num [Fin.forall_fin_succ, SpinOne.rotY, G])
  cycle := cycleSymmetry
  x_cycle α := show SpinOne.rotX (finRotate 3 α) = SpinOne.rotX α * SpinOne.rotY α by
    fin_cases α <;> norm_num [SpinOne.rotX, SpinOne.rotY]
  y_cycle α := by fin_cases α <;> rfl
  cycle_cube α := by fin_cases α <;> rfl

/-- The product of the two sign symmetries is the half turn at the z seam. -/
theorem spinTwoA4_sz : spinTwoA4.sz = SpinOne.rotZ :=
  funext fun α ↦ show SpinOne.rotX α * SpinOne.rotY α = SpinOne.rotZ α by
    fin_cases α <;> norm_num [SpinOne.rotX, SpinOne.rotY, SpinOne.rotZ]

end CertifiedGaps.SpinTwoHeisenberg

end
