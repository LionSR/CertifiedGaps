/-
Copyright (c) 2026 thermal-mpo-gap contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: thermal-mpo-gap contributors
-/
module

public import CertifiedGaps.Local.SpinTwo

/-!
# Real spin-two generators

The Cartesian basis is ordered as the three off-diagonal quadrupoles yz, zx, xy,
followed by x² − y² and 3z² − r², each normalized. The generators are i times spin.
-/

@[expose] public section

noncomputable section

namespace CertifiedGaps.SpinTwo

open Real

/-- The real antisymmetric generators in Cartesian coordinates. -/
def G : Fin 3 → Matrix (Fin 5) (Fin 5) ℝ :=
  ![!![0, 0, 0, 1, √3;
       0, 0, -1, 0, 0;
       0, 1, 0, 0, 0;
       -1, 0, 0, 0, 0;
       -√3, 0, 0, 0, 0],
    !![0, 0, 1, 0, 0;
       0, 0, 0, 1, -√3;
       -1, 0, 0, 0, 0;
       0, -1, 0, 0, 0;
       0, √3, 0, 0, 0],
    !![0, -1, 0, 0, 0;
       1, 0, 0, 0, 0;
       0, 0, 0, -2, 0;
       0, 0, 2, 0, 0;
       0, 0, 0, 0, 0]]

end CertifiedGaps.SpinTwo

end
