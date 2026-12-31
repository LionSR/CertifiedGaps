/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/

/-!
# The checker of a pressure-comparison certificate, in integers

This module has no imports, so that the data modules which run `check` in the kernel stay small.
`Leaderboard.PressureCheck` proves what a successful run means.

Numbers are natural numbers and integers. A table entry is a decimal `m / 10 ^ e` (`Dec`),
exponentials of rationals are fixed-point numbers in units `10⁻³⁰` (the Horner sums `loA`, `hiA`
of `Leaderboard.FixedEnclosure`), and a power `u ^ r` with rational `r` is compared through
logarithms: the certificate supplies `k` and `ℓ` with `u ≤ 10 ^ k e ^ (ℓ / 10³⁰)` and the checker
verifies them with one exponential.
-/

namespace Leaderboard.Pressure

/-- The scale of the fixed-point numbers. -/
def wsc : Nat := 10 ^ 30

/-- Horner form of `wsc · ∑_{j<k} xʲ/j! + a xᵏ/k!` for `x = p/q`, rounded down. -/
def loA (p q : Nat) : Nat → Nat → Nat
  | 0, a => a
  | k + 1, a => loA p q k (wsc + p * a / (q * (k + 1)))

/-- Horner form of `wsc · ∑_{j<k} xʲ/j! + a xᵏ/k!` for `x = p/q`, rounded up. -/
def hiA (p q : Nat) : Nat → Nat → Nat
  | 0, a => a
  | k + 1, a => hiA p q k (wsc + p * a / (q * (k + 1)) + 1)

/-- A lower bound of `wsc · e^{-p/q}` (if `neg`) or of `wsc · e^{p/q}`. -/
def eLo (neg : Bool) (p q : Nat) : Nat :=
  if neg then
    if 40 * q < p then 0 else wsc ^ 3 / hiA p (2 * q) 40 (2 * wsc) ^ 2
  else loA p (2 * q) 40 wsc ^ 2 / wsc

/-- An upper bound of `wsc · e^{-p/q}` (if `neg`) or of `wsc · e^{p/q}` (for `p/q ≤ 40`). -/
def eHi (neg : Bool) (p q : Nat) : Nat :=
  if neg then wsc ^ 3 / loA p (2 * q) 40 wsc ^ 2 + 1
  else hiA p (2 * q) 40 (2 * wsc) ^ 2 / wsc + 1

/-- A lower bound of `wsc · log 10`. -/
def ln10Lo : Nat := 2302585092994045684017991450000

/-- An upper bound of `wsc · log 10`. -/
def ln10Hi : Nat := 2302585092994045684017991460000

/-- A lower bound of `wsc · log 3`. -/
def ln3Lo : Nat := 1098612288668109691395245230000

/-- The three constants are checked with exponentials. -/
def constsOk : Bool :=
  decide (eHi false ln10Lo wsc ≤ 10 * wsc) && decide (10 * wsc ≤ eLo false ln10Hi wsc) &&
    decide (eHi false ln3Lo wsc ≤ 3 * wsc)

/-- Numerator and denominator of an upper bound of `e^{p/q} - 1`, for `p/q ≤ 20`. -/
def em1Hi (p q : Nat) : Nat × Nat :=
  if p * 1000000000 ≤ q then (p * (q + p), q * q) else (eHi false p q - wsc, wsc)

/-- Numerator and denominator of a lower bound of `e^{p/q} - 1`. -/
def em1Lo (p q : Nat) : Nat × Nat :=
  if p * 1000000000 ≤ q then (p, q) else (eLo false p q - wsc, wsc)

/-- The side conditions of `em1Hi` and `em1Lo`. -/
def em1Ok (p q : Nat) : Bool := decide (0 < q) && decide (p ≤ 20 * q)

/-- `N / D ≤ 10 ^ k · e^{l / wsc}`. -/
def leExp (N D : Nat) (k : Int) (l : Nat) : Bool :=
  match k with
  | Int.ofNat a => decide (N * wsc ≤ D * 10 ^ a * eLo false l wsc)
  | Int.negSucc a => decide (N * 10 ^ (a + 1) * wsc ≤ D * eLo false l wsc)

/-- `10 ^ k · e^{l / wsc} ≤ N / D`. -/
def geExp (N D : Nat) (k : Int) (l : Nat) : Bool :=
  decide (l ≤ 40 * wsc) &&
    match k with
    | Int.ofNat a => decide (D * 10 ^ a * eHi false l wsc ≤ N * wsc)
    | Int.negSucc a => decide (D * eHi false l wsc ≤ N * 10 ^ (a + 1) * wsc)

/-- An upper bound of `wsc · (k log 10) + l`. -/
def logHi (k : Int) (l : Nat) : Int :=
  (if 0 ≤ k then k * (ln10Hi : Int) else k * (ln10Lo : Int)) + (l : Int)

/-- A lower bound of `wsc · (k log 10) + l`. -/
def logLo (k : Int) (l : Nat) : Int :=
  (if 0 ≤ k then k * (ln10Lo : Int) else k * (ln10Hi : Int)) + (l : Int)

/-- `m (u₊ / m) ^ (rn / rd) ≤ v` for `u = uN / uD`, `v = vN / vD` and `m = 3` (if `three`) or
`m = 1`, with witnesses `u ≤ 10 ^ ku e^{lu / wsc}` and `10 ^ kv e^{lv / wsc} ≤ v`. -/
def powOk (three : Bool) (uN : Int) (uD : Nat) (vN : Int) (vD : Nat) (rn rd : Nat)
    (ku : Int) (lu : Nat) (kv : Int) (lv : Nat) : Bool :=
  decide (0 ≤ vN) && decide (0 < rd) && decide (rd ≤ rn) && decide (0 < uD) && decide (0 < vD) &&
    (decide (uN ≤ 0) ||
      (leExp uN.toNat uD ku lu && geExp vN.toNat vD kv lv &&
        decide (((rd : Int) - (rn : Int)) * (if three then (ln3Lo : Int) else 0) +
          (rn : Int) * logHi ku lu ≤ (rd : Int) * logLo kv lv)))

/-- A decimal `m / 10 ^ e`. -/
structure Dec where
  m : Nat
  e : Nat

/-- A move: `kind` is 0 (time), 1 (time from the first inverse temperature, with trial
weights) or 2 (space), `pred` the earlier index, and the rest the witnesses of `powOk`. -/
structure Step where
  kind : Nat
  pred : Nat
  ku : Int
  lu : Nat
  kv : Int
  lv : Nat

/-- A certificate: lengths `ns`, doubled inverse temperatures `hs`, rates `xs` and `ys` as
fractions, the table `tbl` of bounds `A i j`, the moves (`steps i (j - 1)` for `j ≥ 1`), the
trial energies `us i` as fractions (empty at a length without trials), and the columns `tw` and
rows `sw` of the strict comparisons. -/
structure Data where
  ns : List Nat
  hs : List Nat
  xs : List (Nat × Nat)
  ys : List (Nat × Nat)
  tbl : List (List Dec)
  steps : List (List Step)
  us : List (List (Nat × Nat))
  tw : List Nat
  sw : List Nat

namespace Data

variable (D : Data)

def n (i : Nat) : Nat := D.ns.getD i 0
def h (j : Nat) : Nat := D.hs.getD j 0
def x (i : Nat) : Nat × Nat := D.xs.getD i (0, 1)
def y (j : Nat) : Nat × Nat := D.ys.getD j (0, 1)
def a (i j : Nat) : Dec := (D.tbl.getD i []).getD j ⟨0, 0⟩
def st (i j : Nat) : Step := (D.steps.getD i []).getD (j - 1) ⟨3, 0, 0, 0, 0, 0⟩
def u (i : Nat) : List (Nat × Nat) := D.us.getD i []

end Data

/-- `bandLo h us / wsc ≤ ∑ 6 e^{-(h/2) u}` over the energies `u` of `us`. -/
def bandLo (h : Nat) (us : List (Nat × Nat)) : Nat :=
  (us.map fun u => 6 * eLo true (h * u.1) (2 * u.2)).sum

/-- `e^{-p/q} ≤ c / (wsc · 10 ^ k)` for the pair `(k, c)`. -/
def eNegHi (p q : Nat) : Nat × Nat :=
  let k := p * wsc / (q * ln10Hi)
  (k, eHi true (p * wsc - k * (q * ln10Hi)) (q * wsc))

/-- The decimal exponent of the denominators of `bandHi`. -/
def bandExp : Nat := 1000

/-- A power of ten. -/
def p10 (k : Nat) : Nat := 10 ^ k

/-- The denominator of `bandHi`. -/
def bandW : Nat := wsc * p10 bandExp

/-- `∑ 6 e^{-(h/2) u} ≤ bandHi h us / bandW`. -/
def bandHi (h : Nat) (us : List (Nat × Nat)) : Nat :=
  (us.map fun u =>
    6 * ((eNegHi (h * u.1) (2 * u.2)).2 * p10 (bandExp - (eNegHi (h * u.1) (2 * u.2)).1))).sum

/-- A move in time. -/
def timeOk (D : Data) (i j : Nat) : Bool :=
  let s := D.st i j
  let k := s.pred
  let q := 2 * (D.x i).2
  let pj := (D.x i).1 * D.n i * D.h j
  let pk := (D.x i).1 * D.n i * D.h k
  let hi := em1Hi pj q
  let lo := em1Lo pk q
  let ao := D.a i k
  let an := D.a i j
  decide (k < j) && em1Ok pj q && em1Ok pk q &&
    powOk true ((ao.m * lo.2 : Nat) - (lo.1 * 10 ^ ao.e : Nat)) (10 ^ ao.e * lo.2)
      ((an.m * hi.2 : Nat) - (hi.1 * 10 ^ an.e : Nat)) (10 ^ an.e * hi.2) (D.h j) (D.h k)
      s.ku s.lu s.kv s.lv

/-- A move in time from the first inverse temperature, with trial weights. -/
def trialOk (D : Data) (i j : Nat) : Bool :=
  let s := D.st i j
  let q := 2 * (D.x i).2
  let pj := (D.x i).1 * D.n i * D.h j
  let p0 := (D.x i).1 * D.n i * D.h 0
  let hi := em1Hi pj q
  let lo := em1Lo p0 q
  let sb := D.a i 0
  let an := D.a i j
  let bl := bandLo (D.h 0) (D.u i)
  let bh := bandHi (D.h j) (D.u i)
  let w := bandW
  !(D.u i).isEmpty && (D.u i).all (fun u => decide (0 < u.2)) && em1Ok pj q && em1Ok p0 q &&
    powOk true
      ((sb.m * wsc * lo.2 : Nat) - (bl * 10 ^ sb.e * lo.2 : Nat) - (lo.1 * 10 ^ sb.e * wsc : Nat))
      (10 ^ sb.e * wsc * lo.2)
      ((an.m * hi.2 * w : Nat) - (hi.1 * 10 ^ an.e * w : Nat) - (bh * 10 ^ an.e * hi.2 : Nat))
      (10 ^ an.e * hi.2 * w) (D.h j) (D.h 0) s.ku s.lu s.kv s.lv

/-- A move in space, with multiplicity 3 (if `ms3`) or 1. -/
def spaceOk (ms3 : Bool) (D : Data) (i j : Nat) : Bool :=
  let s := D.st i j
  let k := s.pred
  let q := 2 * (D.y j).2
  let pi := (D.y j).1 * D.n i * D.h j
  let pk := (D.y j).1 * D.n k * D.h j
  let hi := em1Hi pi q
  let lo := em1Lo pk q
  let ao := D.a k j
  let an := D.a i j
  decide (k < i) && em1Ok pi q && em1Ok pk q &&
    powOk ms3 ((ao.m * lo.2 : Nat) - (lo.1 * 10 ^ ao.e : Nat)) (10 ^ ao.e * lo.2)
      ((an.m * hi.2 : Nat) - (hi.1 * 10 ^ an.e : Nat)) (10 ^ an.e * hi.2) (D.n i) (D.n k)
      s.ku s.lu s.kv s.lv

/-- The move of the grid point `(i, j)`, `j ≥ 1`. -/
def stepOk (ms3 : Bool) (D : Data) (i j : Nat) : Bool :=
  match (D.st i j).kind with
  | 0 => timeOk D i j
  | 1 => trialOk D i j
  | 2 => spaceOk ms3 D i j
  | _ => false

/-- The strict comparison of length `i`: `1 + A i j < e^{x n t}` at the column `j = tw i`. -/
def thermalOk (D : Data) (i : Nat) : Bool :=
  let j := D.tw.getD i 0
  let q := 2 * (D.x i).2
  let p := (D.x i).1 * D.n i * D.h j
  let lo := em1Lo p q
  decide (j < D.hs.length) && em1Ok p q && decide ((D.a i j).m * lo.2 < lo.1 * 10 ^ (D.a i j).e)

/-- The strict comparison of the inverse temperature `j`, at the row `i = sw j`. -/
def spatialOk (D : Data) (j : Nat) : Bool :=
  let i := D.sw.getD j 0
  let q := 2 * (D.y j).2
  let p := (D.y j).1 * D.n i * D.h j
  let lo := em1Lo p q
  decide (i < D.ns.length) && em1Ok p q && decide ((D.a i j).m * lo.2 < lo.1 * 10 ^ (D.a i j).e)

/-- The moves of row `i`. -/
def rowOk (ms3 : Bool) (D : Data) (i : Nat) : Bool :=
  (List.range D.hs.length).all fun j => j == 0 || stepOk ms3 D i j

/-- The conditions on the grid and the strict comparisons. -/
def frameOk (D : Data) : Bool :=
  decide (0 < D.ns.length) && decide (0 < D.hs.length) &&
    decide ((D.x (D.ns.length - 1)).1 = 0) &&
    ((List.range D.ns.length).all fun i => decide (0 < D.n i) && decide (0 < (D.x i).2)) &&
    ((List.range D.hs.length).all fun j => decide (0 < D.h j) && decide (0 < (D.y j).2)) &&
    ((List.range (D.ns.length - 1)).all fun i => thermalOk D i) &&
    ((List.range D.hs.length).all fun j => spatialOk D j)

/-- The grid is increasing, the lengths are even, and the first bound is at most 3 at a length
with trial energies. -/
def gridOk (D : Data) : Bool :=
  ((List.range (D.ns.length - 1)).all fun i => decide (D.n i < D.n (i + 1))) &&
    ((List.range (D.hs.length - 1)).all fun j => decide (D.h j < D.h (j + 1))) &&
    ((List.range D.ns.length).all fun i => decide (D.n i % 2 = 0) &&
      ((D.u i).isEmpty || decide ((D.a i 0).m ≤ 3 * 10 ^ (D.a i 0).e)))

/-- The bounds at the seed: row `i` has length `n` and row `i'` length `2 n`, column `j` is the
inverse temperature `h / 2`, and `2 A i j ≤ 10 ^ -k`, `A i' j ≤ 10 ^ -k`. -/
def seedOk (D : Data) (i i' j n h k : Nat) : Bool :=
  decide (i < D.ns.length) && decide (i' < D.ns.length) && decide (j < D.hs.length) &&
    decide (D.n i = n) && decide (D.n i' = 2 * n) && decide (D.h j = h) &&
    decide (2 * (D.a i j).m * 10 ^ k ≤ 10 ^ (D.a i j).e) &&
    decide ((D.a i' j).m * 10 ^ k ≤ 10 ^ (D.a i' j).e)

/-- `e^{-p/q} ≥ c / (wsc · 10 ^ k)` for the pair `(k, c)`. -/
def eNegLo (p q : Nat) : Nat × Nat :=
  let k := p * wsc / (q * ln10Lo) + 1
  (k, eLo false (k * (q * ln10Lo) - p * wsc) (q * wsc))

/-- Interpolation between the lengths `l = n i` and `h = n (i + 1) ≤ 2 l` at column `j`, for
the gap `cn / cd`: with `A = A i j` and `w = (h / l) A + (h / l - 1) A²`, which bounds
`(1 + A) ^ (h / l) - 1`, the check is `w < 3 e^{-(cn / cd) h j / 2}`. -/
def interpOk (D : Data) (cn cd i j : Nat) : Bool :=
  let l := D.n i
  let h := D.n (i + 1)
  let m := (D.a i j).m
  let e := (D.a i j).e
  let lo := eNegLo (cn * D.h j) (2 * cd)
  decide (j < D.hs.length) && decide (0 < cd) && decide (l ≤ h) && decide (h ≤ 2 * l) &&
    decide ((h * m * 10 ^ e + (h - l) * m * m) * (wsc * 10 ^ lo.1) <
      3 * lo.2 * (l * 10 ^ e * 10 ^ e))

/-- The interpolation checks of the rows below `top`, at the columns `cols`. -/
def interpAll (D : Data) (cn cd top : Nat) (cols : List Nat) : Bool :=
  (List.range top).all fun i => interpOk D cn cd i (cols.getD i 0)

/-- `e^{k p / q} ≤ N`, by `k`-th powers of the fixed-point exponential. -/
def rateOk (p q k N : Nat) : Bool :=
  decide (0 < q) && decide (p ≤ 40 * q) && decide (eHi false p q ^ k ≤ N * wsc ^ k)

/-- The whole certificate. -/
def check (ms3 : Bool) (D : Data) : Bool :=
  constsOk && frameOk D && (List.range D.ns.length).all fun i => rowOk ms3 D i

end Leaderboard.Pressure
