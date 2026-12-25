/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
Authors: CertifiedGaps contributors
-/
module

public import CertifiedGaps.Ring.Variational
public import CertifiedGaps.Spectral.FunctionalCalculus
public import SeedKernel.Ising.Bridge
public import CertifiedGaps.ChainCheck

/-!
# One-sided seeds: a full trace on the small ring, one trial vector on the large ring

Draft for `SeedKernel` (METHOD.md, section 6). It is outside every Lake library; `replay.jl`
compiles it together with the generated points.

Reflection positivity gives `Z_{2n}(β) ≤ Z_n(β)²`. Hence an upper bound `U` on `Z_n(β)` and one
variational energy `E` of the ring of `2n` cells bound both seed purities (`purities_of_oneSided`):

  `P_s(n, β) ≥ e^{-βE} / U²`,   `P_τ(2n, β) ≥ (e^{-βE} / U²)²`.

No eigenvalue has to be counted or excluded on either ring.

* Upper bound (`partition_le`): with `P = L(q + B) - q H` entrywise nonnegative and `T₄` the
  Taylor polynomial of `exp`, `e^{-βH}` is at most a multiple of `T₄(...)^m`, a polynomial in `P`
  with natural coefficients. `traceCheck` squares it repeatedly on packed rows and rounds every
  entry up after each squaring, which is sound because all entries are nonnegative.
* Lower bound (`lt_partition`): `rayleighCheck` evaluates one Rayleigh quotient. The trial vector
  is untrusted.
* `gap_of_checks` combines them with a chain certificate for the longitudinal Ising chain.

The couplings are `g = G/q` and `h = B/q`, with `q`, `G`, `B` natural numbers.
-/

@[expose] public section

open Matrix CertifiedGaps CertifiedGaps.Spectral

namespace OneSided

/-! ### Forced evaluation -/

/-- `f n`, with `n` evaluated to a literal first (in the kernel, by the recursor). -/
def seq {α : Type} (n : ℕ) (f : ℕ → α) : α := Nat.rec (f 0) (fun k _ ↦ f (Nat.succ k)) n

@[simp] theorem seq_eq {α : Type} (n : ℕ) (f : ℕ → α) : seq n f = f n := by cases n <;> rfl

/-- `k (l.map f)`, with the entries of `l.map f` evaluated first. -/
def mapSeq {α : Type} (f : ℕ → ℕ) : List ℕ → (List ℕ → α) → α
  | [], k => k []
  | a :: t, k => seq (f a) fun y ↦ mapSeq f t fun ys ↦ k (y :: ys)

@[simp] theorem mapSeq_eq {α : Type} (f : ℕ → ℕ) (l : List ℕ) (k : List ℕ → α) :
    mapSeq f l k = k (l.map f) := by
  induction l generalizing k with
  | nil => rfl
  | cons a t ih => simp [mapSeq, ih]

/-- `∑ s ∈ [lo, lo + 2^n), f s`, by halving. -/
def sumB (f : ℕ → ℕ) : ℕ → ℕ → ℕ
  | 0, lo => f lo
  | n + 1, lo => sumB f n lo + sumB f n (lo + 2 ^ n)

theorem sumB_eq (f : ℕ → ℕ) (n lo : ℕ) : sumB f n lo = ∑ s ∈ Finset.range (2 ^ n), f (lo + s) := by
  induction n generalizing lo with
  | zero => simp [sumB]
  | succ n ih =>
    rw [sumB, ih, ih, pow_succ, mul_two, Finset.sum_range_add]
    simp [add_assoc]

/-! ### Packed rows -/

variable {L : ℕ}

/-- Spin configurations of `L` sites. -/
abbrev Cfg (L : ℕ) := Fin L → Fin 2

open SeedKernel.Ising (encode encode_lt encode_injective sum_encode flipAt encode_flipAt
  testBit_encode zR diagE foldl_add_eq_sum)

/-- The list `R` holds the rows of `A`, each packed in base `X`. -/
def Rep (X : ℕ) (R : List ℕ) (A : Matrix (Cfg L) (Cfg L) ℕ) : Prop :=
  ∀ σ, R.getD (encode σ) 0 = ∑ τ, A σ τ * X ^ encode τ

theorem digit_sum {X : ℕ} (hX : 0 < X) (f : ℕ → ℕ) (hf : ∀ j, f j < X) (N k : ℕ) (hk : k < N) :
    (∑ j ∈ Finset.range N, f j * X ^ j) / X ^ k % X = f k := by
  obtain ⟨m, rfl⟩ : ∃ m, N = k + (m + 1) := ⟨N - k - 1, by omega⟩
  have hlow : ∑ j ∈ Finset.range k, f j * X ^ j < X ^ k := by
    clear hk
    induction k with
    | zero => simp
    | succ k ih =>
      rw [Finset.sum_range_succ, pow_succ]
      have := hf k
      calc _ < X ^ k + f k * X ^ k := by omega
        _ = (f k + 1) * X ^ k := by ring
        _ ≤ X * X ^ k := Nat.mul_le_mul_right _ this
        _ = X ^ k * X := by ring
  rw [Finset.sum_range_add, Finset.sum_range_succ']
  have e : ∑ j ∈ Finset.range m, f (k + (j + 1)) * X ^ (k + (j + 1)) =
      X ^ k * (X * ∑ j ∈ Finset.range m, f (k + (j + 1)) * X ^ j) := by
    simp only [Finset.mul_sum]
    exact Finset.sum_congr rfl fun j _ ↦ by ring
  rw [e, show ∀ a b c : ℕ, a + (X ^ k * b + f (k + 0) * X ^ (k + 0)) =
    a + X ^ k * (b + f k) from fun a b c ↦ by simp; ring, Nat.add_mul_div_left _ _ (by positivity),
    Nat.div_eq_of_lt hlow, zero_add, Nat.mul_add_mod, Nat.mod_eq_of_lt (hf k)]
  all_goals exact 0

theorem digit_row {W : ℕ} (a : Cfg L → ℕ) (ha : ∀ τ, a τ < 2 ^ W) (ρ : Cfg L) :
    (∑ τ, a τ * (2 ^ W) ^ encode τ) >>> (W * encode ρ) % 2 ^ W = a ρ := by
  classical
  set f : ℕ → ℕ := fun s ↦ if h : s < 2 ^ L then a (finFunctionFinEquiv.symm ⟨s, h⟩) else 0
  have hfe (τ : Cfg L) : f (encode τ) = a τ := by
    simp only [f, encode_lt τ, dite_true]
    congr 1
    exact finFunctionFinEquiv.symm_apply_apply τ
  have hf (s : ℕ) : f s < 2 ^ W := by
    simp only [f]; split_ifs
    · exact ha _
    · positivity
  have : ∑ τ, a τ * (2 ^ W) ^ encode τ = ∑ s ∈ Finset.range (2 ^ L), f s * (2 ^ W) ^ s := by
    rw [← sum_encode (L := L) (fun s ↦ f s * (2 ^ W) ^ s)]
    simp only [hfe]
  rw [this, Nat.shiftRight_eq_div_pow, pow_mul, digit_sum (by positivity) f hf _ _ (encode_lt ρ),
    hfe]

theorem getD_of_lt {l : List ℕ} {i : ℕ} (h : i < l.length) : l.getD i 0 = l[i] := by
  simp [List.getD, h]

/-- Row sums at most `b`. -/
def RowLe (A : Matrix (Cfg L) (Cfg L) ℕ) (b : ℕ) : Prop := ∀ σ, ∑ τ, A σ τ ≤ b

theorem RowLe.entry {A : Matrix (Cfg L) (Cfg L) ℕ} {b : ℕ} (h : RowLe A b) (σ τ) : A σ τ ≤ b :=
  (Finset.single_le_sum (f := A σ) (fun _ _ ↦ Nat.zero_le _) (Finset.mem_univ τ)).trans (h σ)

theorem RowLe.mul {A B : Matrix (Cfg L) (Cfg L) ℕ} {a b : ℕ} (hA : RowLe A a) (hB : RowLe B b) :
    RowLe (A * B) (a * b) := fun σ ↦ by
  simp only [Matrix.mul_apply]
  rw [Finset.sum_comm]
  simp only [← Finset.mul_sum]
  calc ∑ ρ, A σ ρ * ∑ τ, B ρ τ ≤ ∑ ρ, A σ ρ * b :=
        Finset.sum_le_sum fun ρ _ ↦ Nat.mul_le_mul_left _ (hB ρ)
    _ = (∑ ρ, A σ ρ) * b := by rw [Finset.sum_mul]
    _ ≤ a * b := Nat.mul_le_mul_right _ (hA σ)

/-- Rows of `A * A` from packed rows of `A`. -/
def sqRow (L W : ℕ) (R : List ℕ) (r : ℕ) : ℕ :=
  sumB (fun k ↦ (r >>> (W * k) % 2 ^ W) * R.getD k 0) L 0

theorem Rep.sq {W : ℕ} {R : List ℕ} {A : Matrix (Cfg L) (Cfg L) ℕ} (h : Rep (2 ^ W) R A)
    (hl : R.length = 2 ^ L) {b : ℕ} (hA : RowLe A b) (hb : b < 2 ^ W) :
    Rep (2 ^ W) (R.map (sqRow L W R)) (A * A) := fun σ ↦ by
  have hlt : encode σ < R.length := hl ▸ encode_lt σ
  rw [getD_of_lt (by simpa using hlt), List.getElem_map,
    ← getD_of_lt hlt, h σ, sqRow, sumB_eq]
  simp only [zero_add]
  rw [← sum_encode (L := L) (fun k ↦ ((∑ τ, A σ τ * (2 ^ W) ^ encode τ) >>> (W * k) % 2 ^ W) *
    R.getD k 0)]
  simp only [digit_row (A σ) (fun τ ↦ (hA.entry σ τ).trans_lt hb), h _, Matrix.mul_apply,
    Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun _ _ ↦ Finset.sum_congr rfl fun _ _ ↦ by ring

/-- `Tr (A * A)` from packed rows of `A`. -/
def traceSq (L W : ℕ) (R : List ℕ) : ℕ :=
  sumB (fun i ↦ seq (R.getD i 0) fun r ↦
    sumB (fun k ↦ (r >>> (W * k) % 2 ^ W) * (R.getD k 0 >>> (W * i) % 2 ^ W)) L 0) L 0

theorem Rep.traceSq {W : ℕ} {R : List ℕ} {A : Matrix (Cfg L) (Cfg L) ℕ} (h : Rep (2 ^ W) R A)
    {b : ℕ} (hA : RowLe A b) (hb : b < 2 ^ W) : traceSq L W R = trace (A * A) := by
  simp only [OneSided.traceSq, seq_eq, sumB_eq, zero_add, trace, Matrix.diag, Matrix.mul_apply]
  rw [← sum_encode (L := L) (fun i ↦ ∑ k ∈ Finset.range (2 ^ L), _)]
  refine Finset.sum_congr rfl fun σ _ ↦ ?_
  rw [← sum_encode (L := L) (fun k ↦ (R.getD (encode σ) 0 >>> (W * k) % 2 ^ W) *
    (R.getD k 0 >>> (W * encode σ) % 2 ^ W))]
  refine Finset.sum_congr rfl fun ρ _ ↦ ?_
  rw [h σ, h ρ, digit_row (A σ) (fun τ ↦ (hA.entry σ τ).trans_lt hb),
    digit_row (A ρ) (fun τ ↦ (hA.entry ρ τ).trans_lt hb)]

/-- Every digit `d` of a packed row is replaced by `⌊d / 2^e⌋ + 1`. -/
def roundRow (L W e r : ℕ) : ℕ :=
  sumB (fun k ↦ (r >>> (W * k) % 2 ^ W / 2 ^ e + 1) * 2 ^ (W * k)) L 0

theorem Rep.round {W : ℕ} {R : List ℕ} {A : Matrix (Cfg L) (Cfg L) ℕ} (h : Rep (2 ^ W) R A)
    (hl : R.length = 2 ^ L) {b : ℕ} (hA : RowLe A b) (hb : b < 2 ^ W) (e : ℕ) :
    Rep (2 ^ W) (R.map (roundRow L W e)) (A.map (· / 2 ^ e + 1)) := fun σ ↦ by
  have hlt : encode σ < R.length := hl ▸ encode_lt σ
  rw [getD_of_lt (by simpa using hlt), List.getElem_map, ← getD_of_lt hlt, h σ, roundRow, sumB_eq]
  simp only [zero_add]
  rw [← sum_encode (L := L) (fun k ↦ ((∑ τ, A σ τ * (2 ^ W) ^ encode τ) >>> (W * k) % 2 ^ W / 2 ^ e
    + 1) * 2 ^ (W * k))]
  simp only [digit_row (A σ) (fun τ ↦ (hA.entry σ τ).trans_lt hb), Matrix.map_apply, pow_mul]

theorem RowLe.round {A : Matrix (Cfg L) (Cfg L) ℕ} {b : ℕ} (hA : RowLe A b) (e : ℕ) :
    RowLe (A.map (· / 2 ^ e + 1)) (b / 2 ^ e + 2 ^ L) := fun σ ↦ by
  simp only [Matrix.map_apply, Finset.sum_add_distrib]
  refine Nat.add_le_add ?_ (by simp)
  rw [Nat.le_div_iff_mul_le (by positivity), Finset.sum_mul]
  exact (Finset.sum_le_sum fun τ _ ↦ Nat.div_mul_le_self _ _).trans (hA σ)

/-- Powers of entrywise nonnegative matrices are monotone. -/
theorem pow_entry_le {A B : Matrix (Cfg L) (Cfg L) ℕ} {c : ℕ} (h : ∀ σ τ, A σ τ ≤ c * B σ τ)
    (m : ℕ) (σ τ : Cfg L) : (A ^ m) σ τ ≤ c ^ m * (B ^ m) σ τ := by
  induction m generalizing τ with
  | zero => simp
  | succ m ih =>
    rw [pow_succ, pow_succ, pow_succ, Matrix.mul_apply, Matrix.mul_apply, Finset.mul_sum]
    refine Finset.sum_le_sum fun ρ _ ↦ (Nat.mul_le_mul (ih ρ) (h ρ τ)).trans (le_of_eq (by ring))

/-- One squaring for each `e` in the list, each followed by `roundRow e`; then the bound
`Tr (· * ·) 2^E ≤ τ`, where `2^E` collects the scales. `b` bounds the row sums. -/
def powCheck (L W τ : ℕ) : List ℕ → ℕ → ℕ → List ℕ → Bool
  | [], E, b, R => decide (b < 2 ^ W) && decide (traceSq L W R * 2 ^ E ≤ τ)
  | e :: es, E, b, R => decide (b * b < 2 ^ W) && decide (b < 2 ^ W) &&
      mapSeq (sqRow L W R) R fun R₁ ↦ mapSeq (roundRow L W e) R₁ fun R₂ ↦
        seq (b * b / 2 ^ e + 2 ^ L) fun b' ↦ seq (E + e * 2 ^ (es.length + 1)) fun E' ↦
          powCheck L W τ es E' b' R₂

theorem trace_pow_le {W τ : ℕ} (es : List ℕ) {E b : ℕ} {R : List ℕ}
    {A : Matrix (Cfg L) (Cfg L) ℕ} (h : Rep (2 ^ W) R A) (hl : R.length = 2 ^ L) (hA : RowLe A b)
    (hc : powCheck L W τ es E b R = true) : trace (A ^ 2 ^ (es.length + 1)) * 2 ^ E ≤ τ := by
  induction es generalizing E b R A with
  | nil =>
    simp only [powCheck, Bool.and_eq_true, decide_eq_true_eq] at hc
    rw [List.length_nil, zero_add, pow_one, sq, ← h.traceSq hA hc.1]
    exact hc.2
  | cons e es ih =>
    simp only [powCheck, mapSeq_eq, seq_eq, Bool.and_eq_true, decide_eq_true_eq] at hc
    obtain ⟨⟨h1, h2⟩, h3⟩ := hc
    have hsq := h.sq hl hA h2
    have hsl : (R.map (sqRow L W R)).length = 2 ^ L := by simpa using hl
    have := ih (hsq.round hsl (hA.mul hA) h1 e) (by simpa using hl) ((hA.mul hA).round e) h3
    refine le_trans ?_ this
    rw [List.length_cons, pow_succ' 2 (es.length + 1), pow_mul A, sq A]
    generalize 2 ^ (es.length + 1) = m
    have hm : trace ((A * A) ^ m) ≤ (2 ^ e) ^ m * trace (((A * A).map (· / 2 ^ e + 1)) ^ m) := by
      rw [trace, trace, Finset.mul_sum]
      refine Finset.sum_le_sum fun σ _ ↦ pow_entry_le (fun σ τ ↦ ?_) _ σ σ
      rw [Matrix.map_apply]
      exact (Nat.lt_mul_div_succ _ (by positivity)).le
    calc _ ≤ (2 ^ e) ^ m * trace (((A * A).map (· / 2 ^ e + 1)) ^ m) * 2 ^ E :=
          Nat.mul_le_mul_right _ hm
      _ = _ := by rw [← pow_mul, pow_add]; ring

/-! ### The integer Ising matrix -/

/-- The diagonal of `P = L(q + h) - q H`, for `q` times the couplings `(1, g, h) = (q, G, B)/q`. -/
def pdiag (q B L s : ℕ) : ℕ :=
  (List.range L).foldl (fun a j ↦ a + ((if s.testBit j = s.testBit ((j + 1) % L) then 2 * q else 0)
    + if s.testBit j then 0 else 2 * B)) 0

/-- `P = L(q + B) - q H` as a matrix over `ℕ`. -/
def P (q G B L : ℕ) : Matrix (Cfg L) (Cfg L) ℕ := fun σ τ ↦
  (if τ = σ then pdiag q B L (encode σ) else 0) + G * ∑ j : Fin L, if τ = flipAt j σ then 1 else 0

theorem P_mul_apply (q G B : ℕ) (A : Matrix (Cfg L) (Cfg L) ℕ) (σ τ : Cfg L) :
    (P q G B L * A) σ τ = pdiag q B L (encode σ) * A σ τ + G * ∑ j, A (flipAt j σ) τ := by
  simp only [Matrix.mul_apply, P, add_mul, Finset.sum_add_distrib, ite_mul, zero_mul, mul_assoc,
    ← Finset.mul_sum, Finset.sum_mul, one_mul, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
  rw [Finset.sum_comm]
  simp

theorem pdiag_le (q B L s : ℕ) : pdiag q B L s ≤ L * (2 * q + 2 * B) := by
  rw [pdiag, foldl_add_eq_sum, zero_add]
  refine (Finset.sum_le_card_nsmul _ _ (2 * q + 2 * B) fun j _ ↦ ?_).trans (by simp)
  split_ifs <;> omega

theorem rowLe_P (q G B : ℕ) : RowLe (P q G B L) (L * (2 * q + 2 * B + G)) := fun σ ↦ by
  have h : ∑ τ, P q G B L σ τ = pdiag q B L (encode σ) + G * L := by
    simp only [P, Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ, ite_true,
      ← Finset.mul_sum]
    rw [Finset.sum_comm]
    simp
  rw [h]
  have := pdiag_le q B L (encode σ)
  nlinarith

/-- `c 1 + P A` on packed rows. -/
def hornerRow (q G B L W c : ℕ) (R : List ℕ) (i : ℕ) : ℕ :=
  c * 2 ^ (W * i) + (pdiag q B L i * R.getD i 0 +
    G * (List.range L).foldl (fun a j ↦ a + R.getD (i ^^^ (1 <<< j)) 0) 0)

theorem rep_horner {q G B W c : ℕ} {R : List ℕ} {A : Matrix (Cfg L) (Cfg L) ℕ}
    (h : Rep (2 ^ W) R A) :
    Rep (2 ^ W) ((List.range (2 ^ L)).map (hornerRow q G B L W c R)) (c • 1 + P q G B L * A) :=
  fun σ ↦ by
  rw [getD_of_lt (by simpa using encode_lt σ), List.getElem_map, List.getElem_range,
    hornerRow, foldl_add_eq_sum, zero_add,
    ← Fin.sum_univ_eq_sum_range (fun j ↦ R.getD (encode σ ^^^ (1 <<< j)) 0)]
  simp only [← encode_flipAt, h _, Matrix.add_apply, P_mul_apply, Matrix.smul_apply,
    Matrix.one_apply, smul_eq_mul, add_mul, Finset.sum_add_distrib, mul_ite, mul_one, mul_zero,
    ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true, pow_mul]
  congr 2
  · rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun _ _ ↦ by ring
  · rw [Finset.sum_comm]
    simp only [Finset.mul_sum, Finset.sum_mul]
    exact Finset.sum_congr rfl fun _ _ ↦ Finset.sum_congr rfl fun _ _ ↦ by ring

/-- The polynomial `∑ cᵢ xⁱ`, by Horner's rule. -/
def ev {S : Type*} [Semiring S] (x : S) : List ℕ → S
  | [] => 0
  | c :: cs => (c : S) + x * ev x cs

/-- Packed rows of `ev P cs`, then the power check. -/
def traceCheck (q G B L W τ : ℕ) (es cs : List ℕ) : Bool :=
  (cs.foldr (fun c (acc : (List ℕ → ℕ → Bool) → Bool) K ↦ acc fun R b ↦
      mapSeq (hornerRow q G B L W c R) (List.range (2 ^ L)) fun R' ↦
        seq (c + L * (2 * q + 2 * B + G) * b) fun b' ↦ K R' b')
    (fun K ↦ K ((List.range (2 ^ L)).map fun _ ↦ 0) 0)) fun R b ↦ powCheck L W τ es 0 b R

theorem traceCheck_spec {q G B W τ : ℕ} {es cs : List ℕ}
    (hc : traceCheck q G B L W τ es cs = true) :
    trace (ev (P q G B L) cs ^ 2 ^ (es.length + 1)) ≤ τ := by
  suffices H : ∀ (cs : List ℕ) (K : List ℕ → ℕ → Bool),
      (cs.foldr (fun c (acc : (List ℕ → ℕ → Bool) → Bool) K ↦ acc fun R b ↦
        mapSeq (hornerRow q G B L W c R) (List.range (2 ^ L)) fun R' ↦
          seq (c + L * (2 * q + 2 * B + G) * b) fun b' ↦ K R' b')
        (fun K ↦ K ((List.range (2 ^ L)).map fun _ ↦ 0) 0)) K = true →
      ∃ R b, Rep (2 ^ W) R (ev (P q G B L) cs) ∧ R.length = 2 ^ L ∧
        RowLe (ev (P q G B L) cs) b ∧ K R b = true by
    obtain ⟨R, b, h1, h2, h3, h4⟩ := H cs _ hc
    simpa using trace_pow_le es h1 h2 h3 h4
  intro cs
  induction cs with
  | nil =>
    intro K hK
    refine ⟨_, _, fun σ ↦ ?_, by simp, fun σ ↦ by simp [ev], hK⟩
    rw [getD_of_lt (by simpa using encode_lt σ)]
    simp [ev]
  | cons c cs ih =>
    intro K hK
    obtain ⟨R, b, h1, -, h3, h4⟩ := ih _ hK
    simp only [mapSeq_eq, seq_eq] at h4
    have e : ev (P q G B L) (c :: cs) = c • 1 + P q G B L * ev (P q G B L) cs := by
      simp [ev, nsmul_eq_mul]
    refine ⟨_, _, e ▸ rep_horner h1, by simp, ?_, h4⟩
    rw [e]
    intro σ
    have := (rowLe_P (L := L) q G B).mul h3 σ
    simp only [Matrix.add_apply, Finset.sum_add_distrib, Matrix.smul_apply, Matrix.one_apply,
      smul_eq_mul, mul_ite, mul_one, mul_zero, Finset.sum_ite_eq, Finset.mem_univ, ite_true]
    omega

/-! ### From the integer matrix to the Hamiltonian -/

theorem ev_map {S T : Type*} [Semiring S] [Semiring T] (φ : S →+* T) (x : S) (cs : List ℕ) :
    φ (ev x cs) = ev (φ x) cs := by
  induction cs with
  | nil => simp [ev]
  | cons c cs ih => simp [ev, ih]

theorem trace_cfc {n : Type*} [Fintype n] [DecidableEq n] {A : Matrix n n ℂ}
    (hA : A.IsHermitian) (f : ℝ → ℝ) :
    trace (hA.cfc f) = ((∑ i, f (hA.eigenvalues i) : ℝ) : ℂ) := by
  rw [hermFun_eq, Matrix.trace_mul_comm, ← Matrix.mul_assoc, eigU_star_mul, Matrix.one_mul,
    trace_diagonal]
  push_cast
  rfl

theorem ev_cfc {n : Type*} [Fintype n] [DecidableEq n] {A : Matrix n n ℂ}
    (hA : A.IsHermitian) (f : ℝ → ℝ) (cs : List ℕ) :
    ev (hA.cfc f) cs = hA.cfc (fun x ↦ ev (f x) cs) := by
  induction cs with
  | nil => simp [ev, hermFun_eq]
  | cons c cs ih =>
    have h1 : ((c : ℕ) : Matrix n n ℂ) = hA.cfc (fun _ ↦ (c : ℝ)) := by
      have := hermFun_smul hA (c : ℝ) (fun _ ↦ 1)
      rw [hermFun_one] at this
      simp only [mul_one] at this
      rw [← this]
      ext i j
      simp [Matrix.natCast_apply, Matrix.one_apply]
    simp only [ev, ih, h1, hermFun_mul, hermFun_add]

theorem cfc_pow {n : Type*} [Fintype n] [DecidableEq n] {A : Matrix n n ℂ}
    (hA : A.IsHermitian) (f : ℝ → ℝ) (m : ℕ) : hA.cfc f ^ m = hA.cfc (fun x ↦ f x ^ m) := by
  induction m with
  | zero => simp only [pow_zero, hermFun_one]
  | succ m ih => rw [pow_succ, ih, hermFun_mul]; simp only [pow_succ]

/-- The Ising ring with couplings `(1, G/q, B/q)`. -/
noncomputable abbrev M (q G B : ℕ) : RPRing (Fin 2) (Fin 1) :=
  IsingLongitudinal.model (G / q) (B / q)

theorem pdiag_encode {q : ℕ} (hq : 0 < q) (B : ℕ) (σ : Cfg L) :
    (pdiag q B L (encode σ) : ℝ) = L * (q + B) - q * diagE (B / q) σ := by
  have hq' : (q : ℝ) ≠ 0 := by positivity
  have hb (j : Fin L) : (encode σ).testBit j = decide (σ j = 1) := by
    rw [testBit_encode]; simp
  have hb' (j : Fin L) : (encode σ).testBit ((j + 1) % L) = decide (σ (finRotate L j) = 1) := by
    rw [← val_finRotate_eq_mod, hb]
  rw [pdiag, foldl_add_eq_sum, zero_add, ← Fin.sum_univ_eq_sum_range (fun j ↦
    (if (encode σ).testBit j = (encode σ).testBit ((j + 1) % L) then 2 * q else 0) +
      if (encode σ).testBit j then 0 else 2 * B)]
  have key (j : Fin L) : (((if (encode σ).testBit j = (encode σ).testBit ((j + 1) % L) then 2 * q
      else 0) + if (encode σ).testBit j then 0 else 2 * B : ℕ) : ℝ) =
      (q + B) + q * (zR (σ j) * zR (σ (finRotate L j))) + B * zR (σ j) := by
    rw [hb, hb']
    generalize σ j = a
    generalize σ (finRotate L j) = b
    fin_cases a <;> fin_cases b <;> simp [zR] <;> ring
  push_cast at key ⊢
  simp only [key, Finset.sum_add_distrib, ← Finset.mul_sum, diagE, Finset.sum_const,
    Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  field_simp
  ring

theorem P_cast {q : ℕ} (hq : 0 < q) (G B : ℕ) :
    (P q G B L).map (Nat.cast : ℕ → ℂ) = ((M q G B).hamiltonian_isHermitian L).cfc
      (fun x ↦ L * (q + B) - q * x) := by
  have hq' : (q : ℂ) ≠ 0 := by exact_mod_cast hq.ne'
  set hH := (M q G B).hamiltonian_isHermitian L
  have e1 := hermFun_smul hH (L * (q + B) : ℝ) (fun _ ↦ 1)
  have e2 := hermFun_smul hH (q : ℝ) id
  rw [hermFun_one] at e1
  rw [hermFun_id] at e2
  have e3 := hermFun_sub hH (fun _ ↦ (L * (q + B) : ℝ) * 1) (fun x ↦ (q : ℝ) * id x)
  rw [← e1, ← e2] at e3
  simp only [mul_one, id] at e3
  rw [← e3]
  ext σ τ
  have hc : (M q G B).hamiltonian L σ τ =
      ((M q G B).hamiltonian L *ᵥ Pi.single τ 1) σ := by simp
  rw [Matrix.sub_apply, Matrix.smul_apply, Matrix.smul_apply, hc,
    SeedKernel.Ising.hamiltonian_mulVec_apply]
  have hd := pdiag_encode hq B σ
  have hd' : (diagE (B / q : ℝ) σ : ℂ) = ((L * (q + B) - pdiag q B L (encode σ) : ℝ) : ℂ) / q := by
    rw [hd]; push_cast; field_simp; ring
  simp only [Matrix.map_apply, P, Matrix.one_apply, Pi.single_apply, hd', eq_comm (a := σ)]
  push_cast
  have hs : (∑ j : Fin L, if flipAt j σ = τ then (1 : ℂ) else 0) =
      ∑ j : Fin L, if τ = flipAt j σ then (1 : ℂ) else 0 :=
    Finset.sum_congr rfl fun j _ ↦ by simp only [eq_comm]
  rw [hs]
  by_cases h : τ = σ
  · simp [h]; field_simp; ring
  · simp [h]; field_simp

/-- Every level of the ring is at least `-L (1 + h + g)`. -/
theorem spectrum_ge {q : ℕ} (hq : 0 < q) (G B : ℕ) (i : Cfg L) :
    -(L * (1 + B / q + G / q) : ℝ) ≤ (M q G B).spectrum L i := by
  have h := eigCount_le_card_of_vanishing ((M q G B).hamiltonian_isHermitian L) ∅
    (t := -(L * (1 + B / q + G / q) : ℝ)) fun x _ ↦ by
      refine le_trans ?_ (SeedKernel.Ising.re_quadratic_ge (G / q) (B / q) (by positivity) x)
      rw [nsq_eq_sum, Finset.mul_sum]
      refine Finset.sum_le_sum fun σ _ ↦ mul_le_mul_of_nonneg_right ?_ (sq_nonneg _)
      have h1 := pdiag_encode hq B σ
      have h2 : (pdiag q B L (encode σ) : ℝ) ≤ L * (2 * q + 2 * B) := by
        exact_mod_cast pdiag_le q B L (encode σ)
      have hq' : (0 : ℝ) < q := by exact_mod_cast hq
      have h3 : (q : ℝ) * (-(L * (1 + B / q)) : ℝ) ≤ q * diagE (B / q) σ := by
        have : (q : ℝ) * (-(L * (1 + B / q)) : ℝ) = -(L * (q + B)) := by field_simp
        rw [this]; linarith
      have := le_of_mul_le_mul_left h3 hq'
      linarith
  by_contra hlt
  push Not at hlt
  have : 0 < eigCount ((M q G B).hamiltonian_isHermitian L) (-(L * (1 + B / q + G / q) : ℝ)) :=
    Finset.card_pos.2 ⟨i, Finset.mem_filter.2 ⟨Finset.mem_univ _, hlt⟩⟩
  simp at h
  omega

theorem trace_ev {q : ℕ} (hq : 0 < q) (G B : ℕ) (cs : List ℕ) (m : ℕ) :
    ((trace (ev (P q G B L) cs ^ m) : ℕ) : ℝ) =
      ∑ i, ev (L * (q + B) - q * (M q G B).spectrum L i : ℝ) cs ^ m := by
  set φ := (Nat.castRingHom ℂ).mapMatrix (m := Cfg L)
  have h1 : ((trace (ev (P q G B L) cs ^ m) : ℕ) : ℂ) = trace (φ (ev (P q G B L) cs ^ m)) := by
    simp [φ, trace]
  have h2 := P_cast (L := L) hq G B
  change φ (P q G B L) = _ at h2
  rw [map_pow, ev_map, h2, ev_cfc, cfc_pow, trace_cfc] at h1
  exact_mod_cast h1

/-! ### The upper bound on the small ring -/

/-- `e^{-v} ≤ 1 - v + v²/2 - v³/6 + v⁴/24` for `v ≥ 0`. -/
theorem exp_neg_le_taylor {v : ℝ} (hv : 0 ≤ v) :
    Real.exp (-v) ≤ 1 - v + v ^ 2 / 2 - v ^ 3 / 6 + v ^ 4 / 24 := by
  have h := Real.sum_le_exp_of_nonneg hv 5
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, Nat.factorial] at h
  norm_num at h
  have hp : 0 < 1 - v + v ^ 2 / 2 - v ^ 3 / 6 + v ^ 4 / 24 := by
    nlinarith [sq_nonneg (v ^ 2 - 2 * v), sq_nonneg (v - 1), sq_nonneg (v-2)]
  rw [Real.exp_neg, inv_le_comm₀ (Real.exp_pos _) hp]
  refine le_trans ?_ h
  rw [inv_le_iff_one_le_mul₀ hp]
  have h6 : 0 ≤ v ^ 6 := by positivity
  have h8 : 0 ≤ v ^ 8 := by positivity
  nlinarith

/-- **The upper bound.** `Z_L(β) ≤ e^{β L (1 + g + h)} T`. -/
theorem partition_le {q G B W k τ : ℕ} (hq : 0 < q) {es cs : List ℕ} (hk : es.length = k)
    {β a D T : ℝ} (hβ : 0 ≤ β)
    (ha : a * q * 2 ^ (k + 1) = β) (hD : 0 < D)
    (hcs : ∀ v : ℝ, ev (L * (2 * q + 2 * B + G) - v : ℝ) cs =
      D * (1 - a * v + (a * v) ^ 2 / 2 - (a * v) ^ 3 / 6 + (a * v) ^ 4 / 24))
    (hc : traceCheck q G B L W τ es cs = true) (hT : (τ : ℝ) ≤ T * D ^ 2 ^ (k + 1)) :
    (M q G B).partitionFunction L β ≤ Real.exp (β * (L * (1 + B / q + G / q))) * T := by
  subst hk
  have hq' : (0 : ℝ) < q := by exact_mod_cast hq
  have ha0 : 0 ≤ a := by
    by_contra h
    push Not at h
    have : a * q * 2 ^ (es.length + 1) < 0 := by
      have := mul_neg_of_neg_of_pos h hq'
      exact mul_neg_of_neg_of_pos this (by positivity)
    linarith
  have htr := trace_ev (L := L) hq G B cs (2 ^ (es.length + 1))
  have hle : ((trace (ev (P q G B L) cs ^ 2 ^ (es.length + 1)) : ℕ) : ℝ) ≤ τ := by
    exact_mod_cast traceCheck_spec hc
  rw [htr] at hle
  rw [RPRing.partitionFunction_eq_sum]
  have hterm (i : Cfg L) : Real.exp (-(β * (M q G B).spectrum L i)) * D ^ 2 ^ (es.length + 1) ≤
      Real.exp (β * (L * (1 + B / q + G / q))) *
        ev (L * (q + B) - q * (M q G B).spectrum L i : ℝ) cs ^ 2 ^ (es.length + 1) := by
    set E := (M q G B).spectrum L i
    set v : ℝ := q * (E + L * (1 + B / q + G / q)) with hv
    have hv0 : 0 ≤ v := mul_nonneg hq'.le (by linarith [spectrum_ge hq G B i])
    have e1 : (L * (q + B) - q * E : ℝ) = L * (2 * q + 2 * B + G) - v := by
      rw [hv]; field_simp; ring
    rw [e1, hcs v, mul_pow, mul_left_comm, mul_comm (D ^ _)]
    refine mul_le_mul_of_nonneg_right ?_ (by positivity)
    have e2 : Real.exp (-(β * E)) =
        Real.exp (β * (L * (1 + B / q + G / q))) * Real.exp (-(a * v)) ^ 2 ^ (es.length + 1) := by
      rw [← Real.exp_natCast_mul, ← Real.exp_add, ← ha, hv]
      congr 1; push_cast; ring
    rw [e2]
    gcongr
    exact exp_neg_le_taylor (by positivity)
  have hsum := Finset.sum_le_sum fun i (_ : i ∈ Finset.univ) ↦ hterm i
  rw [← Finset.sum_mul, ← Finset.mul_sum] at hsum
  have hDm : 0 < D ^ 2 ^ (es.length + 1) := by positivity
  refine le_of_mul_le_mul_right (hsum.trans ?_) hDm
  rw [mul_assoc]
  exact mul_le_mul_of_nonneg_left (hle.trans hT) (Real.exp_pos _).le

/-! ### The variational bound on the large ring -/

/-- Entry `s` of a vector of `w`-bit naturals, stored as rows of 16 blocks of `2^c` entries each.
No property of the storage is needed: any `V` defines a trial vector. -/
def vent (w c : ℕ) (V : List (List ℕ)) (s : ℕ) : ℕ :=
  ((V.getD (s >>> (c + 4)) []).getD (s >>> c % 16) 0) >>> (w * (s % 2 ^ c)) % 2 ^ w

/-- The Rayleigh check `κ₁ ‖v‖² < κ₂ ⟪v, P v⟫`, by halving. -/
def rayleighCheck (q G B L w c : ℕ) (V : List (List ℕ)) (κ₁ κ₂ : ℕ) : Bool :=
  decide (κ₁ * sumB (fun s ↦ seq (vent w c V s) fun x ↦ x * x) L 0 <
    κ₂ * sumB (fun s ↦ seq (vent w c V s) fun x ↦ x * (pdiag q B L s * x +
      G * (List.range L).foldl (fun a j ↦ a + vent w c V (s ^^^ (1 <<< j))) 0)) L 0)

theorem lt_partition {q G B w c κ₁ κ₂ : ℕ} {V : List (List ℕ)} (hq : 0 < q)
    (hκ : 0 < κ₂) {β : ℝ} (hβ : 0 < β)
    (hc : rayleighCheck q G B L w c V κ₁ κ₂ = true) :
    Real.exp (-(β * ((L * (q + B) - κ₁ / κ₂) / q))) < (M q G B).partitionFunction L β := by
  have hq' : (0 : ℝ) < q := by exact_mod_cast hq
  have hκ' : (0 : ℝ) < κ₂ := by exact_mod_cast hκ
  set x : Cfg L → ℂ := fun σ ↦ (vent w c V (encode σ) : ℂ)
  refine exp_lt_gibbsTrace_of_re_dotProduct_lt ((M q G B).hamiltonian_isHermitian L) x ?_ hβ
  simp only [rayleighCheck, seq_eq, sumB_eq, zero_add, decide_eq_true_eq, foldl_add_eq_sum] at hc
  rw [← sum_encode (L := L) (fun s ↦ vent w c V s * vent w c V s),
    ← sum_encode (L := L) (fun s ↦ vent w c V s * (pdiag q B L s * vent w c V s +
      G * ∑ j ∈ Finset.range L, vent w c V (s ^^^ (1 <<< j))))] at hc
  simp only [← Fin.sum_univ_eq_sum_range (fun j ↦ vent w c V (_ ^^^ (1 <<< j))),
    ← encode_flipAt] at hc
  have hc' : (κ₁ : ℝ) * ∑ σ : Cfg L, (vent w c V (encode σ) : ℝ) * vent w c V (encode σ) <
      κ₂ * ∑ σ : Cfg L, (vent w c V (encode σ) : ℝ) *
        (pdiag q B L (encode σ) * vent w c V (encode σ) +
        G * ∑ j, (vent w c V (encode (flipAt j σ)) : ℝ)) := by exact_mod_cast hc
  have hn : (star x ⬝ᵥ x).re =
      ∑ σ : Cfg L, (vent w c V (encode σ) : ℝ) * vent w c V (encode σ) := by
    simp [x, dotProduct, Complex.re_sum]
  have hE : (star x ⬝ᵥ ((M q G B).hamiltonian L *ᵥ x)).re * q =
      L * (q + B) * (∑ σ : Cfg L, (vent w c V (encode σ) : ℝ) * vent w c V (encode σ)) -
      ∑ σ : Cfg L, (vent w c V (encode σ) : ℝ) * (pdiag q B L (encode σ) * vent w c V (encode σ) +
        G * ∑ j, (vent w c V (encode (flipAt j σ)) : ℝ)) := by
    rw [dotProduct, Complex.re_sum, Finset.sum_mul, Finset.mul_sum, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun σ _ ↦ ?_
    have : ((M q G B).hamiltonian L *ᵥ x) σ = ((diagE (B / q) σ * vent w c V (encode σ) -
        G / q * ∑ j, (vent w c V (encode (flipAt j σ)) : ℝ) : ℝ) : ℂ) := by
      rw [SeedKernel.Ising.hamiltonian_mulVec_apply]; simp only [x]; push_cast; rfl
    rw [this, pdiag_encode hq B σ]
    simp only [x, Pi.star_apply, star_natCast]
    rw [← Complex.ofReal_natCast, ← Complex.ofReal_mul, Complex.ofReal_re]
    field_simp
    ring
  rw [hn]
  refine lt_of_mul_lt_mul_right ?_ hq'.le
  rw [hE]
  set N := ∑ σ : Cfg L, (vent w c V (encode σ) : ℝ) * vent w c V (encode σ)
  set Q := ∑ σ : Cfg L, (vent w c V (encode σ) : ℝ) *
    (pdiag q B L (encode σ) * vent w c V (encode σ) +
        G * ∑ j, (vent w c V (encode (flipAt j σ)) : ℝ))
  have : (L * (q + B) - κ₁ / κ₂) / q * N * q = L * (q + B) * N - κ₁ * N / κ₂ := by
    field_simp
  rw [this]
  have h3 : κ₁ * N / κ₂ < Q := by rw [div_lt_iff₀ hκ']; linarith
  linarith

/-! ### The seeds and the gap -/

/-- **One-sided seeds.** An upper bound on `Z_n(β)` and one variational energy of the ring of
`2n` cells give both seed purities, with `1 - t = (1 - s)²`. -/
theorem purities_of_oneSided {d ι : Type} [Fintype d] [DecidableEq d] [Nonempty d] [Fintype ι]
    (R : RPRing d ι) {n : ℕ} (hn : 2 ≤ n) (he : Even n) {β U E s : ℝ} (hβ : 0 < β) (hs : s ≤ 1)
    (hU : R.partitionFunction n β ≤ U) (h₁ : Real.exp (-(β * E)) ≤ R.partitionFunction (2 * n) β)
    (h₂ : Real.exp (-(2 * β * E)) ≤ R.partitionFunction (2 * n) (2 * β))
    (h : (1 - s) * U ^ 2 ≤ Real.exp (-(β * E))) :
    1 - s ≤ R.spatialPurity n β ∧ (1 - s) ^ 2 ≤ R.thermalPurity (2 * n) β := by
  have hZ := R.partitionFunction_pos n β
  have hZ2 := R.partitionFunction_pos (2 * n) β
  have hs' : 0 ≤ 1 - s := by linarith
  have hle : (1 - s) * R.partitionFunction n β ^ 2 ≤ Real.exp (-(β * E)) :=
    (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hZ.le hU 2) hs').trans h
  have hmom : R.partitionFunction (2 * n) β ≤ R.partitionFunction n β ^ 2 := by
    have := spatialPurity_le_one (ι := fun L ↦ Fin L → d) R.spectrum
      R.hasSpatialMomentBounds hn he hβ
    rw [CertifiedGaps.spatialPurity, div_le_one (pow_pos
      (CertifiedGaps.partitionFunction_pos (ι := fun L ↦ Fin L → d) R.spectrum _ _) 2)] at this
    simpa only [CertifiedGaps.partitionFunction, RPRing.partitionFunction_eq_sum] using this
  constructor
  · rw [RPRing.spatialPurity, le_div_iff₀ (by positivity)]
    exact hle.trans h₁
  · rw [RPRing.thermalPurity, le_div_iff₀ (by positivity)]
    calc (1 - s) ^ 2 * R.partitionFunction (2 * n) β ^ 2
        ≤ (1 - s) ^ 2 * (R.partitionFunction n β ^ 2) ^ 2 := by gcongr
      _ = ((1 - s) * R.partitionFunction n β ^ 2) ^ 2 := by ring
      _ ≤ Real.exp (-(β * E)) ^ 2 := by gcongr
      _ = Real.exp (-(2 * β * E)) := by rw [← Real.exp_natCast_mul]; congr 1; push_cast; ring
      _ ≤ _ := h₂

/-- A rational lower bound on `e^{-z}`: the Taylor polynomial at `-z/K` to the power `K`. -/
def expLow (K : ℕ) (z : ℚ) : ℚ :=
  let u := z / K
  (1 - u + u ^ 2 / 2 - u ^ 3 / 6 + u ^ 4 / 24 - u ^ 5 / 120 - u ^ 6 / 600) ^ K

theorem expLow_le {K : ℕ} (hK : 0 < K) {z : ℚ} (h0 : 0 ≤ z) (h1 : z ≤ K) :
    (expLow K z : ℝ) ≤ Real.exp (-z) := by
  have hK' : (0 : ℝ) < K := by exact_mod_cast hK
  set u : ℝ := z / K with hu
  have hu0 : 0 ≤ u := div_nonneg (by exact_mod_cast h0) hK'.le
  have hu1 : u ≤ 1 := (div_le_one hK').2 (by exact_mod_cast h1)
  have h := Real.exp_bound (x := -u) (n := 6) (by rw [abs_neg, abs_of_nonneg hu0]; exact hu1)
    (by norm_num)
  rw [abs_neg, abs_of_nonneg hu0] at h
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, Nat.factorial] at h
  norm_num at h
  have h' := (abs_le.1 h).1
  have h6 : 0 ≤ u ^ 6 := by positivity
  have hpos : 0 ≤ 1 - u + u ^ 2 / 2 - u ^ 3 / 6 + u ^ 4 / 24 - u ^ 5 / 120 - u ^ 6 / 600 := by
    have h2 : u ^ 3 ≤ u ^ 2 := pow_le_pow_of_le_one hu0 hu1 (by norm_num)
    have h5 : u ^ 5 ≤ u ^ 4 := pow_le_pow_of_le_one hu0 hu1 (by norm_num)
    have h7 : u ^ 6 ≤ u ^ 4 := pow_le_pow_of_le_one hu0 hu1 (by norm_num)
    have h8 : 0 ≤ u ^ 4 := by positivity
    have h9 : 0 ≤ u ^ 2 := by positivity
    linarith
  have hle : 1 - u + u ^ 2 / 2 - u ^ 3 / 6 + u ^ 4 / 24 - u ^ 5 / 120 - u ^ 6 / 600 ≤
      Real.exp (-u) := by nlinarith
  have e : Real.exp (-z) = Real.exp (-u) ^ K := by
    rw [← Real.exp_natCast_mul]; congr 1; rw [hu]; field_simp
  rw [e, expLow]
  push_cast
  exact pow_le_pow_left₀ hpos hle K

/-- The coefficients in `p` of `D T₄(-a (p₀ - p))`, with `T₄` the Taylor polynomial of `exp`. -/
def coeffs (D a p₀ : ℚ) : List ℚ :=
  let y := a * p₀
  [D * (1 - y + y ^ 2 / 2 - y ^ 3 / 6 + y ^ 4 / 24), D * a * (1 - y + y ^ 2 / 2 - y ^ 3 / 6),
    D * a ^ 2 / 2 * (1 - y + y ^ 2 / 2), D * a ^ 3 / 6 * (1 - y), D * a ^ 4 / 24]

/-- **A gap from finite checks.** The two kernel computations are `traceCheck` on the ring of `n`
sites and `rayleighCheck` on the ring of `2n` sites; the rest is rational arithmetic. -/
theorem gap_of_checks (q G B n W k τ w l : ℕ) (V : List (List ℕ))
    (κ₁ κ₂ K D c₀ c₁ c₂ c₃ c₄ : ℕ) (es : List ℕ) (β a T s : ℚ)
    (c : ChainCertificate) (hq : 0 < q) (hn : 2 ≤ n) (he : Even n) (hκ : 0 < κ₂) (hD : 0 < D)
    (hK : 0 < K) (hβ : 0 < β) (hs1 : s ≤ 1) (ha : a * q * 2 ^ (k + 1) = β)
    (hcs : [(c₀ : ℚ), c₁, c₂, c₃, c₄] = coeffs D a (n * (2 * q + 2 * B + G)))
    (hk : es.length = k) (htr : traceCheck q G B n W τ es [c₀, c₁, c₂, c₃, c₄] = true)
    (hT : (τ : ℚ) ≤ T * D ^ 2 ^ (k + 1))
    (hray : rayleighCheck q G B (2 * n) w l V κ₁ κ₂ = true)
    (hz0 : 0 ≤ β * ((2 * n * (2 * q + 2 * B + G) - κ₁ / κ₂) / q))
    (hz1 : β * ((2 * n * (2 * q + 2 * B + G) - κ₁ / κ₂) / q) ≤ K)
    (hz : (1 - s) * T ^ 2 ≤ expLow K (β * ((2 * n * (2 * q + 2 * B + G) - κ₁ / κ₂) / q)))
    (hc : c.Valid) (hs : s ≤ c.sAt 0) (ht : 1 - (1 - s) ^ 2 ≤ c.tAt 0) {L : ℕ} (hL : n ≤ L)
    (hLe : Even L) : GapGT ((M q G B).spectrum L) (Real.log (c.r : ℝ) / β) := by
  have hq' : (0 : ℝ) < q := by exact_mod_cast hq
  have hβ' : (0 : ℝ) < β := by exact_mod_cast hβ
  simp only [coeffs, List.cons.injEq, and_true] at hcs
  obtain ⟨e0, e1, e2, e3, e4⟩ := hcs
  have hU := partition_le (L := n) (T := T) (a := a) (D := D) (β := β) hq hk hβ'.le
    (by exact_mod_cast ha) (by exact_mod_cast hD) (cs := [c₀, c₁, c₂, c₃, c₄]) (fun v ↦ by
      have e0' := congrArg (Rat.cast : ℚ → ℝ) e0
      have e1' := congrArg (Rat.cast : ℚ → ℝ) e1
      have e2' := congrArg (Rat.cast : ℚ → ℝ) e2
      have e3' := congrArg (Rat.cast : ℚ → ℝ) e3
      have e4' := congrArg (Rat.cast : ℚ → ℝ) e4
      push_cast at e0' e1' e2' e3' e4'
      simp only [ev, e0', e1', e2', e3', e4']
      ring) htr (by exact_mod_cast hT)
  set E : ℝ := ((2 * n : ℕ) * (q + B) - κ₁ / κ₂) / q with hE
  have h₁ := lt_partition (L := 2 * n) hq hκ hβ' hray
  have h₂ := lt_partition (L := 2 * n) hq hκ (β := 2 * β) (by positivity) hray
  have hexp : ((1 - s : ℚ) : ℝ) * T ^ 2 ≤
      Real.exp (-(β * ((2 * n * (2 * q + 2 * B + G) - κ₁ / κ₂) / q))) := by
    have := (Rat.cast_le (K := ℝ)).2 hz
    have h3 := expLow_le hK hz0 hz1
    push_cast at this h3 ⊢
    exact this.trans h3
  obtain ⟨hps, hpt⟩ := purities_of_oneSided (M q G B) hn he (E := E) (s := s) hβ'
    (by exact_mod_cast hs1) hU h₁.le h₂.le (by
      push_cast at hexp
      calc (1 - (s : ℝ)) * (Real.exp (β * (n * (1 + B / q + G / q))) * T) ^ 2
          = Real.exp (β * (n * (1 + B / q + G / q))) ^ 2 * ((1 - s) * T ^ 2) := by ring
        _ ≤ Real.exp (β * (n * (1 + B / q + G / q))) ^ 2 *
              Real.exp (-(β * ((2 * n * (2 * q + 2 * B + G) - κ₁ / κ₂) / q))) := by gcongr
        _ = Real.exp (-(β * E)) := by
          rw [← Real.exp_natCast_mul, ← Real.exp_add, hE]
          congr 1; push_cast; field_simp; ring)
  have hs' : (s : ℝ) ≤ c.sAt 0 := by exact_mod_cast hs
  have ht' : 1 - (1 - (s : ℝ)) ^ 2 ≤ c.tAt 0 := by exact_mod_cast ht
  exact (M q G B).gapGT_of_chainCertificate hn he hβ' hc ⟨rfl, rfl, rfl⟩ (by linarith)
    (by linarith) hL hLe

end OneSided
