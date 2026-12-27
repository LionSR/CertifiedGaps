# Unconditional Lean 4 gap proof for the dimerized spin-1 Heisenberg chain (`spin1_dimerized_unconditional`)

This memo analyzes routes to a fully unconditional Lean 4 spectral gap theorem
(`Record.Unconditional`, checked inside the Lean 4 kernel with `decide +kernel`, zero `sorry`, zero
custom axioms, and zero edits under `code/lean/`) for the dimerized spin-1 Heisenberg chain
(`CertifiedGaps.SpinOneDimerized.model`, Table I of the paper) at $\delta = 9/10$.

## Candidate routes

1. **Full low-energy spectral certification on both rings ($n_0 = 2, 2n_0 = 4$ cells; 81 and 6,561 states).**
   - *Idea:* Mirror `SeedKernel.Ising` by enclosing every low-lying eigenvalue of the 4-spin (81 states)
     and 8-spin (6,561 states) rings, checking Gram matrices and a local PSD counting anchor in the Lean
     kernel.
   - *Scaling:* As priced in `code/models/lean_seeds/METHOD.md` (Sec. 5), certifying the $S^z = 0$
     block (dimension 1,107) plus counting anchor and Gram checks takes substantial formalization and
     minutes-to-hours of kernel time.
   - *Verdict:* Unnecessarily heavy when reflection positivity eliminates the upper bound on the large ring.

2. **Two-sided Collatz–Wielandt stoquastic Loewner cutoff on both rings.**
   - *Idea:* After conjugating into the rotated $S^z$ basis (where all off-diagonal entries are
     nonpositive integers), bound the excited spectrum of both rings from below by a diagonal Loewner
     cutoff $H|_{B^c} \ge \mathrm{diag}((H|_{B^c} w)/w)$.
   - *Scaling:* On the 4-spin ring (81 states), a positive weight vector $w$ has only 80 entries, but on
     the 8-spin ring (6,561 states) the ground state lives in $S^z = 0$ (1,107 states) and the strong
     inter-cell dimerization mixes $O(10^2)$ states strongly, so a single-state Loewner cutoff on the
     6,561-state ring either loses sharpness or requires a large block $B$.
   - *Verdict:* Inferior to the one-sided reflection-positivity route at $81 \to 6{,}561$ states.

3. **One-sided reflection-positivity reduction in the rotated $S^z$ basis (CHOSEN).**
   - *Idea:* Combine two exact observations:
     1. **Exact integer stoquastic frame for spin-1 dimerized rings:** On every two-spin cell
        `Fin 3 × Fin 3`, apply the sitewise unitary $V = U_0 \otimes U_1$ where $U_0 = \mathrm{szBasis}$
        (Cartesian to $S^z$ basis, `CertifiedGaps.SpinOne.szBasis`) and
        $U_1 = \mathrm{diag}(\mathrm{rotY}) \cdot \mathrm{szBasis}$ ($\pi$-rotation about $y$ followed
        by Cartesian to $S^z$). Because $R_y S^x R_y = -S^x$, $R_y S^y R_y = +S^y$, $R_y S^z R_y = -S^z$,
        EVERY bond (both the intra-cell weak bond $1 - \delta$ and the inter-cell strong bond $1 + \delta$)
        conjugates to the exact same integer matrix
        ```math
        \mathrm{stoqExchangeZ} = -S^z \otimes S^z - \frac{1}{2}(S^+ \otimes S^+ + S^- \otimes S^-) \in \{-1, 0, +1\}^{9 \times 9},
        ```
        whose off-diagonal entries are all in $\{-1, 0\}$ (no $\sqrt{2}$ factors, since
        $\sqrt{2} \cdot \sqrt{2} = 2$). Multiplying by $q = 10$ at $\delta = 9/10$ ($w_0 = 1$, $w_1 = 19$)
        and shifting by $S_L = 20 L$ gives a **strictly nonnegative integer matrix**
        $P_L = 20 L I - 10 H_{\mathrm{stoq}}(L) \in \mathbb{N}^{3^{2L} \times 3^{2L}}$ with exact row-sum
        bound $p_0(L) = 60 L$ (matching the exact singlet lower bound $E \ge -4 L$).
     2. **One-sided purity reduction (`purities_of_oneSided`):** Since reflection positivity gives
        $Z_4(\beta) \le Z_2(\beta)^2$, an upper bound $Z_2(\beta) \le U$ on the **81-state** ring
        (via repeated packed-row squaring of the degree-4 Taylor polynomial $T_4$ in $P_2$, with $k = 6$
        squarings and upward bit-shift rounding) together with **one integer Rayleigh quotient** on the
        **6,561-state** ring (supported on at most $1{,}001$ nonzero entries in the staggered $S^z = 0$
        sector, skipping zero entries during kernel evaluation) rigorously bounds both seed purities:
        ```math
        P_{\mathrm{s}}(2, \beta) \ge \frac{e^{-\beta E}}{U^2}, \qquad
        P_\tau(4, \beta) \ge \left(\frac{e^{-\beta E}}{U^2}\right)^2.
        ```
   - *Scaling:* At $\delta = 9/10$, $\beta_0 = 29/8$, $k = 6$ squarings of $81 \times 81$ packed rows
     ($W \approx 117$ bits per lane) and one 1,001-nonzero-entry Rayleigh quotient run in a few seconds
     and $< 0.3\text{ GB}$ RAM in an import-free Lean 4 data module (`decide +kernel`).
   - *Expected yield:* First unconditional Lean 4 theorem (`Record.Unconditional`, `tier: lean-unconditional`)
     for a spin-1 quantum chain: $\Delta_L > 0.2071$ for every even $L \ge 2$ cells ($N \ge 4$ spins).

## Outcome

*(To be updated after Lean build, `leaderboard_audit`, `leanchecker`, and Julia checker verification.)*
