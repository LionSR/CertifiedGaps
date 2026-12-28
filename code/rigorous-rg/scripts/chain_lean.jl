# Generate the Lean certificate chain for a trial-state family from its decimal moment bounds.
#
# Input: a moments file written by `umps_moments_arb.jl` (decimal strings e_lo, e_hi, V per length,
# rigorous enclosures of the energy and an upper bound on the energy variance), the certified
# lower bound a16 on the ring of 16 sites (`cw_certify_spin1.jl`) and the gap Δ = 3/20 for even
# N ≥ 56 (Lean: `gapGT_three_twentieths`).
# For every length the script iterates  ℓ ↦ e_lo - V/(Δ - t),  t = e_hi - ℓ,  in exact
# rational arithmetic with outward decimal rounding, starting from the bound (N/p)·ℓ_p of a shorter
# length p, and prints a Lean file in which every constant comes from this computation. Lean
# rechecks each inequality with `norm_num`, so the script is not part of the trusted base.
#
# Usage: julia --project=code/julia code/rigorous-rg/scripts/chain_lean.jl MOMENTS.json NAME
#   NAME is the Lean namespace and file suffix (for example D100); the file is written to
#   code/lean/CertifiedGroundStates/SpinOneTrial<NAME>.lean.
using JSON3, SHA

const Q = Rational{BigInt}
const DIG = 10                       # decimals of every derived constant

"Exact rational value of a decimal string."
function parse_dec(s::AbstractString)
    neg = startswith(s, "-")
    body = lstrip(s, ['-', '+'])
    ip, fp = occursin('.', body) ? split(body, '.') : (body, "")
    v = parse(BigInt, ip * fp) // big(10)^length(fp)
    return neg ? -v : v
end

"Decimal string of an exact rational with a finite decimal expansion."
function dec_string(x::Q, digits::Int=DIG)
    n = numerator(x * big(10)^digits)
    @assert denominator(x * big(10)^digits) == 1
    s = lpad(string(abs(n)), digits + 1, '0')
    return (n < 0 ? "-" : "") * s[1:end-digits] * "." * s[end-digits+1:end]
end

up(x::Q) = cld(numerator(x) * big(10)^DIG, denominator(x)) // big(10)^DIG
down(x::Q) = fld(numerator(x) * big(10)^DIG, denominator(x)) // big(10)^DIG
lean(x::Q) = x < 0 ? "(" * dec_string(x) * ")" : dec_string(x)

"Smallest decimal s ≥ 0 with s² ≥ w."
function sqrt_up(w::Q)
    s = up(Q(BigFloat(w)^(1 // 2)))
    while s^2 < w
        s += 1 // big(10)^DIG
    end
    s
end

"Append the string-order theorems: enclosures in the state (`string_order_arb.jl`) widened by
2s + 2w, s² ≥ w, hold in the true ground state (`Certified.string_order`)."
function string_section(io, spath, weights)
    data = JSON3.read(read(spath, String))
    Ns = sort(parse.(Int, String.(collect(keys(data.lengths)))))
    println(io, "\n/-! ### String order and spin correlation at distance `L / 2`\n")
    println(io, "Enclosures in the trial state from `code/rigorous-rg/results/$(basename(spath))`,")
    println(io, "SHA-256 `$(bytes2hex(sha256(read(spath))))`. -/\n")
    println(io, "/-- The inputs in the `S^z` basis: the chain inputs for the vectors " *
                "`szFrame L *ᵥ φ L`, and\nenclosures of the string order parameter and of the " *
                "spin correlation of `φ L` between sites\n`0` and `L / 2`. -/")
    println(io, "structure SzInputs (φ : ∀ L : ℕ, (Fin L → Fin 3) → ℂ) : Prop where")
    println(io, "  chain : Inputs fun L ↦ szFrame L *ᵥ φ L")
    for N in Ns
        r = data.lengths[Symbol(N)]
        @assert Int(r.r) == N ÷ 2
        for (nm, op) in (("string", "stringOp"), ("zz", "zzOp"))
            lo, hi = getproperty(r, Symbol(nm * "_lo")), getproperty(r, Symbol(nm * "_hi"))
            @assert parse_dec(lo) <= parse_dec(hi)
            println(io, "  $(nm)_lo$N : ($lo : ℝ) * nsq (φ $N) ≤")
            println(io, "    qform ($op (L := $N) ⟨0, by norm_num⟩ ⟨$(N ÷ 2), by norm_num⟩) (φ $N)")
            println(io, "  $(nm)_hi$N : qform ($op (L := $N) ⟨0, by norm_num⟩ " *
                        "⟨$(N ÷ 2), by norm_num⟩) (φ $N) ≤")
            println(io, "    ($hi : ℝ) * nsq (φ $N)")
        end
    end
    println(io, "\nvariable {φ : ∀ L : ℕ, (Fin L → Fin 3) → ℂ}")
    for N in Ns
        r = data.lengths[Symbol(N)]
        w = weights[N]
        s = sqrt_up(w)
        δ = 2s + 2w
        slo, shi = down(parse_dec(r.string_lo) - δ), up(parse_dec(r.string_hi) + δ)
        zlo, zhi = down(parse_dec(r.zz_lo) - δ), up(parse_dec(r.zz_hi) + δ)
        println(io, "\n/-- **$N sites.** In a lowest eigenvector of the ring of $N sites the " *
                    "string order parameter\nbetween sites `0` and `$(N ÷ 2)` lies in " *
                    "`[$(dec_string(slo)), $(dec_string(shi))]` and the spin\ncorrelation in " *
                    "`[$(dec_string(zlo)), $(dec_string(zhi))]`. -/")
        println(io, "theorem SzInputs.string_order_$N (h : SzInputs φ) :")
        println(io, "    ∃ m₀, (∀ m, spectrum $N m₀ ≤ spectrum $N m) ∧")
        ops = "(L := $N) ⟨0, by norm_num⟩ ⟨$(N ÷ 2), by norm_num⟩"
        println(io, "      ($(dec_string(slo)) : ℝ) ≤\n        qform (stringOp $ops) (groundZ $N m₀) ∧")
        println(io, "      qform (stringOp $ops) (groundZ $N m₀) ≤\n        $(dec_string(shi)) ∧")
        println(io, "      ($(dec_string(zlo)) : ℝ) ≤\n        qform (zzOp $ops) (groundZ $N m₀) ∧")
        println(io, "      qform (zzOp $ops) (groundZ $N m₀) ≤\n        $(dec_string(zhi)) := by")
        println(io, "  obtain ⟨m₀, hmin, h1, h2, h3, h4⟩ := h.chain.certified_$N.string_order")
        println(io, "    h.chain.trial$N.pos (s := $(dec_string(s))) (by norm_num) (by norm_num)")
        println(io, "    h.string_lo$N h.string_hi$N h.zz_lo$N h.zz_hi$N")
        println(io, "  exact ⟨m₀, hmin, by linarith, by linarith, by linarith, by linarith⟩")
        println("string order at N = $N: [", dec_string(slo), ", ", dec_string(shi),
            "], zz: [", dec_string(zlo), ", ", dec_string(zhi), "]")
    end
end

function main(path, name, spath=nothing)
    data = JSON3.read(read(path, String))
    Δ = Q(3, 20)
    a16s = "-22.446808"
    lower = Dict{Int,Q}(16 => parse_dec(a16s))
    weights = Dict{Int,Q}()
    Ns = sort(parse.(Int, String.(collect(keys(data.lengths)))))
    @assert first(Ns) >= 56 && all(iseven, Ns)
    io = IOBuffer()
    println(io, """/-
Copyright (c) 2026 CertifiedGaps contributors. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import CertifiedGroundStates.SpinOneString

/-!
# Ground-state certificates for the spin-1 Heisenberg ring: trial family `$name`

Generated by `code/rigorous-rg/scripts/chain_lean.jl` from
`code/rigorous-rg/results/$(basename(path))`, SHA-256
`$(bytes2hex(sha256(read(path))))`.
Do not edit by hand.

The hypotheses (`Inputs`) are certified by computer outside Lean: the purity seed at 56 sites,
the Collatz–Wielandt bound on the ring of 16 sites, and decimal bounds on the energy and the
energy variance of one vector per length (rigorous ball arithmetic,
`scripts/umps_moments_arb.jl`). Lean proves the rest: at each length a two-sided bound on the
ground energy and a bound on the weight of the vector outside the ground state.
-/

namespace CertifiedGroundStates.SpinOneHeisenberg.$name

open Matrix CertifiedGaps CertifiedGaps.Spectral CertifiedGaps.SpinOneHeisenberg Leaderboard

/-- The finite inputs: the seed, the ring of 16 sites, and the trial bounds at each length. -/
structure Inputs (ψ : ∀ L : ℕ, (Fin L → Fin 3) → ℂ) : Prop where
  seed : Seed56
  ring16 : ∀ m, ($a16s : ℝ) ≤ spectrum 16 m""")
    rows = Dict{Int,Any}()
    for N in Ns
        r = data.lengths[Symbol(N)]
        e_lo, e_hi, V = parse_dec(r.e_lo), parse_dec(r.e_hi), parse_dec(r.V)
        @assert e_lo <= e_hi && V >= 0
        rows[N] = (e_lo, e_hi, V, String(r.e_lo), String(r.e_hi), String(r.V))
        println(io, "  trial$N : TrialBounds $N (ψ $N) ($(r.e_lo)) ($(r.e_hi)) $(r.V)")
    end
    println(io, "\nvariable {ψ : ∀ L : ℕ, (Fin L → Fin 3) → ℂ}")
    summary = String[]
    for N in Ns
        e_lo, e_hi, V, = rows[N]
        p = argmax(q -> Q(N, q) * lower[q], [q for q in keys(lower) if q < N])
        ℓ = Q(N, p) * lower[p]
        steps = Tuple{Int,Q,Q}[]                      # (source length, t, new lower bound)
        src = p
        for _ in 1:8
            t = up(e_hi - ℓ)
            t < Δ || error("N = $N: branch not selected (t = $(Float64(t)) ≥ Δ)")
            ℓnew = down(e_lo - V / (Δ - t))
            ℓnew > ℓ || break
            push!(steps, (src, t, ℓnew))
            ℓ, src = ℓnew, N
        end
        tf = up(e_hi - ℓ)
        w = up(V / (Δ * (Δ - tf)))
        lower[N] = ℓ
        weights[N] = w
        println(io, "\n/-- Every eigenvalue of the ring of $N sites is at least " *
                    "`$(dec_string(ℓ))`. -/")
        println(io, "theorem Inputs.lower_$N (h : Inputs ψ) (m : Fin $N → Fin 3) :")
        println(io, "    ($(dec_string(ℓ)) : ℝ) ≤ spectrum $N m := by")
        for (k, (q, t, ℓk)) in enumerate(steps)
            ha = k > 1 ? "h$(k-1)" : (q == 16 ? "h.ring16" : "h.lower_$q")
            println(io, "  have h$k : ∀ m, ($(dec_string(ℓk)) : ℝ) ≤ spectrum $N m :=")
            println(io, "    lower_step (t := $(dec_string(t))) h.seed (by norm_num) (by decide) " *
                        "(by norm_num)")
            println(io, "      (by norm_num) (by decide) $ha h.trial$N (by norm_num) " *
                        "(by norm_num) (by norm_num)")
        end
        if isempty(steps)
            # The variance bound does not beat monotonicity from length p: keep the latter.
            println(io, "  have := mul_le_spectrum (by norm_num) (by norm_num : $p ≤ $N) " *
                        "(by decide) (by decide)")
            println(io, "    h.lower_$p m")
            println(io, "  norm_num at this ⊢; linarith")
        else
            println(io, "  exact h$(length(steps)) m")
        end
        println(io, "\n/-- **$N sites.** `$(dec_string(ℓ)) ≤ E₀($N) ≤ " *
                    "$(dec_string(e_hi))`; " *
                    "the weight of `ψ $N`\noutside the ground state is at most " *
                    "`$(dec_string(w))`. -/")
        println(io, "theorem Inputs.certified_$N (h : Inputs ψ) :")
        println(io, "    Certified $N (ψ $N) $(lean(ℓ)) $(lean(e_hi)) $(dec_string(w)) :=")
        bs = lean(down(e_lo - V / (Δ - tf)))
        println(io, "  (certified_step (t := $(dec_string(tf))) (b := $bs) " *
                    "h.seed")
        println(io, "    (by norm_num) (by decide) (by norm_num) (by norm_num) (by decide) " *
                    "h.lower_$N h.trial$N")
        println(io, "    (by norm_num) (by norm_num) (by norm_num) (by norm_num)).of_lower " *
                    "h.lower_$N")
        push!(summary, "$N | $(dec_string(ℓ)) | $(dec_string(e_hi)) | " *
                       "$(Float64(e_hi - ℓ)) | $(dec_string(w)) | " *
                       "from $p, $(length(steps)) steps")
    end
    Nmax = last(Ns)
    c = down(lower[Nmax] / Nmax)
    println(io, """

/-- **Ground energy per site, all longer rings.** Every eigenvalue of every even ring of
`L ≥ $Nmax` sites is at least `$(dec_string(c)) L`. -/
theorem Inputs.energy_per_site_lower (h : Inputs ψ) {L : ℕ} (hL : $Nmax ≤ L) (hLe : Even L)
    (m : Fin L → Fin 3) : ($(dec_string(c)) : ℝ) * (L : ℝ) ≤ spectrum L m := by
  have h1 := mul_le_spectrum (by norm_num) hL (by decide) hLe h.lower_$Nmax m
  have hL0 : (0 : ℝ) ≤ L := Nat.cast_nonneg L
  have : ($(dec_string(c)) : ℝ) * L ≤ (L : ℝ) / ($Nmax : ℕ) * $(lean(lower[Nmax])) := by
    push_cast
    nlinarith
  exact this.trans h1
""")
    spath === nothing || string_section(io, spath, weights)
    println(io, "\nend CertifiedGroundStates.SpinOneHeisenberg.$name")
    out = joinpath(@__DIR__, "..", "..", "lean", "CertifiedGroundStates", "SpinOneTrial$name.lean")
    write(out, String(take!(io)))
    println("wrote ", normpath(out))
    println("N | E0 lower | E0 upper | width | weight outside ≤ | source")
    foreach(println, summary)
    println("per-site lower bound for even L ≥ $Nmax: ", dec_string(c))
end

main(ARGS...)
