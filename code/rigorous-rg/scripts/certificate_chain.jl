# Exact rational evaluation of the variational certificate chain for the spin-1 Heisenberg ring.
#
# Inputs:
#   * exact integers ⟨ψ|ψ⟩, ⟨ψ|H|ψ⟩, ⟨ψ|H²|ψ⟩ of the trial state (results/spin1_trial_moments.json),
#   * a certified lower bound a16 on the spectrum of the 16-site ring (cw_certify_spin1.jl),
#   * the gap bound Δ = 3/20 for even N ≥ 56 (Lean: `gapGT_three_twentieths`, conditional on
#     the 56-site seed).
# For every length the script produces decimal bounds, checked in `Rational{BigInt}`:
#   e_lo ≤ E ≤ e_hi (8 decimals), V ≥ variance (rounded up to 10 decimals),
# then iterates the certificate  ℓ ↦ e_lo - V/(Δ - t),  t = e_hi - ℓ  (rounded outward), starting
# from the best available a priori bound: (N/p)·(lower bound at a shorter certified length p).
# The output is the list of Lean-ready decimal hypotheses and conclusions.
#
# Usage: julia --project=code/julia code/rigorous-rg/scripts/certificate_chain.jl
using JSON3, Printf

const Q = Rational{BigInt}
dec(x::Q, digits, mode) = (s = big(10)^digits; (mode == :up ? cld(numerator(x) * s, denominator(x)) :
                                                fld(numerator(x) * s, denominator(x))) // s)
show_dec(x::Q, digits) = @sprintf("%.*f", digits, Float64(x))

function main()
    data = JSON3.read(read(joinpath(@__DIR__, "..", "results", "spin1_trial_moments.json"), String))
    Δ = Q(3, 20)
    a16 = Q(-22446808, 10^6)
    lower = Dict{Int,Q}(16 => a16)          # certified lower bounds on the whole spectrum
    Ns = sort(parse.(Int, String.(collect(keys(data.lengths)))))
    println("N | e_lo | e_hi | V | t (first) | E0 lower bound | E_hi - E0 ≤ | weight outside ≤")
    for N in Ns
        r = data.lengths[Symbol(N)]
        nrm, eN, h2 = parse(BigInt, r.norm), parse(BigInt, r.energy_numerator),
        parse(BigInt, r.h2_numerator)
        E = eN // nrm
        var = h2 // nrm - E^2
        e_lo, e_hi, V = dec(E, 8, :down), dec(E, 8, :up), dec(var, 10, :up)
        @assert e_lo <= E <= e_hi && var <= V && var >= 0
        # Best a priori bound from any shorter certified even length.
        ℓ = maximum(Q(N, p) * a for (p, a) in lower if p < N)
        t = dec(e_hi - ℓ, 6, :up)
        t_first = t
        if t >= Δ
            @printf("%d | %s | %s | %s | %s | branch not selected (t ≥ Δ)\n", N,
                show_dec(e_lo, 8), show_dec(e_hi, 8), show_dec(V, 10), show_dec(t, 6))
            continue
        end
        steps = Tuple{Q,Q}[]
        for _ in 1:4
            ℓnew = dec(e_lo - V / (Δ - t), 6, :down)
            push!(steps, (t, ℓnew))
            ℓnew <= ℓ && break
            ℓ = ℓnew
            t = dec(e_hi - ℓ, 6, :up)
        end
        w = dec(V / (Δ * (Δ - t)), 5, :up)
        lower[N] = ℓ
        @printf("%d | %s | %s | %s | %s | %s | %s | %s\n", N, show_dec(e_lo, 8),
            show_dec(e_hi, 8), show_dec(V, 10), show_dec(t_first, 6), show_dec(ℓ, 6),
            show_dec(e_hi - ℓ, 6), show_dec(w, 5))
        println("    steps (t, new lower bound): ",
            join(["(" * show_dec(a, 6) * ", " * show_dec(b, 6) * ")" for (a, b) in steps], " "))
    end
end

main()
