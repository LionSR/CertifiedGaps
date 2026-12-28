# Certified computation: rigorous enclosure of the energy per site ⟨H⟩/N of the ring
# matrix-product state ψ(s₁…s_N) = Tr(A_{s₁} ⋯ A_{s_N}) of the spin-1 Heisenberg ring at
# N = 2^K sites, for several K up to very large values (K = 64 costs 63 squarings per sector).
#
#   ⟨H⟩/N = Tr(E[h] T^{N−2}) / Tr(T^N),   E[h] = Σ h[w,v] A_w ⊗ A_v (two sites), T = Σ_s A_s ⊗ A_s.
#
# With P = T^(2^(K−1) − 1): T^{N−2} = P², T^N = P² T².
#
# Why: E₀(L)/L is nondecreasing along even L on a reflection-positive ring, so the upper end of
# the enclosure bounds E₀(L)/L from above for every even L ≤ 2^K
# (Lean: `RigorousRG.SpinOneHeisenberg.energy_density_upper`).
#
# State reader, exact integer blocks and ball helpers are those of umps_moments_arb.jl; only
# charge sectors c ≥ 0 are computed (E[h] and T commute with the exchange of the two layers).
# Trusted base: FLINT/Arb, GMP, Julia BigInt/Rational, this script and the included helpers.
#
# Usage: NEMO_THREADED=1 julia -t 4 --project=code/julia \
#          code/rigorous-rg/scripts/energy_density_arb.jl PREC FILE.json OUT.json K [K ...]
#   PREC: ball precision in bits; each squaring loses a few bits, so take PREC ≳ 5 K + 64.
include(joinpath(@__DIR__, "umps_moments_arb.jl"))

function sector_energy(RR, Aint, K2, q2, c, Ks, tT, tH)
    D = length(q2)
    I, Ip = Int[], Int[]
    idx = zeros(Int, D, D)
    for i in 1:D, ip in 1:D
        if q2[i] - q2[ip] == 2c
            push!(I, i); push!(Ip, ip)
            idx[i, ip] = length(I)
        end
    end
    t0 = time()
    T = to_arb(RR, insertion_block(tT, I, Ip, idx), -K2)
    Eh = to_arb(RR, insertion_block(tH, I, Ip, idx), -2K2)
    T2t = transpose(T * T)
    Eht = transpose(Eh)
    out = Dict{Int,NTuple{2,ArbFieldElem}}()
    P = T                                   # T^(2^k − 1), k = 1
    for k in 1:maximum(Ks)-1
        k > 1 && (P = P * P * T; release_memory())
        (k + 1) in Ks || continue
        PP = P * P
        out[k+1] = (trace_product(PP, Eht), trace_product(PP, T2t))
        PP = nothing
        release_memory()
    end
    @printf("  sector c = %2d: n = %4d, %.1f s\n", c, length(I), time() - t0)
    flush(stdout)
    out
end

function main_density(args)
    prec = parse(Int, args[1])
    path, outpath = args[2], args[3]
    Ks = parse.(Int, args[4:end])
    all(>=(2), Ks) || error("K ≥ 2")
    A, q2, info = read_state_exact(path)
    RR = ArbField(prec)
    K2 = maximum(x -> iszero(x) ? 0 : trailing_zeros(denominator(x)), Iterators.flatten(A))
    all(x -> ispow2(denominator(x)), Iterators.flatten(A)) || error("non-dyadic entry")
    Aint = [BigInt.(a .* big(2)^K2) for a in A]
    tT = insertion_terms(Aint, Matrix{BigInt}(I, 3, 3), 1)
    tH = insertion_terms(Aint, bond_matrix(), 2)
    tot = Dict(k => (RR(0), RR(0)) for k in Ks)
    for c in sort(unique(div(a - b, 2) for a in q2, b in q2))
        c < 0 && continue
        res = sector_energy(RR, Aint, K2, q2, c, Ks, tT, tH)
        for k in Ks
            tot[k] = tot[k] .+ (c > 0 ? 2 : 1) .* res[k]
        end
    end
    rows = Dict{String,Any}()
    for k in Ks
        num, nrm = tot[k]
        contains_zero(nrm) && error("norm ball contains zero at K = $k")
        e = num / nrm
        lo, hi = endpoints(e)
        d = 12
        rows[string(k)] = Dict("per_site_lo" => dec_string(dec_floor(lo, d), d),
            "per_site_hi" => dec_string(dec_ceil(hi, d), d), "ball" => string(e))
        hi - lo < 1 // big(10)^d || error("ball too wide at K = $k; raise PREC")
        println("N = 2^$k: E/N ∈ [", rows[string(k)]["per_site_lo"], ", ",
            rows[string(k)]["per_site_hi"], "]")
    end
    meta = Dict("tensor_file" => basename(path), "tensor_file_sha256" => info.file_sha256,
        "tensor_bits_sha256" => info.tensor_bits_sha256, "precision_bits" => prec,
        "script_sha256" => bytes2hex(sha256(read(@__FILE__))),
        "helpers_sha256" => bytes2hex(sha256(read(joinpath(@__DIR__, "umps_moments_arb.jl")))),
        "julia_version" => string(VERSION),
        "definition" => "energy per site <H>/N of the ring state at N = 2^K sites; " *
                        "decimals rounded outward",
        "log2_lengths" => rows)
    open(io -> JSON3.pretty(io, meta), outpath, "w")
    println("wrote ", outpath)
end

main_density(ARGS)
