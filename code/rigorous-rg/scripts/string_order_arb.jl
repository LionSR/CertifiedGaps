# Certified computation: rigorous enclosures of the spin correlation and of the string order
# parameter in a ring matrix-product state ψ(s₁…s_N) = Tr(A_{s₁} ⋯ A_{s_N}) of spin 1,
#
#   C_zz(r)  = ⟨S^z_0 S^z_r⟩,
#   C_str(r) = −⟨S^z_0 exp(iπ Σ_{0<k<r} S^z_k) S^z_r⟩      (4/9 in the AKLT state),
#
# at r = N/2, for a state file written by vumps_spin1.jl (binary64 entries read as exact
# rationals; reader and ball helpers are those of umps_moments_arb.jl).
#
# Both operators are diagonal in the S^z basis, with on-site factors g(s) = s (S^z) and
# g(s) = (−1)^s (the string), so with E[g] = Σ_s g(s) A_s ⊗ A_s, T = E[1], Z = E[s], U = E[(−1)^s]:
#
#   ⟨ψ|ψ⟩ = Tr T^N,   ⟨S^z_0 S^z_r⟩ = Tr(Z T^{r−1} Z T^{N−r−1}) / Tr T^N,
#   C_str(r) = −Tr(Z U^{r−1} Z T^{N−r−1}) / Tr T^N.
#
# The double-layer space splits into sectors of the charge difference c; E[g] commutes with the
# exchange of the two layers, which maps sector c to −c, so only c ≥ 0 is computed (weight 2 for
# c > 0). Blocks are exact integers (tensors scaled by a power of two), then Arb balls; the final
# balls are rounded outward to decimals in rational arithmetic.
#
# Trusted base: FLINT/Arb, GMP, Julia BigInt/Rational, this script and the helpers it includes.
# Both operators have operator norm ≤ 1; with the weight bound w of the Lean certificate
# (`Certified`), the value in the true ground state differs by at most 2√w + 2w
# (`RigorousRG.observable_bound`).
#
# Usage: NEMO_THREADED=1 julia -t 4 --project=code/julia \
#          code/rigorous-rg/scripts/string_order_arb.jl FILE.json OUT.json N [N ...]
#   every N a power of two, N ≥ 4 (the powers N/2 − 1 = 2^k − 1 come from one shared ladder).
include(joinpath(@__DIR__, "umps_moments_arb.jl"))

"Exact integer block of E[g] = Σ_s g[s] Ã_s ⊗ Ã_s on the sector with pair list (I, Ip)."
function diag_block(rows, g, I, Ip, idx)
    n = length(I)
    E = [BigInt(0) for _ in 1:n, _ in 1:n]
    Threads.@threads for r in 1:n
        a, b = I[r], Ip[r]
        for s in 1:3
            iszero(g[s]) && continue
            for (c, x) in rows[s][a], (d, y) in rows[s][b]
                col = idx[c, d]
                col == 0 && error("charge sector not preserved")
                E[r, col] += g[s] * x * y
            end
        end
    end
    E
end

function sector_traces(RR, Aint, K, q2, c, ks)
    D = length(q2)
    I, Ip = Int[], Int[]
    idx = zeros(Int, D, D)
    for i in 1:D, ip in 1:D
        if q2[i] - q2[ip] == 2c
            push!(I, i); push!(Ip, ip)
            idx[i, ip] = length(I)
        end
    end
    rows = [sparse_rows(a) for a in Aint]
    blk(g) = to_arb(RR, diag_block(rows, g, I, Ip, idx), -2K)
    T, Z, U = blk([1, 1, 1]), blk([-1, 0, 1]), blk([-1, 1, -1])
    t0 = time()
    # P = X^(2^k − 1) for k = 1, 2, …: P ← P² X. Only the current powers are kept in memory.
    PT, PU = T, U
    out = Dict{Int,NTuple{3,ArbFieldElem}}()
    for k in 1:maximum(ks)
        if k > 1
            PT = PT * PT * T
            PU = PU * PU * U
            release_memory()
        end
        k in ks || continue           # N = 2^(k+1), r = N/2, r − 1 = N − r − 1 = 2^k − 1
        ZTt = transpose(Z * PT)
        TN = PT * T
        out[k] = (trace_product(TN, transpose(TN)),                    # Tr T^N
            trace_product(Z * PT, ZTt), trace_product(Z * PU, ZTt))
        TN = ZTt = nothing
        release_memory()
    end
    @printf("  sector c = %2d: n = %4d, %.1f s\n", c, length(I), time() - t0)
    flush(stdout)
    out
end

function main_string(args)
    path, outpath = args[1], args[2]
    Ns = parse.(Int, args[3:end])
    all(N -> N >= 4 && ispow2(N), Ns) || error("lengths must be powers of two ≥ 4")
    ks = [trailing_zeros(N) - 1 for N in Ns]
    A, q2, info = read_state_exact(path)
    RR = ArbField(128)
    K = maximum(x -> iszero(x) ? 0 : trailing_zeros(denominator(x)), Iterators.flatten(A))
    all(x -> ispow2(denominator(x)), Iterators.flatten(A)) || error("non-dyadic entry")
    Aint = [BigInt.(a .* big(2)^K) for a in A]
    tot = Dict(k => (RR(0), RR(0), RR(0)) for k in ks)
    for c in sort(unique(div(a - b, 2) for a in q2, b in q2))
        c < 0 && continue
        res = sector_traces(RR, Aint, K, q2, c, ks)
        for k in ks
            tot[k] = tot[k] .+ (c > 0 ? 2 : 1) .* res[k]
        end
    end
    lengths = Dict{String,Any}()
    for (N, k) in zip(Ns, ks)
        nrm, zz, st = tot[k]
        contains_zero(nrm) && error("norm ball contains zero")
        czz, cstr = zz / nrm, -st / nrm
        d = 10
        row = Dict{String,Any}("r" => N ÷ 2)
        for (name, x) in (("zz", czz), ("string", cstr))
            lo, hi = endpoints(x)
            row[name*"_lo"] = dec_string(dec_floor(lo, d), d)
            row[name*"_hi"] = dec_string(dec_ceil(hi, d), d)
            row[name*"_ball"] = string(x)
        end
        lengths[string(N)] = row
        println("N = $N, r = $(N ÷ 2): C_zz ∈ [", row["zz_lo"], ", ", row["zz_hi"],
            "], C_str ∈ [", row["string_lo"], ", ", row["string_hi"], "]")
    end
    meta = Dict("tensor_file" => basename(path), "tensor_file_sha256" => info.file_sha256,
        "tensor_bits_sha256" => info.tensor_bits_sha256, "precision_bits" => 128,
        "script_sha256" => bytes2hex(sha256(read(@__FILE__))),
        "helpers_sha256" => bytes2hex(sha256(read(joinpath(@__DIR__, "umps_moments_arb.jl")))),
        "julia_version" => string(VERSION),
        "definition" => "zz = <Sz_0 Sz_r>, string = -<Sz_0 exp(i pi sum_{0<k<r} Sz_k) Sz_r>, " *
                        "r = N/2, in the ring state Tr(A_{s1}...A_{sN}); decimals rounded outward",
        "lengths" => lengths)
    open(io -> JSON3.pretty(io, meta), outpath, "w")
    println("wrote ", outpath)
end

main_string(ARGS)
