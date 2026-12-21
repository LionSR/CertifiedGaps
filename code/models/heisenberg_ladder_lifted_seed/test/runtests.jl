# Unit and regression tests. From the repository root:
#
#     OPENBLAS_NUM_THREADS=1 julia --project=code/julia \
#         code/models/heisenberg_ladder_lifted_seed/test/runtests.jl
using LinearAlgebra, Random, SparseArrays, Test
include(joinpath(@__DIR__, "..", "src", "LadderLiftedSeed.jl"))
const B = LadderLiftedSeed
using .LadderLiftedSeed.TwistedRings, .LadderLiftedSeed.TraceTable, .LadderLiftedSeed.TrialEnergy
using .LadderLiftedSeed: LiftedSeed

const J = 3 // 2
const SEAM = (0.0, Float64(π), 2π / 3)

"""
Independent dense ladder ring: spin 2(j − 1) + a is leg a of rung j (first spin slow), all bonds
by Kronecker products, and the twist e^{iθ S^z} on both spins of rung 1 in the seam bonds only.
"""
function dense_ring(n, θ; J = float(J))
    S = (complex([0 0.5; 0.5 0]), [0 -0.5im; 0.5im 0], complex([0.5 0; 0 -0.5]))
    N = 2n
    at(A, k) = kron(sparse(I, 2^(k - 1), 2^(k - 1)), sparse(A), sparse(I, 2^(N - k), 2^(N - k)))
    U = Diagonal(cis.(θ .* [0.5, -0.5]))
    H = spzeros(ComplexF64, 2^N, 2^N)
    for j in 1:n, a in 1:2
        k, k2 = 2(j - 1) + a, j == n ? a : 2j + a
        H += sum(at(A, k) * at(j == n ? U * A * U' : A, k2) for A in S)
    end
    for j in 1:n
        H += J * sum(at(A, 2j - 1) * at(A, 2j) for A in S)
    end
    return Matrix(H)
end

const c = B.couplings(J)
const FULL = Dict(n => ntuple(g -> full_levels(n, c, g), 3) for n in (2, 4, 6))

@testset "reflection positivity" begin
    rp = B.verify_rp(J)
    @test rp.rung == transpose(rp.rung)
    # The realignment of the bond in the frame of `verify_rp`, reflected by F, is positive.
    X, A, Z, one2 = [0 0.5; 0.5 0], [0 0.5; -0.5 0], [0.5 0; 0 -0.5], [1.0 0; 0 1]
    F = -4 * kron(A, A)
    legs = sum(s * (kron(kron(m, one2), kron(m, one2)) + kron(kron(one2, m), kron(one2, m)))
               for (s, m) in ((1, X), (-1, A), (1, Z)))
    # With F on the second rung, −h′ = Σ C ⊗ C, so the realignment of −h′ is Σ vec(C) vec(C)ᵀ.
    flipped = kron(Matrix(I, 4, 4), F) * legs * kron(Matrix(I, 4, 4), F)
    R = [-flipped[4(a-1)+b, 4(a2-1)+b2] for a in 1:4, a2 in 1:4, b in 1:4, b2 in 1:4]
    e = eigvals(Symmetric(reshape(R, 16, 16)))
    @test all(>(-1e-12), e) && count(>(1e-6), e) == 6
    # A cell that breaks the charge or the flip symmetry is rejected.
    bad = copy(ladder_cell(J).bond)
    bad[1, 2] = bad[2, 1] = 1
    @test_throws ErrorException Cell([1, 0, 0, -1], [4, 3, 2, 1], bad)
    @test_throws ErrorException Cell([1, 0, 0, -1], [1, 2, 3, 4], ladder_cell(J).bond)
end

@testset "complete twisted spectra" begin
    for n in (2, 4, 6), g in 1:3
        E = sort!(reduce(vcat, [repeat(l.center, l.multiplicity) for l in FULL[n][g]]))
        @test length(E) == 4^n
        (n <= 4 || g == 3) && @test E ≈ eigvals(Hermitian(dense_ring(n, SEAM[g]))) atol = 1e-10
        @test maximum(l.radius for l in FULL[n][g]) < 1e-9
    end
    # The ring of 6 rungs without twist: the ground energy of the isotropic ladder.
    E = minimum(minimum(l.center) for l in full_levels(6, B.couplings(1 // 1), 1))
    @test E ≈ -7.013246018862758 atol = 1e-10
end

@testset "partial levels" begin
    partial = ntuple(g -> partial_levels(6, c, g; howmany = M -> 8, Mmax = 2), 3)
    for g in 1:3, l in partial[g]
        exact = only(f for f in FULL[6][g] if (f.M, f.m) == (l.M, l.m))
        @test l.multiplicity == exact.multiplicity
        @test l.center ≈ sort(exact.center)[1:length(l.center)] atol = 1e-10
        @test 0 < l.radius < 1e-7
    end
    # The tail covers the levels left out of the list.
    κ = Q(5, 4)
    shorter = [RingData(n, FULL[n]) for n in (4,)]
    ring, complete = RingData(6, partial), RingData(6, FULL[6])
    for β′ in Q.((1, 3 // 2))
        tail = set_tail!(ring, shorter, β′, κ)
        for β in Q.((2, 3, 6)), g in 1:3
            lo, hi = trace_bounds(ring, β, κ)[g]
            l, h = trace_bounds(complete, β, κ)[g]
            @test lo <= h && l <= hi
        end
        exact = sector_bounds(trace_bounds(complete, β′, κ))
        @test all(s -> tail.extrapolated[s][1] <= exact[s][2] &&
                       exact[s][1] <= tail.extrapolated[s][2], 1:3)
    end
    @test_throws ErrorException trace_bounds(ring, Q(1 // 2), κ)   # β below β′
    @test_throws ErrorException set_tail!(ring, RingData[], Q(1), κ)
end

@testset "sector moments are nonnegative" begin
    # Z(n, g) = Σ_s χ_s(g) S_n with S_n ≥ 0 on even rings (METHOD.md, Section 1).
    for n in (2, 4, 6), β in Q.((1 // 2, 2, 5))
        z = trace_bounds(RingData(n, FULL[n]), β, Q(5, 4))
        # The enclosures of the three traces have relative width below 1e-9.
        @test all(s -> s[2] > 0 && s[1] > -Q(1, 10^8) * z[1][2], sector_bounds(z))
    end
    # The moments S_n = Tr_s X^n of a self-adjoint X are log-convex in n: S_2 S_6 ≥ S_4².
    for β in Q.((1 // 2, 2, 5))
        S = Dict(n => sector_bounds(trace_bounds(RingData(n, FULL[n]), β, Q(5, 4)))
                 for n in (2, 4, 6))
        @test all(s -> S[2][s][2] * S[6][s][2] >= S[4][s][1]^2, 1:3)
    end
end

@testset "enclosed levels of a random matrix" begin
    rng = MersenneTwister(1)
    A = randn(rng, ComplexF64, 60, 60)
    A = (A + A') / 2
    e = eigen(Hermitian(A))
    V = e.vectors[:, 3:7] .+ 1e-7 .* randn(rng, ComplexF64, 60, 5)
    r = TwistedRings.enclose_levels(sparse(A), V, e.values[3:7], Q(0), Q(opnorm(abs.(A)) + 1))
    @test 1e-8 < r < 1e-3
    shifted = e.values[3:7] .+ 1e-3
    @test TwistedRings.enclose_levels(sparse(A), V, shifted, Q(0), Q(opnorm(abs.(A)) + 1)) >= 1e-3
end

@testset "filters and extrapolation" begin
    λ = [1.0, -0.8, 0.5, 0.3, -0.2]
    moments = Dict(n => (x = Q(sum(λ .^ n)); (x - Q(1, 10^12), x + Q(1, 10^12)))
                   for n in 4:2:10)
    cap = best_cap(moments, 10)
    @test 1 < cap.v < 1.05
    lo, hi = extrapolate(moments, 10, cap.v)
    @test lo <= sum(λ .^ 12) <= hi && hi - lo < 0.05
    p = filter_poly(cap.a, cap.q)
    @test !cap_valid(p, Q(9, 10), pairing_upper(p, moments))
end

@testset "trial energy" begin
    rng = MersenneTwister(2)
    # Rung singlets (bond dimension 1 embedded in 2) plus noise.
    singlet = zeros(2, 4, 2)
    singlet[1, 2, 1], singlet[1, 3, 1] = sqrt(1 / 2), -sqrt(1 / 2)
    ints = round.(BigInt, vec(singlet .+ 0.1 .* randn(rng, 2, 4, 2)) .* 2.0^TENSOR_BITS)
    A = tensor_from_integers(ints, 2, 4)
    for L in (4, 6)
        ψ = map(CartesianIndices(ntuple(_ -> 4, L))) do s
            tr(prod(A[:, t, :] for t in reverse(Tuple(s))))        # first rung slow
        end |> vec
        e = real(dot(ψ, dense_ring(L, 0.0) * ψ)) / dot(ψ, ψ)
        bound = energy_upper(A, c, L)
        @test e <= bound && bound - e < 1e-8
    end
end

@testset "stored certificate $id" for id in keys(B.POINTS)
    cert = B.read_exact_json(B.certificate_path(id))
    table = B.sector_table(B.decode_bounds(cert["traces"]))
    εs, εt = B.parse_rational.((cert["seed"]["eps_s"], cert["seed"]["eps_t"]))
    S = B.decode_seed(cert["lifted_seed"], εs, εt)
    @test isempty(LiftedSeed.check_seed(table, S))
    # Consequence of the sector decomposition at the certified parameters: the stored sector
    # moments S_n = Σ λⁿ (λ ≥ 0, even n) are positive and log-convex in n, S_n S_{n+4} ≥ S_{n+2}².
    ns = sort!(collect(keys(table)))
    @test all(table[n][s][1] > 0 for n in ns, s in 1:3)
    @test all(table[ns[i]][s][2] * table[ns[i+2]][s][2] >= table[ns[i+1]][s][1]^2
              for i in 1:(length(ns)-2), s in 1:3)
    worse = (εs = εs - 1 // 1000, εt = εt - 1 // 1000, D = S.D * 99 // 100, Rq = S.Rq * 9 // 10,
        cap = (S.cap[1] - 1 // 1000, S.cap[2], S.cap[3]), τ = S.τ * 99 // 100)
    for key in keys(worse)
        @test !isempty(LiftedSeed.check_seed(table, merge(S, NamedTuple{(key,)}((worse[key],)))))
    end
end

@testset "partition functions of code/models/heisenberg_ladder" begin
    # log Z of the rings of 4 and 8 rungs at J⊥ = 5/2, β = 3 and 6, from the certificate of the
    # other model: its spectra come from the core pipeline in the rotated frame and share no code
    # with the blocks here.
    file = joinpath(@__DIR__, "..", "..", "..", "..", "data", "models", "heisenberg_ladder",
        "certificate_J5_2.json")
    ref = B.read_exact_json(file)["log_partition"]
    other = B.couplings(5 // 2)
    untwisted(n) = RingData(n, (full_levels(n, other, 1), Levels[], Levels[]))
    four, eight = untwisted(4), untwisted(8)
    for (ring, β, key) in ((four, 3, "logZ_n0_beta0"), (eight, 3, "logZ_2n0_beta0"),
        (eight, 6, "logZ_2n0_2beta0"))
        lo, hi = log.(Float64.(trace_bounds(ring, Q(β), Q(0))[1]))
        a, b = Float64.(B.parse_rational.(ref[key]))
        # The two enclosures overlap and are narrow (the level radii here are about 1e-8).
        @test lo <= b && a <= hi && hi - lo < 1e-6 && b - a < 1e-6
    end
end

@testset "level files" begin
    mktempdir() do dir
        levels = partial_levels(10, c, 1; howmany = M -> 2, Mmax = 0)
        path = B.write_levels(joinpath(dir, "x.json.gz"), J, 10, 1, levels)
        @test length(B.read_levels(path, J, 10, 1)) == length(levels)
        @test_throws ErrorException B.read_levels(path, J, 10, 2)
        @test_throws ErrorException B.read_levels(path, 1 // 1, 10, 1)
        @test_throws ErrorException B.write_levels(path, J, 10, 1, [levels; levels[1]])
        # A complete ring must list all 4^n states.
        @test_throws ErrorException B.write_levels(joinpath(dir, "y.json.gz"), J, 8, 1, levels)
    end
end

@testset "points with shared data" begin
    # A point of `SHARED_DATA` has the levels, the trial tensor, and hence the trace table of the
    # point it names, so the full replay of that point covers it.
    for (id, other) in B.SHARED_DATA
        a = B.read_exact_json(B.certificate_path(id))
        b = B.read_exact_json(B.certificate_path(other))
        @test all(a[k] == b[k] for k in ("traces", "tails", "shift", "table_beta", "input_sha256"))
        @test B.POINTS[id].coupling == B.POINTS[other].coupling
    end
end
