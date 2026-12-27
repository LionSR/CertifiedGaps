# Floating-point diagnostic (not a certificate): search for a real, one-site translation-invariant
# matrix-product state of the spin-1 Heisenberg chain H = Σ_j S_j·S_{j+1} with small energy
# variance, by VUMPS (Zauner-Stauber et al., Phys. Rev. B 97, 045145) in the thermodynamic limit
# with dense real D×D matrices, followed by
#   1. extraction of the S^z charge of every virtual index: in the left-canonical gauge the
#      generator Q solves Q − Σ_s A_sᵀ Q A_s = Σ_s s A_sᵀ A_s; its eigenvalues are the charges q_i
#      (half-integers in the Haldane phase), and in its eigenbasis A_s[i, j] ≠ 0 only if
#      q_j = q_i + s; entries violating the rule (symmetry breaking of the dense optimization, at
#      the level of its convergence) are set to zero;
#   2. evaluation of energy and variance on rings (ring_variance_u1.jl);
#   3. output of the tensors as JSON (sparse triplets [i, j, value] per s, charges 2q_i).
#
# The bond dimensions are chosen at gaps of the Schmidt spectrum of a larger run so that no
# SU(2) multiplet is cut; each state is initialized by truncating the next larger one.
#
# Usage (from the repository root):
#   julia --project=code/julia code/rigorous-rg/scripts/vumps_spin1.jl DMAX [OUTDIR] [N ...]
# runs VUMPS at bond dimension DMAX, then at every multiplet-aligned D ≥ 20 below it (or only
# those in the environment variable TARGETS, e.g. TARGETS=128,100,80, each rounded down to an
# aligned value), writes OUTDIR/spin1_umps_D<D>.json (default code/rigorous-rg/results) and
# prints the ring table for the given N (default 64 128).
using LinearAlgebra, Printf, Random, KrylovKit, JSON3
include(joinpath(@__DIR__, "ring_variance_u1.jl"))

const TERMS = [(1.0, SZ, SZ), (0.5, SP, SM), (0.5, SM, SP)]     # h = Σ_k w_k O_k ⊗ O'_k

polar_u(M) = (F = svd(M); F.U * F.Vt)

"Σ_{s,t} O[s, t] A_sᵀ B_t."
opL(O, A, B) = sum(O[s, t] .* (A[s]' * B[t]) for s in 1:3, t in 1:3 if O[s, t] != 0)
"Σ_{s,t} O[s, t] B_t A_sᵀ."
opR(O, A, B) = sum(O[s, t] .* (B[t] * A[s]') for s in 1:3, t in 1:3 if O[s, t] != 0)

"Right-orthonormalize: return (AR, C) with A_s C ≈ C AR_s by iterated LQ (sign-fixed)."
function right_canonical(A; tol=1e-13, maxit=5000)
    D = size(A[1], 1)
    C = Matrix(1.0I, D, D)
    AR = A
    for it in 1:maxit
        M = hcat((A[s] * C for s in 1:3)...)                    # D × 3D
        F = qr(Matrix(M'))
        Qm = Matrix(F.Q); R = Matrix(F.R)
        sg = Diagonal([x < 0 ? -1.0 : 1.0 for x in diag(R)])
        Cn = (sg * R)'                                          # M = Cn * (Qm sg)ᵀ
        ARm = (Qm * sg)'
        Cn ./= norm(Cn)
        AR = [ARm[:, (s-1)*D+1:s*D] for s in 1:3]
        d = norm(Cn - C)
        C = Cn
        d < tol && break
    end
    AR, C
end

"""
    vumps(AL; tol, maxit)

VUMPS for the spin-1 Heisenberg chain starting from a (roughly) left-isometric `AL` (vector of
three real D×D matrices). Returns `(AL, AR, C, energy per site, gradient norm)`.
"""
function vumps(AL; tol=1e-12, maxit=400, verbose=true)
    D = size(AL[1], 1)
    # Left-orthonormalize the input, then find AR, C.
    Q0 = polar_u(vcat(AL...))
    AL = [Q0[(s-1)*D+1:s*D, :] for s in 1:3]
    AR, C = right_canonical(AL)
    AC = [AL[s] * C for s in 1:3]
    err = 1.0; e = 0.0
    HL = zeros(D, D); HR = zeros(D, D)
    for it in 1:maxit
        ktol = clamp(err * 1e-3, 1e-13, 1e-6)
        R = C * C'; R ./= tr(R)
        L = C' * C; L ./= tr(L)
        PL = [opL(O, AL, AL) for (_, O, _) in TERMS]
        PR = [opR(Op, AR, AR) for (_, _, Op) in TERMS]
        hL = sum(w .* opL(Op, AL, [PL[k] * AL[t] for t in 1:3])
                 for (k, (w, _, Op)) in enumerate(TERMS))
        hR = sum(w .* opR(O, [AR[s] * PR[k]' for s in 1:3], AR)' for (k, (w, O, _)) in enumerate(TERMS))
        hL = (hL + hL') / 2; hR = (hR + hR') / 2
        e = (tr(R * hL) + tr(L * hR)) / 2
        TL(X) = sum(AL[s]' * X * AL[s] for s in 1:3)
        TR(X) = sum(AR[s] * X * AR[s]' for s in 1:3)
        HL, _ = linsolve(X -> X - TL(X) + tr(R * X) * I, hL - tr(R * hL) * I, HL;
            tol=ktol, maxiter=200, krylovdim=40, verbosity=0)
        HR, _ = linsolve(X -> X - TR(X) + tr(L * X) * I, hR - tr(L * hR) * I, HR;
            tol=ktol, maxiter=200, krylovdim=40, verbosity=0)
        HL = (HL + HL') / 2; HR = (HR + HR') / 2
        function HAC(X)                                         # X: D × D × 3
            Y = similar(X)
            for s in 1:3
                Y[:, :, s] = HL * X[:, :, s] + X[:, :, s] * HR
            end
            for (k, (w, O, Op)) in enumerate(TERMS), s in 1:3, t in 1:3
                Op[s, t] == 0 || (Y[:, :, s] .+= (w * Op[s, t]) .* (PL[k] * X[:, :, t]))
                O[s, t] == 0 || (Y[:, :, s] .+= (w * O[s, t]) .* (X[:, :, t] * PR[k]))
            end
            Y
        end
        HC(X) = HL * X + X * HR + sum(w .* (PL[k] * X * PR[k]) for (k, (w, _, _)) in enumerate(TERMS))
        X0 = cat(AC...; dims=3)
        # Gradient norm before the update: component of H_AC(AC) outside the range of AL.
        G = HAC(X0)
        GC = sum(AL[s]' * G[:, :, s] for s in 1:3)
        err = sqrt(sum(norm(G[:, :, s] - AL[s] * GC)^2 for s in 1:3))
        verbose && (it % 10 == 1) && @printf("  it %3d  e = %.12f  grad = %.2e\n", it, e, err)
        err < tol && break
        _, vs, _ = eigsolve(HAC, X0, 1, :SR; ishermitian=true, tol=ktol, krylovdim=20, maxiter=5, verbosity=0)
        _, cs, _ = eigsolve(HC, C, 1, :SR; ishermitian=true, tol=ktol, krylovdim=20, maxiter=5, verbosity=0)
        Xn = vs[1]; C = cs[1]
        AC = [Xn[:, :, s] for s in 1:3]
        UC = polar_u(C)
        UL = polar_u(vcat(AC...))
        AL = [UL[(s-1)*D+1:s*D, :] * UC' for s in 1:3]
        UR = polar_u(hcat(AC...))
        AR = [UC' * UR[:, (s-1)*D+1:s*D] for s in 1:3]
    end
    flush(stdout)
    AL, AR, C, e, err
end

"Truncate to the `Dn` largest Schmidt values (gauge: C diagonal)."
function truncate_state(AL, C, Dn)
    F = svd(C)
    U = F.U[:, 1:Dn]
    [U' * AL[s] * U for s in 1:3]
end

"""
    charge_basis(AL, C)

Rotate the left-canonical tensors to the eigenbasis of the virtual S^z generator and impose the
charge rule. Returns `(A, q2, deviation of 2q from odd integers, largest entry set to zero)`.
"""
function charge_basis(AL, C)
    D = size(AL[1], 1)
    R = C * C'; R ./= tr(R)
    B = sum((s - 2) .* (AL[s]' * AL[s]) for s in 1:3)
    TL(X) = sum(AL[s]' * X * AL[s] for s in 1:3)
    Q, _ = linsolve(X -> X - TL(X) + tr(R * X) * I, B - tr(R * B) * I;
        tol=1e-13, maxiter=500, krylovdim=40, verbosity=0)
    F = eigen(Symmetric((Q + Q') / 2))
    q2 = [2 * round(Int, x - 0.5) + 1 for x in F.values]         # nearest odd integer to 2q
    dev = maximum(abs.(2 .* F.values .- q2))
    V = F.vectors
    A = [V' * AL[s] * V for s in 1:3]
    viol = 0.0
    for s in 1:3, i in 1:D, j in 1:D
        if q2[j] != q2[i] + 2 * (s - 2)
            viol = max(viol, abs(A[s][i, j]))
            A[s][i, j] = 0.0
        end
    end
    A, q2, dev, viol
end

"SU(2) multiplet content {2j => count} read off from the charge multiplicities."
function multiplet_content(q2)
    n(q) = count(==(q), q2)
    Dict(string(q) => n(q) - n(q + 2) for q in 1:2:maximum(q2))
end

function write_state(path, A, q2, meta)
    trip(M) = [[i, j, M[i, j]] for j in axes(M, 2) for i in axes(M, 1) if M[i, j] != 0]
    obj = merge(meta, Dict(
        "description" => "Floating-point diagnostic. Ring MPS psi(s_1..s_N) = Tr(A_{s_1}...A_{s_N})" *
                         " of the spin-1 Heisenberg ring, S^z basis s = -1, 0, 1; A[s] as sparse" *
                         " triplets [i, j, value] (1-based); A_s[i, j] != 0 only if" *
                         " charges_2q[j] = charges_2q[i] + 2s. multiplets_2j: number of SU(2)" *
                         " multiplets of virtual spin j (key 2j), from the charge multiplicities.",
        "D" => length(q2), "charges_2q" => q2, "multiplets_2j" => multiplet_content(q2),
        "A" => Dict("-1" => trip(A[1]), "0" => trip(A[2]), "1" => trip(A[3]))))
    open(io -> JSON3.write(io, obj), path, "w")
end

"Bond dimensions ≤ Dmax at which the Schmidt spectrum `S` has a relative gap > `ratio`."
multiplet_cuts(S; ratio=1.02) = [k for k in 1:length(S)-1 if S[k] > ratio * S[k+1]]

function main()
    BLAS.set_num_threads(2)
    Dmax = parse(Int, ARGS[1])
    outdir = length(ARGS) >= 2 ? ARGS[2] : joinpath(@__DIR__, "..", "results")
    Ns = length(ARGS) >= 3 ? parse.(Int, ARGS[3:end]) : [64, 128]
    targets = haskey(ENV, "TARGETS") ? parse.(Int, split(ENV["TARGETS"], ",")) : Int[]
    Random.seed!(1)
    println("VUMPS at D = $Dmax (random start)")
    AL, AR, C, e, err = vumps([randn(Dmax, Dmax) for _ in 1:3]; tol=1e-10)
    S = svdvals(C); S ./= norm(S)
    cuts = multiplet_cuts(S)
    println("Schmidt values: ", join((@sprintf("%.3e", x) for x in S), " "))
    println("multiplet-aligned bond dimensions: ", cuts)
    isempty(targets) && (targets = cuts[cuts.>=20])
    # A requested D that cuts a multiplet is replaced by the next smaller aligned one.
    targets = unique(maximum(cuts[cuts.<=D]) for D in targets)
    for D in sort(targets; rev=true)
        println("== D = $D")
        AL, AR, C, e, err = vumps(truncate_state(AL, C, D))
        A, q2, dev, viol = charge_basis(AL, C)
        Sd = svdvals(C); Sd ./= norm(Sd)
        @printf("e_inf = %.12f, grad = %.1e, charge deviation = %.1e, zeroed entries ≤ %.1e\n",
            e, err, dev, viol)
        println("multiplets (2j => count): ", sort(collect(multiplet_content(q2))))
        res = Dict{String,Any}()
        for N in Ns
            t = @elapsed En, v = ring_moments(A, q2, N; half=true)
            @printf("N = %4d: E = %.10f, E/N = %.10f, variance = %.6e, variance/N = %.3e (%.0f s)\n",
                N, En, En / N, v, v / N, t)
            res[string(N)] = Dict("energy" => En, "variance" => v)
            flush(stdout)
        end
        write_state(joinpath(outdir, "spin1_umps_D$D.json"), A, q2, Dict{String,Any}(
            "energy_per_site_infinite" => e, "vumps_gradient_norm" => err,
            "smallest_schmidt_value" => Sd[end], "ring" => res,
            "charge_rule_zeroed_max" => viol))
    end
end

(abspath(PROGRAM_FILE) == @__FILE__) && main()
