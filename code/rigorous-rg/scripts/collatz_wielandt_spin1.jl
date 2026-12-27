# Floating-point diagnostic (not a certificate): Collatz–Wielandt lower bounds on the ground
# energy of the spin-1 Heisenberg ring.
#
# After the sublattice rotation S^± → -S^± on odd sites the Hamiltonian
#   H' = Σ_j [ S^z_j S^z_{j+1} - (S^+_j S^-_{j+1} + S^-_j S^+_{j+1})/2 ]
# has nonpositive off-diagonal entries in the S^z basis and is irreducible on the S^z_tot = 0
# sector, so for every entrywise positive vector v
#   min_i (H' v)_i / v_i  ≤  E₀  ≤  max_i (H' v)_i / v_i .
# The left inequality is a lower bound on E₀ from one matrix–vector product. Here everything is
# Float64; the script measures how tight the bound is, to decide whether an exact version is
# worth building.
#
# Usage: julia --project=code/julia code/rigorous-rg/scripts/collatz_wielandt_spin1.jl n [iters]
using LinearAlgebra, KrylovKit, Printf

"Basis of the S^z_tot = 0 sector: site values 0,1,2 ↔ m = -1,0,1, packed base 3."
function sz0_basis(n)
    states = UInt64[]
    function rec(pos, code, m)
        rem = n - pos
        abs(m) > rem && return
        if pos == n
            m == 0 && push!(states, code)
            return
        end
        for s in 0:2
            rec(pos + 1, code * 3 + UInt64(s), m + s - 1)
        end
    end
    rec(0, UInt64(0), 0)
    sort!(states)
end

"Apply H' to x (y = H' x) on the S^z_tot = 0 sector of the n-site ring."
function apply_h!(y, x, states, n)
    pw = [UInt64(3)^k for k in 0:n-1]
    Threads.@threads for i in eachindex(states)
        c = states[i]
        acc = 0.0
        diag = 0.0
        for j in 0:n-1
            k = (j + 1) % n
            sj = Int((c ÷ pw[j+1]) % 3)
            sk = Int((c ÷ pw[k+1]) % 3)
            diag += (sj - 1) * (sk - 1)
            # S^+_j S^-_k and S^-_j S^+_k; every nonzero spin-1 matrix element is √2·√2/2 = 1.
            if sj < 2 && sk > 0
                c2 = c + pw[j+1] - pw[k+1]
                acc -= x[searchsortedfirst(states, c2)]
            end
            if sj > 0 && sk < 2
                c2 = c - pw[j+1] + pw[k+1]
                acc -= x[searchsortedfirst(states, c2)]
            end
        end
        y[i] = diag * x[i] + acc
    end
    y
end

function main()
    n = parse(Int, ARGS[1])
    iters = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 200
    states = sz0_basis(n)
    dim = length(states)
    @printf("n = %d, dim(Sz=0) = %d\n", n, dim)
    op = x -> apply_h!(similar(x), x, states, n)
    vals, vecs, info = eigsolve(op, ones(dim) / sqrt(dim), 1, :SR; ishermitian=true,
        krylovdim=30, tol=1e-12, maxiter=300)
    e0 = vals[1]
    v = abs.(vecs[1])
    @printf("Lanczos E0 = %.12f, E0/n = %.12f, converged = %d\n", e0, e0 / n, info.converged)
    @printf("min |v| = %.3e, max |v| = %.3e\n", minimum(v), maximum(v))
    # Shifted power iteration improves both Collatz–Wielandt bounds monotonically.
    shift = 2.0 * n
    w = similar(v)
    for it in 0:iters
        apply_h!(w, v, states, n)
        r = w ./ v
        lo, hi = extrema(r)
        if it % 20 == 0 || it == iters
            @printf("iter %4d: CW lower %.10f  upper %.10f  (lower/n = %.10f, slack %.3e)\n",
                it, lo, hi, lo / n, e0 - lo)
        end
        @. v = shift * v - w
        v ./= maximum(v)
    end
end

main()
