# Generator for the one-sided Ising seeds of METHOD.md, section 6. Untrusted: Lean checks every
# number it writes. For each point (g, h) and half length n it searches the seed temperature β,
# then writes `results/variational/ising/<point>.lean`, which `replay.jl` checks.
#   julia --project=code/julia code/models/lean_seeds/scripts/variational/generate.jl [g h n]
# Without arguments it writes every point of the table `POINTS`.
using CertifiedGaps, KrylovKit, LinearAlgebra, Printf, SparseArrays

"The chain search of the Lean library (`lean/scripts/chain_certificate.jl`), used read-only."
module Chain
include(joinpath(@__DIR__, "..", "..", "..", "..", "lean", "scripts", "chain_certificate.jl"))
end

const R = Rational{BigInt}
const OUT = joinpath(@__DIR__, "..", "..", "results", "variational", "ising")
const VBITS = 28                 # bits per entry of the trial vector
const EXPK = 8192                # power in the rational lower bound on e^{-z}
const GS = R[1//4, 1//2, 3//4, 1, 3//2, 2]
const HS = R[1//20, 1//10, 1//4, 1//2, 1]

nbits(x) = ndigits(x; base = 2)
"Smallest decimal with `d` significant digits that is ≥ x > 0."
function round_up(x::R, d)
    e = d - 1 - floor(Int, log10(BigFloat(x)))
    return ceil(BigInt, x * R(10)^e) // R(10)^e
end

"The nonnegative integer matrix P = L(q + B) - q H of the ring of `L` sites."
function shifted_matrix(q, G, B, L)
    I_, J_, V_ = Int[], Int[], Int[]
    bit(s, j) = (s >> j) & 1
    for s in 0:(2^L - 1)
        d = sum((bit(s, j) == bit(s, (j + 1) % L) ? 2q : 0) + (bit(s, j) == 1 ? 0 : 2B)
                for j in 0:(L - 1))
        push!(I_, s + 1); push!(J_, s + 1); push!(V_, d)
        for j in 0:(L - 1)
            push!(I_, s + 1); push!(J_, (s ⊻ (1 << j)) + 1); push!(V_, G)
        end
    end
    return sparse(I_, J_, V_, 2^L, 2^L)
end

"Seed temperature on the grid ℕ/8 with the best Float64 gap bound, and its spatial defect."
function best_beta(q, small, top, cst)
    logz(p, β) = β / q * maximum(p) + log(sum(x -> exp(β / q * (x - maximum(p))), p))
    pick = nothing
    for β in 1:0.125:30
        s = max(-expm1(β / q * top - 2logz(small, β)), 1e-300)
        s < 0.1 || continue
        b = certified_gap_bound(s, 1 - (1 - s)^2, β).bound
        b !== nothing && (pick === nothing || b > pick.gap) && (pick = (; β = R(β), s, gap = b))
    end
    return pick
end

"""
The upper bound Z_n(β) ≤ e^{βC} T of `partition_le`, by the integer arithmetic of `traceCheck`:
`2^(k+1)` is the power, `keep` the number of bits kept in the row sums.
"""
function small_ring(q, G, B, n, P, β, k, keep)
    a, p0 = β // (q * big(2)^(k + 1)), n * (2q + 2B + G)
    y = a * p0
    co = [1 - y + y^2 // 2 - y^3 // 6 + y^4 // 24, a * (1 - y + y^2 // 2 - y^3 // 6),
        a^2 // 2 * (1 - y + y^2 // 2), a^3 // 6 * (1 - y), a^4 // 24]
    all(>(0), co) || return nothing                      # natural coefficients need y < 1
    D = lcm(denominator.(co))
    cs = BigInt.(D .* co)
    Id = Matrix{BigInt}(I, 2^n, 2^n)
    A = foldr((c, X) -> c * Id + P * X, cs; init = zero(Id))
    b = foldr((c, x) -> c + p0 * x, cs; init = big(0))
    W = max(2(keep + 1), nbits(b)) + 2
    es, E = Int[], big(0)
    for i in 1:k
        2nbits(b) <= W || (W = 2nbits(b))
        e = max(0, nbits(b * b) - keep)
        push!(es, e)
        A = (A * A) .÷ big(2)^e .+ 1
        b = b * b ÷ big(2)^e + 2^n
        E += e * big(2)^(k - i + 1)
    end
    T = round_up(sum(A .* transpose(A)) * big(2)^E // D^(2^(k + 1)), 18)
    return (; a, cs, D, W, es, T)
end

"The rate conditions of `ChainCertificate.Valid` solved for `r`, rounded down to 6 digits."
function best_rate(s, t, ε)
    J = length(s) - 1
    z = [BigFloat(Chain.z(s[j], t[j])) for j in 1:J]
    r = min((1 / (5BigFloat(ε)))^(1 / big(2.0)^J),
        minimum(((1 - z[j]) / z[j])^(1 / big(2.0)^(j - 1)) for j in 1:J))
    return Chain.round_down(R(r * (1 - big"1e-20")), 6)
end

"Blocks of `2^c` entries of `v`, packed with `VBITS` bits each, in rows of 16 blocks."
function pack(v, c)
    blocks = [sum(v[i + j] << (VBITS * (j - 1)) for j in 1:(2^c)) for i in 0:(2^c):(length(v) - 1)]
    rows = [join(("0x" * string(x; base = 16) for x in blocks[i:(i + 15)]), ",\n     ")
            for i in 1:16:length(blocks)]
    return "[[" * join(rows, "],\n    [") * "]]"
end

literal(x::Rational) = replace(string(x), r"//1$" => "", "//" => " / ")
under(x) = replace(literal(x), " / " => "_")
pointname(g, h) = "g_$(under(g))_h_$(under(h))"

function generate(g::R, h::R, n::Int)
    q = Int(lcm(denominator(g), denominator(h)))
    G, B = Int(q * g), Int(q * h)
    P = shifted_matrix(q, G, B, n)
    small = eigvals(Symmetric(Matrix{Float64}(P)))
    Q = shifted_matrix(q, G, B, 2n)
    tops, vecs, _ = eigsolve(Float64.(Q), ones(4^n), 1, :LR; ishermitian = true, tol = 1e-13,
        krylovdim = 60)
    v = abs.(vecs[1])                                    # Perron vector: one sign
    v = round.(BigInt, v ./ maximum(v) .* (2^VBITS - 1))
    κ₂ = big(10)^16
    κ₁ = floor(BigInt, dot(v, Q * v) * κ₂ // dot(v, v) - 1 // 10)
    p0 = n * (2q + 2B + G)
    # The energy unit is 1/q and P = L(q + B) - qH, so weights are e^{βp/q}.
    pick = best_beta(q, small, tops[1], p0)
    pick === nothing && return println("$(pointname(g, h)) n=$n: no admissible one-sided seed")
    β = pick.β
    keep = pick.s < 1e-6 ? 90 : 48
    z = β * (2p0 - κ₁ // κ₂) // q
    u = z / EXPK
    low = 1 - u + u^2 / 2 - u^3 / 6 + u^4 / 24 - u^5 / 120 - u^6 / 600
    # The power, rounded down to 400 bits; dividing the integer powers avoids huge gcds.
    low = div(numerator(low)^EXPK << 400, denominator(low)^EXPK) // big(2)^400
    local up, s
    for k in 5:14                                        # until the Taylor error is negligible
        up = small_ring(q, G, B, n, BigInt.(Matrix(P)), β, k, keep)
        up === nothing && continue
        s = round_up(1 - low / up.T^2, 6)
        s < 1.1pick.s && break
    end
    t = round_up(1 - (1 - s)^2, 6)
    cert = nothing
    for J in 2:9
        c = Chain.chain(s, t, J, 6)
        c === nothing && error("inadmissible defects")
        ε = max(c[1][end], c[2][end])
        ε <= 1 // 100 || continue
        r = best_rate(c..., ε)
        (cert === nothing || r > cert.r) && (cert = (; s = c[1], t = c[2], ε, r))
    end
    Chain.valid(cert.s, cert.t, cert.r, cert.ε) || error("invalid chain")
    k, l = length(up.es), 2n - 8
    mkpath(OUT)
    write(joinpath(OUT, pointname(g, h) * ".lean"), """
module

public import OneSided

/-! Generated by `scripts/variational/generate.jl`: the longitudinal Ising chain at
`g = $(literal(g))`, `h = $(literal(h))`, with its seed `(n₀, β₀) = ($n, $(literal(β)))` proved
in Lean. -/

@[expose] public section

open CertifiedGaps OneSided

set_option maxRecDepth 100000

namespace OneSided.$(pointname(g, h))

/-- The trial vector on the ring of $(2n) sites. -/
def V : List (List ℕ) :=
   $(pack(v, l))

def D : ℕ := $(up.D)
def T : ℚ := $(Chain.lean(up.T))
def τ : ℕ := (T * D ^ 2 ^ $(k + 1)).floor.toNat

def cert : ChainCertificate where
$(Chain.lean_list("s", cert.s))
$(Chain.lean_list("t", cert.t))
  r := $(Chain.lean(cert.r))
  ε := $(Chain.lean(cert.ε))

theorem trace : traceCheck $q $G $B $n $(up.W) τ $(up.es)
    [$(join(up.cs, ", "))] = true := by
  decide +kernel

theorem rayleigh : rayleighCheck $q $G $B $(2n) $VBITS $l V $κ₁ $κ₂ = true := by
  decide +kernel

/-- **Unconditional gap.** Every even ring of `L ≥ $n` sites has a unique ground state and
`Δ_L > log r / β₀ ≈ $(@sprintf("%.4f", log(BigFloat(cert.r)) / β - 5e-5))`. -/
theorem gap {L : ℕ} (hL : $n ≤ L) (hLe : Even L) :
    GapGT ((IsingLongitudinal.model ($(literal(g))) ($(literal(h)))).spectrum L)
      (Real.log ($(Chain.lean(cert.r))) / ($(literal(β)))) := by
  have h := gap_of_checks $q $G $B $n $(up.W) $k τ $VBITS $l V $κ₁ $κ₂ $EXPK D
    $(join(up.cs, " "))
    $(up.es) ($(literal(β)))
    ($(literal(up.a))) T ($(Chain.lean(s))) cert
    (by decide) (by decide) (by decide) (by decide) (by decide +kernel) (by decide)
    (by decide +kernel) (by decide +kernel) (by decide +kernel) (by decide +kernel) rfl trace
    (by decide +kernel) rayleigh (by decide +kernel) (by decide +kernel) (by decide +kernel)
    (by decide +kernel) (by decide +kernel) (by decide +kernel) hL hLe
  have e1 : ((($G : ℕ) : ℝ) / (($q : ℕ) : ℝ)) = $(literal(g)) := by norm_num
  have e2 : ((($B : ℕ) : ℝ) / (($q : ℕ) : ℝ)) = $(literal(h)) := by norm_num
  have e3 : ((cert.r : ℚ) : ℝ) = $(Chain.lean(cert.r)) := by norm_num [cert]
  simp only [M, e1, e2, e3] at h
  convert h using 2
  norm_num

end OneSided.$(pointname(g, h))

#print axioms OneSided.$(pointname(g, h)).gap
""")
    @printf("%-16s n=%d β=%-7s s=%.3g (ideal %.3g) k=%d W=%d gap > %.5f\n", pointname(g, h), n,
        literal(β), s, pick.s, k, up.W, log(BigFloat(cert.r)) / β)
end

setprecision(BigFloat, 256)
if length(ARGS) == 3
    generate(Chain.parse_rational(ARGS[1]), Chain.parse_rational(ARGS[2]), parse(Int, ARGS[3]))
else
    for g in GS, h in HS
        generate(g, h, 6)
    end
end
