# Review 04: exact rational recomputation of the constants of
# `D100.Inputs.biquadratic_upper_decimal` (CertifiedGroundStates/SpinOneBiquadraticD100.lean) and of the
# string-order theorems in CertifiedGroundStates/SpinOneTrialD100.lean, and a check that the decimals in the
# Lean hypotheses are the outward-rounded decimals of the stored result files, and that the
# hashes recorded in the result files are those of the present scripts and tensor files.
#
# Usage: julia --project=code/julia code/rigorous-rg/scripts/review/review04_arithmetic.jl
using JSON3, SHA, Printf

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
res(f) = JSON3.read(read(joinpath(ROOT, "results", f), String))
lean(f) = read(joinpath(ROOT, "..", "lean", "CertifiedGroundStates", f), String)
sha(p) = bytes2hex(sha256(read(p)))
q(s::AbstractString) = (neg = startswith(s, "-"); t = lstrip(s, '-'); i = findfirst('.', t);
    v = parse(BigInt, replace(t, "." => "")) // big(10)^(length(t) - i); neg ? -v : v)
ok = Ref(true)
check(name, c) = (ok[] &= c; println(c ? "  ok    " : "  FAIL  ", name))

# ---- biquadratic -----------------------------------------------------------------------------
println("Biquadratic bound")
mom = res("spin1_umps_D100_moments.json")
dens = res("spin1_umps_D64_energy_density.json")
src = lean("SpinOneBiquadraticD100.lean")
chain = lean("SpinOneTrialD100.lean")
ell = q("-179.3899582340")            # Inputs.lower_128 (Lean-proved lower bound on E₀(128))
check("Lean lower_128 constant present", occursin("(-179.3899582340 : ℝ) ≤ spectrum 128 m", chain))
check("ℓ is below the trial energy at 128 sites", ell <= q(String(mom.lengths[Symbol(128)].e_lo)))
u40 = String(dens.log2_lengths[Symbol(40)].per_site_hi)
check("2^40 energy per site in Lean = per_site_hi of the D64 file ($u40)",
    occursin("($u40) * (2 ^ 40 : ℕ)", src))
u = q("-1.4014840336")
check("u: $u40 + 3/2^40 ≤ -1.4014840336", q(u40) + 3 // big(2)^40 <= u)
for M in (20000, 10000, 5000)
    r = res("spin1_umps_D100_biquadratic_M$M.json").lengths[Symbol(128)]
    elo, ehi, V = q(String(r.e_lo)), q(String(r.e_hi)), q(String(r.V))
    lam, L1 = 1 // big(M), 128
    tmin = ehi - (ell - 4 * lam * L1)
    gapl = 3 // 20 - 3 * lam * L1
    if tmin < gapl
        a = elo - V / (gapl - tmin)
        bound = (u - a / L1) / lam
        @printf("  M = %5d: t_min = %.10f, gap' = %.4f, a = %.10f, bound = %.7f,", M,
            Float64(tmin), Float64(gapl), Float64(a), Float64(bound))
        @printf(" trial value (E_H - E_λ)/(λ L) ≈ %.6f\n",
            Float64((q(String(mom.lengths[Symbol(128)].e_hi)) - elo) / lam / L1))
    else
        @printf("  M = %5d: no certificate (t_min = %.6f ≥ gap' = %.6f)\n", M, Float64(tmin),
            Float64(gapl))
    end
    if M == 20000
        for s in (String(r.e_lo), String(r.e_hi))
            check("Lean hypothesis uses $s", occursin("($s : ℝ)", src))
        end
        check("Lean hypothesis uses V = $(r.V)", occursin("($(r.V) : ℝ)", src))
        t = q("0.0104296536")
        check("t_min ≤ t = 0.0104296536 < 3/20 − 3λL₁", tmin <= t < gapl)
        aL = elo - V / (gapl - t)
        b = (u - aL / L1) / lam
        @printf("  Lean constants: (u − a/L₁)/λ = %.9f\n", Float64(b))
        check("(u − a/L₁)/λ ≤ 2.3716", b <= q("2.3716"))
        check("... and > 2.3715 (the constant cannot be lowered to 2.3715)", b > q("2.3715"))
    end
    check("M = $M: script hash recorded = present biquadratic_moments_arb.jl",
        String(res("spin1_umps_D100_biquadratic_M$M.json").script_sha256) ==
        sha(joinpath(ROOT, "scripts", "biquadratic_moments_arb.jl")))
    check("M = $M: helper hash recorded = present umps_moments_arb.jl",
        String(res("spin1_umps_D100_biquadratic_M$M.json").helpers_sha256) ==
        sha(joinpath(ROOT, "scripts", "umps_moments_arb.jl")))
    check("M = $M: tensor file hash",
        String(res("spin1_umps_D100_biquadratic_M$M.json").tensor_file_sha256) ==
        sha(joinpath(ROOT, "results", "spin1_umps_D100.json")))
    # outward rounding of the stored ball: the decimal interval must contain ball / M
    ball = match(r"\[(-?[\d.]+) \+/- ([\d.e-]+)\]", String(r.scaled_energy_ball))
    mid = q(ball[1]) / M
    check("M = $M: e_lo ≤ ball/M ≤ e_hi and width 1e-10",
        elo <= mid <= ehi && ehi - elo == 1 // big(10)^10)
    vb = match(r"\[(-?[\d.]+) \+/- ([\d.e-]+)\]", String(r.scaled_variance_ball))
    check("M = $M: variance_lower ≤ ball/M² ≤ V",
        q(String(r.variance_lower)) <= q(vb[1]) / M^2 <= V)
end
check("moments file hash in the Lean header",
    occursin(sha(joinpath(ROOT, "results", "spin1_umps_D100_moments.json")), chain))
for L in (56, 64, 128, 256, 512, 1024)
    r = mom.lengths[Symbol(L)]
    check("Inputs.trial$L = moments file",
        occursin("TrialBounds $L (ψ $L) ($(r.e_lo)) ($(r.e_hi)) $(r.V)", chain))
end
check("density file: script hash", String(dens.script_sha256) ==
    sha(joinpath(ROOT, "scripts", "energy_density_arb.jl")))
check("density file: tensor hash", String(dens.tensor_file_sha256) ==
    sha(joinpath(ROOT, "results", "spin1_umps_D64.json")))

# ---- string order ----------------------------------------------------------------------------
println("String order")
so = res("spin1_umps_D100_string_order.json")
check("string file: script hash", String(so.script_sha256) ==
    sha(joinpath(ROOT, "scripts", "string_order_arb.jl")))
check("string file: tensor hash", String(so.tensor_file_sha256) ==
    sha(joinpath(ROOT, "results", "spin1_umps_D100.json")))
flat = replace(chain, r"\s+" => " ")
for L in (64, 128, 256, 512, 1024)
    r = so.lengths[Symbol(L)]
    for (nm, key) in (("string_lo", r.string_lo), ("string_hi", r.string_hi), ("zz_lo", r.zz_lo),
        ("zz_hi", r.zz_hi))
        pat = "$nm$L : .{0,120}?\\(" * replace(String(key), "." => "\\.") * " : ℝ\\)"
        check("SzInputs.$nm$L = $key", occursin(Regex(pat), flat))
    end
    # weight w and s from the Lean text
    w = q(match(Regex("Certified $L \\(ψ $L\\) \\(-[\\d.]+\\) \\(-[\\d.]+\\) ([\\d.]+)"), flat)[1])
    m = match(Regex("certified_$L\\.string_order h\\.chain\\.trial$L\\.pos " *
                    "\\(s := ([\\d.]+)\\)"), flat)
    s = q(m[1])
    d = 2s + 2w
    thm = match(Regex("theorem SzInputs\\.string_order_$L .*? " *
                      "\\(([-\\d.]+) : ℝ\\) ≤ .*? ≤ ([-\\d.]+) ∧ " *
                      "\\(([-\\d.]+) : ℝ\\) ≤ .*? ≤ ([-\\d.]+) := by"), flat)
    slo, shi, zlo, zhi = q.(String.(thm.captures))
    check("L = $L: w ≤ s², and the four theorem constants are implied (2s + 2w = $(Float64(d)))",
        w <= s^2 && slo <= q(String(r.string_lo)) - d && shi >= q(String(r.string_hi)) + d &&
        zlo <= q(String(r.zz_lo)) - d && zhi >= q(String(r.zz_hi)) + d)
    @printf("    string ∈ [%.10f, %.10f], zz ∈ [%.10f, %.10f], slack of s: %.2e\n", Float64(slo),
        Float64(shi), Float64(zlo), Float64(zhi), Float64(s - sqrt(BigFloat(w))))
end
println(ok[] ? "ALL CHECKS PASS" : "SOME CHECK FAILED")

# ---- consistency of the three production runs with the Heisenberg moments -----------------------
# For a fixed state, M·E_λ = M⟨H⟩ − ⟨B⟩ is affine in M and M²·var_λ = M² var(H) − 2M cov + var(B)
# is quadratic in M, so the three stored runs (M = 5000, 10000, 20000) determine ⟨H⟩ and var(H),
# which must agree with the separately computed (and separately reviewed) moments file.
println("Cross-check of the bond-dimension-100 runs at 128 sites (ball midpoints)")
let
    mid(s) = q(match(r"\[(-?[\d.]+) \+/-", String(s))[1])   # midpoints without exponent
    run(M) = res("spin1_umps_D100_biquadratic_M$M.json").lengths[Symbol(128)]
    Ms = (5000, 10000, 20000)
    S = Dict(M => mid(run(M).scaled_energy_ball) for M in Ms)
    W = Dict(M => mid(run(M).scaled_variance_ball) for M in Ms)
    a1, a2 = (S[10000] - S[5000]) / 5000, (S[20000] - S[10000]) / 10000
    eH = mid(mom.lengths[Symbol(128)].energy_ball)
    @printf("  <H> from M = 5000, 10000:  %.20f\n", BigFloat(a1))
    @printf("  <H> from M = 10000, 20000: %.20f\n", BigFloat(a2))
    @printf("  moments file:              %.20f\n", BigFloat(eH))
    check("energies affine in M and equal to the moments file to 1e-25",
        abs(a1 - a2) < 1 // big(10)^25 && abs(a1 - eH) < 1 // big(10)^25)
    b = 10000 * a1 - S[10000]
    @printf("  <B>/L in the stored state = %.12f\n", Float64(b / 128))
    vH = ((W[20000] - W[10000]) - 2 * (W[10000] - W[5000])) / (3 * big(10)^8 - 15 * big(10)^7)
    @printf("  var(H) from the three runs: %.15e (moments file: variance in [%s, %s])\n",
        Float64(vH),
        mom.lengths[Symbol(128)].variance_lower, mom.lengths[Symbol(128)].V)
    check("var(H) from the three runs inside the moments-file enclosure (to 1e-20)",
        q(String(mom.lengths[Symbol(128)].variance_lower)) - 1 // big(10)^20 <= vH <=
        q(String(mom.lengths[Symbol(128)].V)) + 1 // big(10)^20)
end
println(ok[] ? "ALL CHECKS PASS (including the cross-check)" : "SOME CHECK FAILED")
