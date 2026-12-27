#!/usr/bin/env julia
# Verify the unconditional one-sided certificate for the dimerized spin-1 Heisenberg chain.
include(joinpath(@__DIR__, "src", "Spin1DimerizedUnconditional.jl"))
using .Spin1DimerizedUnconditional
using Printf

full = "--full" in ARGS
t0 = time()
res = check_certificate(; full = full)
dt = time() - t0
@printf(
    "PASS (%s, %.2f s): δ = %s, n0 = 2, β0 = %s, εs = %.8f, εt = %.8f",
    full ? "full" : "fast", dt,
    string(res.delta), string(res.beta0),
    Float64(res.s_rat), Float64(res.t_rat),
)
@printf(", interval ≥ %.9f, chain ≥ %.9f\n", Float64(res.interval_bound), Float64(res.chain_bound))
