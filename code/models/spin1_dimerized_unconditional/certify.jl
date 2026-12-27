#!/usr/bin/env julia
# Generate the unconditional one-sided certificate and Lean 4 kernel witness data
# for the dimerized spin-1 Heisenberg chain at δ = 9/10.
include(joinpath(@__DIR__, "src", "Spin1DimerizedUnconditional.jl"))
using .Spin1DimerizedUnconditional
using Printf

t0 = time()
cert = generate_certificate(; write_lean = true)
dt = time() - t0
@printf("Generated %s and %s in %.2f s\n", CERT_PATH, LEAN_DATA_PATH, dt)
@printf("  δ = %s, n0 = %d, β0 = %s\n", cert["delta"], cert["n0"], cert["beta0"])
@printf("  εs = %s, εt = %s\n", cert["epsilon_s"], cert["epsilon_t"])
@printf(
    "  interval ≥ %s, chain ≥ %s\n",
    cert["interval_bound_decimal"], cert["gap_lower_bound_decimal"],
)
