#!/usr/bin/env julia
# Verify the Kondo necklace certificates (--full also recomputes every ring spectrum).
include(joinpath(@__DIR__, "src", "KondoNecklace.jl"))
KondoNecklace.check(; full = "--full" in ARGS)
