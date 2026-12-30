#!/usr/bin/env julia
# Generate the Kondo necklace certificates: all points, or those whose indices are given.
include(joinpath(@__DIR__, "src", "KondoNecklace.jl"))
const K = KondoNecklace
const SELECTED = isempty(ARGS) ? eachindex(K.POINTS) : parse.(Int, ARGS)
foreach(i -> K.produce_point(K.POINTS[i]...), SELECTED)
all(p -> isfile(K.cert_path(p[1], p[2], p[3])), K.POINTS) && K.write_summary()
