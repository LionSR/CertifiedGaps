"""Exact scalar replay for Paper V, using the supplied matrix enclosures."""
module Scalar
using JSON3
include("../seed/caps.jl")
include("../transfer/limits.jl")
include("arithmetic.jl")
include("tables.jl")
include("moments.jl")
include("inputs.jl")
include("finite.jl")
include("continuation.jl")
end
