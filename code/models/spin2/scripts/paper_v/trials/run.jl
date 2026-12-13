# Julia replay of the short, medium and twists stages of the Paper V supplement.
# Original notice supplied with those stages
# Copyright (c) 2026 Sirui Lu
#
# Permission is hereby granted, free of charge, to any person obtaining a copy of this software
# and associated documentation files (the "Software"), to deal in the Software without
# restriction, including without limitation the rights to use, copy, modify, merge, publish,
# distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the
# Software is furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all copies or
# substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING
# BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
# NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM,
# DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.


# julia --project=code/julia run.jl /path/to/Spin2Proof short|medium|twists|filters [lengths...]
# The archive is read-only. "filters" skips matrix replay and assumes the stored moments.
module PaperVTrials
using JSON3, LinearAlgebra
include("arithmetic.jl")
include("coefficients.jl")
include("clusters.jl")
include("moments.jl")
include("medium.jl")
include("angular.jl")
include("insertion.jl")
include("twists.jl")

"""Replay the chosen trial stage with exact integer and rational arithmetic."""
function main(args)
    @assert Sys.WORD_SIZE==64 && length(args)>=2
    root, stage = args
    all_lengths = Dict(
        "short"=>[16, 24, 36],
        "medium"=>[54, 80],
        "twists"=>[160, 256],
        "filters"=>[16, 24, 36, 54, 80],
    )
    choices = all_lengths[stage]
    lengths = length(args)>2 ? parse.(Int, args[3:end]) : choices
    @assert lengths ⊆ choices
    if stage=="twists"
        verify_twists(root, lengths)
    else
        for n in lengths
            singlet(root, n; readback = stage=="filters")
        end
    end
end


abspath(PROGRAM_FILE)==(@__FILE__) && main(ARGS)
end
