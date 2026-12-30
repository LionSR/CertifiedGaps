"""
    TrialEnergy

Exact Rayleigh quotient of an integer matrix-product state on the periodic Kondo necklace, hence a
rigorous upper bound on its ground energy whatever the origin of the state.

The ring of L cells is folded onto a line (cell j and cell L - 1 - j become neighbors), so that
every bond of the ring joins line positions at distance at most 2 and the state is an open MPS.
Its tensors have integer entries, and the contraction runs in `Nemo` integer matrices: no rounding.
"""
module TrialEnergy

using Nemo: ZZ, ZZMatrix, matrix, zero_matrix
using CertifiedGaps.ExactArithmetic: RationalBig

export folded_positions, energy_upper

"Line position (1-based) of each ring cell j = 0, ..., L-1."
folded_positions(L) = [2j < L ? 2j + 1 : 2 * (L - 1 - j) + 2 for j in 0:(L-1)]

# One-cell operators as (row, column, coefficient) in the cell basis of `KondoNecklace`
# (t up/down is the slow index, S up/down the fast one).
const ONE = [(s, s, 1) for s in 1:4]
const RAISE = [(1, 3, 1), (2, 4, 1)]                              # t^+
const LOWER = [(3, 1, 1), (4, 2, 1)]                              # t^-
const TWICE_TZ = [(1, 1, 1), (2, 2, 1), (3, 3, -1), (4, 4, -1)]   # 2 t^z

"4 S.t as an integer one-cell operator."
const FOUR_KONDO = [(1, 1, 1), (2, 2, -1), (3, 3, -1), (4, 4, 1), (2, 3, 2), (3, 2, 2)]

"Move the left environment across one site that carries the one-cell operator `op`."
function push_site(env, (A, T), op)
    right = [env * A[s] for s in 1:4]
    return sum(ZZ(c) * (T[a] * right[b]) for (a, b, c) in op)
end

"""
    energy_upper(tensors, D, J) -> RationalBig

`<psi|H|psi> / <psi|psi>` exactly, for `tensors[i][s]` the integer matrix of line position i and
local state s, and H the ring of `length(tensors)` cells with chain anisotropy D and coupling J.
"""
function energy_upper(tensors, D::RationalBig, J::RationalBig)
    L = length(tensors)
    iseven(L) && L >= 4 || throw(ArgumentError("need an even ring of at least 4 cells"))
    size(tensors[1][1], 1) == 1 && size(tensors[L][1], 2) == 1 ||
        throw(ArgumentError("the state must have trivial outer bonds"))
    den = 4 * denominator(D) * denominator(J)                     # den * H has integer entries
    int(x) = (isinteger(x) || error("$x is not an integer"); numerator(x))
    kondo = [(a, b, c * int(J * den / 4)) for (a, b, c) in FOUR_KONDO]
    terms = [(RAISE, LOWER, int(den // 2)), (LOWER, RAISE, int(den // 2)),
        (TWICE_TZ, TWICE_TZ, int(D * den / 4))]
    pos = folded_positions(L)
    bonds = [minmax(pos[j], pos[mod1(j + 1, L)]) for j in 1:L]
    norm, done = matrix(ZZ, 1, 1, [1]), zero_matrix(ZZ, 1, 1)
    pending = Tuple{Int,ZZMatrix,Vector{NTuple{3,Int}},BigInt}[]  # (last site, env, op, weight)
    for i in 1:L
        site = (tensors[i], transpose.(tensors[i]))
        new = push_site(done, site, ONE) + push_site(norm, site, kondo)
        for (last, env, op, w) in pending
            last == i && (new += ZZ(w) * push_site(env, site, op))
        end
        filter!(bond -> bond[1] != i, pending)
        pending = [(last, push_site(env, site, ONE), op, w) for (last, env, op, w) in pending]
        for (first, last) in bonds, (left, right, w) in terms
            first == i && !iszero(w) || continue
            push!(pending, (last, push_site(norm, site, left), right, w))
        end
        norm, done = push_site(norm, site, ONE), new
    end
    isempty(pending) || error("a bond was not closed")
    n = BigInt(norm[1, 1])
    n > 0 || error("the trial state is zero")
    return RationalBig(BigInt(done[1, 1]) // (n * den))
end

end
