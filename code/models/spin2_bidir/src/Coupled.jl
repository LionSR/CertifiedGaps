# The same singlet eigenvalue which limits the Temple displacement also
# consumes mass in the convex lifting problem. Keep it in the first group.
function coupled_lift(total, p, leading, groups, head, forced; pieces = 8)
    @assert pieces > 0 && first(groups) == (1, 0)
    room = total-Scalar.mass(groups)
    @assert 0 < leading <= room
    excluded(z) = first(head(z))+forced(z) > room
    z = Scalar.displacement(excluded)
    cap = isnothing(z) ? room : last(head(z))
    separate = Scalar.lift(total, p, leading, cap, groups, Scalar.GRID)
    isnothing(z) && return (; separate, coupled = separate)

    # The first interval includes displacements below zero. In any later
    # interval its left endpoint forces a lower bound on both singlets.
    scores = RationalBig[]
    for j in 1:pieces
        a, b = (j-1)*z/pieces, j*z/pieces
        u = j == 1 ? leading : max(leading, Scalar.down(first(head(a))))
        w = j == 1 ? zero(RationalBig) : Scalar.down(forced(a))
        u+w > room && continue
        required = copy(groups)
        required[1] = (1, w)
        push!(scores, Scalar.lift(total, p, u, last(head(b)), required, Scalar.GRID))
    end
    return (; separate, coupled = min(separate, maximum(scores)))
end

"""
Propagate one projected thermal step given enclosures on a singlet trial
and upper bounds on the charged energies, all at the comparison shift.
"""
function thermal(total, b, c, row; pieces = 8)
    @assert 0 < b < c && length(row) in (5, 6)
    lo, hi, v = row
    @assert lo <= hi && v >= 0
    groups = [(1, zero(RationalBig))]
    ex = Scalar.exponential
    length(row) == 6 && push!(groups, (2, first(ex(-b*row[4]))))
    for y in row[(end-1):end]
        push!(groups, (6, first(ex(-b*y))))
    end
    u = first(ex(-b*hi))
    l, h = ex(-b*lo)
    function head(z)
        a, d = ex(z)
        return Scalar.down(l*a), Scalar.up(h*d)
    end
    forced(z) = Scalar.down(u*first(ex(-b*b*v/z)))
    return coupled_lift(total, c//b, u, groups, head, forced; pieces)
end
