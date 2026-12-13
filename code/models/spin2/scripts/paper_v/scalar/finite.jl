# Convexity reduces the maximum to two singlet endpoints and one recipient group.
mass(groups) = sum(d*w for (d, w) in groups)
function lift(total, p, u, cap, groups, g)
    room=total-mass(groups)
    @assert p>1 && 0<=u<=min(room, cap)
    function score(x, j)
        r=room-x
        (iszero(u) && g==GRID && iszero(cap) ? Q(0) : power(x, p, g))+sum(
            d*power(w+(i==j ? r/d : 0), p, g) for (i, (d, w)) in enumerate(groups)
        )
    end
    maximum(score(x, j) for x in (u, min(room, cap)), j in eachindex(groups))
end

function step(total, old, new, printed)
    n, b=old
    m, c, t, bound=new
    g=printed ? FINE : GRID
    ex=printed ? series : exponential
    groups=[(1, Q(0))]
    if n==m
        @assert c>b>0 && t>0
        lo, hi, v=TIME[n]
        @assert lo<=hi && v>=0
        if n<=80
            push!(groups, (2, first(ex(-b*TIME[n][4]))))
        end
        append!(groups, [(6, first(ex(-b*y))) for y in TIME[n][(end-1):end]])
        room=total-mass(groups)
        u=first(ex(-b*hi))
        if printed
            @assert first(ex(-b*lo+t))+first(ex(-b*hi-b*b*v/t))>room
            cap=last(ex(-b*lo+t))
        else
            a=last(ex(-b*lo))
            s=displacement(z->a*first(ex(z))+u*first(ex(-b*b*v/z))>room)
            cap=isnothing(s) ? room : up(a*last(ex(s)))
        end
        p=c//b
    else
        @assert b==c && n<m && iseven(n) && iseven(m)
        a, h=ex(-17*b//10^7)
        if b==32
            @assert t==0
            push!(groups, (6, down((a*W32)^n, g)))
            u=cap=Q(0)
        else
            lo, hi, v, r, s, w=SPACE[b]
            @assert 0<lo<=hi && v>=0 && t>0
            append!(groups, [(d, down((a*y)^n, g)) for (d, y) in ((2, r), (6, s), (6, w))])
            lo, hi=printed ? (lo*a, hi*h) : (down(lo*a), up(hi*h))
            room=total-mass(groups)
            ok(z) = (hi+z)^n+max(0, lo-v/z)^n>room
            z=printed ? t : displacement(ok)
            @assert isnothing(z) || ok(z)
            u=down(lo^n, g)
            cap=isnothing(z) ? room : up((hi+z)^n, g)
        end
        p=m//n
    end
    result=lift(total, p, u, cap, groups, g)
    @assert result<bound
    result
end

"""Replay the solver or verify the independent printed displacements of Appendix A."""
function finite(printed = false)
    a, c, x=Q.(SEED_CAPS)
    @assert a^2+2*c^2+6*x^2<=SEED_UPPER==exact("3.14204")<PATH[1][4]
    values=Q[PATH[1][4]]
    scores=Q[]
    for (old, new) in zip(PATH, PATH[2:end])
        z=step(last(values), old, new, printed)
        push!(scores, z)
        push!(values, printed ? new[4] : z)
    end
    @assert PATH[end-1][1:2]==(256, 32) && values[end-1]<exact("1.36")
    @assert PATH[end][1:2]==(256, 72)
    ex=printed ? series : exponential
    shifted=last(values)*last(ex(-(BULK-SHIFT)*256*72))
    @assert shifted<exact("1.06781664")<exact("1.068")
    (; values, scores, shifted = printed ? shifted : up(shifted))
end
