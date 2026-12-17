function scale(z, c, extra = 0)
    c==1 && extra==0 && return z
    iszero(c) && extra==0 && return nothing
    a = round(Int64, F(c)*(1<<60))
    @assert abs(big(a))<big(1)<<63
    r = cld(abs(a)*z.rad+(1+extra)*(z.rad+z.nm), 1<<60)
    pack(widemul.(z.x, a), z.e-60, r)
end

function blend(seq)
    v = Ball[z for z in seq if !isnothing(z)]
    isempty(v) && return nothing
    all(z->iszero(z.nm), v) && return add(v)
    # Omit negligible centers only after charging their full norm to the radius.
    h = maximum(z.e for z in v if z.nm>0)-60
    low(z) = z.nm>0 && z.e<h
    out = add(filter(!low, v))
    radius(out, out.rad+sum((z.nm+z.rad for z in v if low(z)); init = big(0)))
end

fu(q, p, m) = factor(q, p, :U, m, 1)
fv(q, p, m) = factor(q, p, :V, m, -1)
fo(q, p, m, a) = factor(q, p, :G, m, a)
weight(q, p) = sum(parity(m)*fu(q, p, m)*fv(p, q, m-1) for m in (-q):q)
function angular_weight(q, r, s, t, joint)
    w = F(0)
    for m in (-q):q, a in -1:1
        z = joint ? fv(s, t, m-a-1)*fo(t, q, m-a, -a) : fo(s, t, m-a-1, -a)*fv(t, q, m-1)
        w+=parity(m)*fo(q, r, m, a)*fu(r, s, m-a)*z/(a==0 ? 1 : 2)
    end
    w
end

function joint_link(L, q)
    C = blend(scale(L.UV[q, p, q], weight(q, p)) for p in L.neighbors[q])
    terms = [scale(L.E[q]*C*L.E[q], 19//4)]
    for r in L.neighbors[q], t in L.neighbors[q]
        B = blend(
            scale(L.UV[r, s, t], angular_weight(q, r, s, t, true)) for
            s in L.neighbors[r] if adj(s, t)
        )
        isnothing(B) || push!(terms, L.O[q, r]*B*L.O[t, q])
    end
    C, blend(terms)
end

function single_link(L, q, p)
    C = scale(L.U[q, p], weight(q, p))
    terms = Ball[]
    isnothing(C) || push!(terms, scale(L.E[q]*C*L.E[p], 19//4))
    for s in L.neighbors[p]
        B = blend(
            scale(L.OU[q, r, s], angular_weight(q, r, s, p, false)) for
            r in L.neighbors[q] if adj(s, r)
        )
        isnothing(B) || push!(terms, B*L.O[s, p])
    end
    C, blend(terms)
end


# Machin's identity, followed by degree-71 Taylor polynomials. Charge
# an extra 2^-60 in scale for every non-quarter-turn phase component.
atan_inv(t) = sum(parity(j)//((2j+1)*big(t)^(2j+1)) for j in 0:31)
const PI_APPROX = 16*atan_inv(5)-4*atan_inv(239)
const PI_GRID = round(BigInt, PI_APPROX*(big(1)<<90))//(big(1)<<90)

# The alternating remainders bound the error in π. Both sine and cosine
# are 1-Lipschitz and the reduced angle lies in [0,2π].
let
    rem = 16//(65*big(5)^65)+4//(65*big(239)^65)
    angle_error = 2*(abs(PI_APPROX-PI_GRID)+rem)
    @assert 0 < 2*PI_GRID < 63//10
    taylor_error = (big(63)//10)^72/factorial(big(72))
    @assert angle_error+taylor_error+pow2(-71)<pow2(-60)
end

const PHASE = Dict{PairKey,Tuple{F,F}}()
function phase(n, r)
    get!(PHASE, (n, r)) do
        if mod(2r, n)==0
            t = parity(r)
            return ((t, 0), (0, t), (-t, 0), (0, -t))[mod(2r÷n, 4)+1]
        end
        grid = big(1)<<70
        x = PI_GRID*mod(r, 2n)/n
        t = F(1)
        a = [t, F(0)]
        for j in 1:71
            t = t*x/j
            a[mod(j, 2)+1]+=parity(j÷2)*t
        end
        Tuple(parity(r)*round(BigInt, v*grid)//grid for v in a)
    end
end

function mix(n, k, terms...; both = true)
    re = Union{Nothing,Ball}[]
    im = similar(re, 0)
    for (r, (x, y)) in terms
        a, b = phase(n, k*r)
        extra = Int(mod(2r, n)!=0)
        if !isnothing(x)
            push!(re, scale(x, a, extra))
            both && push!(im, scale(x, b, extra))
        end
        if !isnothing(y)
            push!(re, scale(y, -b, extra))
            both && push!(im, scale(y, a, extra))
        end
    end
    blend(re), blend(im)
end

left(M, U) = map(x->isnothing(x) ? nothing : M*x, U)
right(U, M) = map(x->isnothing(x) ? nothing : x*M, U)
function paired(A, B)
    (isnothing(A)||isnothing(B)) && return F(0), F(0)
    x, e = pairing(A, B)
    x, e//ONE
end
