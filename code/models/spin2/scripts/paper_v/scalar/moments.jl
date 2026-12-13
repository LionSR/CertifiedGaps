# The spectral JSON numbers represent binary64 values. Preserve each significand exactly.
struct Ball
    x::Q
    r::Q
    function Ball(x, r = 0)
        @assert r>=0
        new(Q(x), Q(r))
    end
end
Base.:+(a::Ball, b::Ball) = Ball(a.x+b.x, a.r+b.r)
Base.:*(a::Ball, b::Ball) = Ball(a.x*b.x, abs(a.x)*b.r+(abs(b.x)+b.r)*a.r)
Base.:*(a::Real, b::Ball) = Ball(a)*b
const SCALE=big(10)^36
function Base.:^(a::Ball, n::Int)
    @assert n>=1 && abs(a.x)>a.r
    l=down((abs(a.x)-a.r)^n, SCALE)
    h=up((abs(a.x)+a.r)^n, SCALE)
    Ball(sign(a.x)^n*(l+h)/2, (h-l)/2)
end

function sector_moments(a, n)
    m=a.n
    @assert m>=0
    z=e=s=Ball(0)
    m==0 && return z, e, s
    r=Q(get(a, :cut, 0.72))
    @assert 0<r<73//100
    low=Q(1)
    for mode in get(a, :modes, [])
        @assert length(mode)==5
        x, b, c, d, u=[Ball(pair...) for pair in mode]
        low=min(low, abs(x.x)-x.r-r)
        @assert abs(x.x)+x.r<1002//1000
        t=x^(n-4)
        y=t*x
        w=y*x
        z+=w*x*x
        e+=n*w*b
        s+=n*(w*c+2*y*(d+u)+(n-3)*t*b*b)
    end
    @assert low>0
    B, C, D=Q.(get(a, :norms, (7000, 70000, 70000)))
    @assert min(B, C, D)>=0
    h=isqrt(m)+1
    t=up(r^(n-4), SCALE)
    z+=Ball(0, m*t*r^4)
    e+=Ball(0, h*B*n*t*r^2)
    s+=Ball(0, n*t*(h*(C*r^2+2*D*r)+B^2*(n-3+2*r/low)))
    z, e, s
end

function assess(sectors, n)
    @assert n>=10 && iseven(n)
    z=e=s=Ball(0)
    for ((q, _), a) in sectors
        x, y, w=sector_moments(a, n)
        z+=(2*q+1)*x
        e+=(2*q+1)*y
        s+=(2*q+1)*w
    end
    @assert z.x>z.r
    x=e.x/z.x
    mu=Ball(x, (e.r+abs(x)*z.r)/(z.x-z.r))
    V=s+(-2*x)*e+x^2*z
    mu, (V.x+V.r)/(z.x-z.r)
end

function check_long(dir)
    sectors=Dict(
        (q, p)=>read_json(joinpath(dir, "$(q)_$(p).json")) for q in 0:12 for p in (1, -1)
    )
    @assert sum((2*q+1)*a.n for ((q, _), a) in sectors)==686^2
    seen=0
    for (key, a) in sectors
        @assert a.n>=0
        a.n==0 && continue
        @assert Q(a.cut)<73//100
        for mode in a.modes
            x, r=Q.(mode[1])
            b, e=Q.(mode[2])
            @assert 0<=min(r, e)<=max(r, e)<1 && r<999//10^12
            abs(x)+r<98//100 && continue
            seen+=1
            @assert key==(0, 1) && 9999//10000<x-r<=x+r<10001//10000
            @assert b+e < -(BULK-SHIFT)*(x+r)^2
        end
    end
    @assert seen==1
    for n in (160, 256)
        mu, v=assess(sectors, n)
        interval(n, mu.x, mu.r, v)
    end
end
