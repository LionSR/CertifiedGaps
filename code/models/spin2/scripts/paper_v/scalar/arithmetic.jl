const Q = Rational{BigInt}
const GRID = big(10)^14
const FINE = big(10)^22

function exact(s::AbstractString)
    if occursin('/', s)
        a, b = split(s, '/')
        return parse(BigInt, a)//parse(BigInt, b)
    end
    fields=split(s, '.')
    @assert 1<=length(fields)<=2
    parse(BigInt, join(fields))//big(10)^(length(fields)==2 ? length(last(fields)) : 0)
end
row(s) = exact.(split(s))
down(x, g = GRID) = fld(numerator(x)*g, denominator(x))//g
up(x, g = GRID) = -down(-x, g)

function exponential(y)
    x=Q(y)
    x < -40 && return (Q(0), 1//GRID)
    @assert x<=40
    x/=64
    p=Q(1)
    for k in 24:-1:1
        p=1+p*x/k
    end
    # The degree-24 Taylor remainder on [-5/8,5/8] is below 2/25!.
    eps=2//factorial(big(25))
    g=big(10)^27
    a, b=down(p-eps, g), up(p+eps, g)
    for _ in 1:6
        a, b=down(a^2, g), up(b^2, g)
    end
    down(a), up(b)
end

function series(y)
    x=abs(Q(y))
    @assert x<50
    p=h=Q(1)
    for i in 1:100
        h*=x/i
        p+=h
    end
    # Successive omitted terms have ratio < 1/2.
    q=p+2*h*x/101
    y<0 && ((p, q)=(1/q, 1/p))
    down(p, FINE), up(q, FINE)
end

function power(x, p, g = GRID)
    @assert x>=0 && p>0
    m, n=Int(numerator(p)), Int(denominator(p))
    z=Q(x)^m
    v=fld(numerator(z)*g^n, denominator(z))
    a, b=big(0), big(1)<<cld(ndigits(v; base = 2), n)
    while b-a>1
        mid=(a+b)>>1
        mid^n<=v ? (a=mid) : (b=mid)
    end
    @assert (a//g)^n <= z < (b//g)^n
    # steps.py takes a strict upper bound even at grid points.
    g==FINE && (a//g)^n==z ? a//g : b//g
end

function displacement(test)
    test(Q(1)) || return nothing
    a, b=big(0), GRID
    while b-a>1
        mid=(a+b)>>1
        test(mid//GRID) ? (b=mid) : (a=mid)
    end
    @assert test(b//GRID)
    b//GRID
end
