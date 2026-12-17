"""Check the two comparisons of Section VII and both twist tests of Section VIII."""
function continuation()
    a, w, b=row(".085 .8 .377")
    @assert 1+a*w==exact("1.068")
    @assert (1+a*w)^4-1<b*w && a*w^2/2+b^2<2*a
    @assert b*last(exponential(27//8))/2<6 && 2//648>exact(".003019921")
    delta=Q(1//100)
    N=[256, 384, 576, 864, 1296, 1944, 2916, 4374]
    U=row("1.068 1.0501251 1.030262 1.0133974 1.0037288 1.0005254 1.0000273 1.00000042")
    w=exact(".0000042")
    @assert first(U)==exact("1.068") && length(N)==length(U)==8 && minimum(U)>1
    @assert 0<w<1//40 && last(U)==1+w/10 && all(2*N[2:end] .== 3*N[1:(end-1)])
    lower(x, p) = power(x, p)-1//GRID
    gaps=Q[]
    for j in 2:8
        p=3//2
        r=j==8 ? 2//1 : p
        v=j==8 ? 1+w^2/10 : U[j+1]
        H=power(U[j-1], p*r)
        c=lower(v, 1/(p*r))
        @assert H<2*c
        gap=lower(U[j], r)-power(v, 1/r)-power(max(0, H-c), p)
        @assert gap>exact(".000000014")
        push!(gaps, gap)
    end
    x=Q(1//40)
    @assert (1+x/10)^4-1<exact(".402")*x && x^2/20+exact(".402")^2<1//5
    @assert (1+x/10)^6-1<x && first(exponential(-delta*72*N[end]/256))>=w
    for j in 1:7
        @assert power(U[j], 11//2)-1<first(exponential(-delta*72*N[j]/256))
    end
    @assert 2*N[1]==512 && 11*N[1]//4==704 && last(exponential(27//11))<12
    @assert (8//11)*(power(exact("1.36"), 11//4)-1)*last(exponential(3//2)) <
            6*first(exponential(-32*delta))
    # Optional four-site transverse norm improvement.
    @assert (exact("17.27")^2-173)^2>15633 && (22//7)^2*exact("17.27")/8<64//3
    @assert (8//11)*(power(U[1], 11//4)-1)*last(exponential(3)) <
            6*first(exponential(-72*delta))
    gaps
end
