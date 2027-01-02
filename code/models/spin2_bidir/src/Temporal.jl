# The scalar step uses the physical (thermal) Hamiltonian at fixed length.
include(joinpath(Spatial.HalfChain.SPIN2, "scripts", "paper_v", "trials", "run.jl"))

const TIME_FORMAT = "spin-2 thermal trial v1"

# A power and its first derivative at zero in the direction H.
function dual_power(M, H, n)
    @assert n > 0
    P = PaperVTrials
    n == 1 && return M, H
    x, y = dual_power(M, H, n÷2)
    a, b = x*x, P.add([x*y, y*x])
    iseven(n) && return a, b
    return a*M, P.add([a*H, b*M])
end

# Ordered pairs split into disjoint bonds, one repeated bond, and
# overlapping bonds. The two connected coefficients include a 1/2!.
function thermal_moments(B, n)
    P = PaperVTrials
    M, H = B[0, 0], B[1, 1]
    x, y = dual_power(M, H, n-3)
    w = x*M
    function pair(a, b, k = 1)
        z, e = P.pairing(a, b)
        return k*z, k*e//P.ONE
    end
    return [pair(w, M*M), pair(w, H, n),
            pair(y, H, n).+pair(w, B[1, 2], 2n).+pair(x, B[2, 2], 2n)]
end

function singlet_bounds(n, m, X; order = 2)
    @assert order in (2, 6) && n >= 2order+2 && iseven(n)
    P = PaperVTrials
    medium = n == 54
    if medium
        @assert order == 6
        P.check_op(m, X, n)
    end
    U = P.clusters(m, X, order)
    moments = fill((zero(RationalBig), zero(RationalBig)), order+1)
    for j in 0:(2length(m)-2)
        B = Dict(k => P.channel(m, j, v, k[2]) for (k, v) in U)
        vals = if medium
            P.medium_moments(m, j, B, n)
        elseif order == 2
            thermal_moments(B, n)
        else
            P.short_moments(B, n)
        end
        for i in eachindex(moments)
            moments[i] = moments[i] .+ (2j+1) .* vals[i]
        end
    end
    _, e, r, v = P.filter_trial(moments, n, order÷2-1, medium)
    @assert v >= 0
    return (e-r+n*SHIFT, e+r+n*SHIFT, v)
end

# Only store entries at the prescribed charge. Sector ordering and
# phase conventions agree with FiniteSpectra.read_trial.
function charged_trial(n, k, trial)
    @assert k in (0, 1, n+1) && iseven(n)
    @assert length(trial) == 4
    m, p, a, b = trial
    m = parse.(Int, m)
    @assert 1 <= length(m) <= 64 && all(x -> abs(x) <= 32, m)
    charge = m .- transpose(m)
    sectors = Dict(q => findall(==(q), charge) for q in unique(charge))
    function unpack(y, r)
        coef = parse.(Int, y)
        @assert all(z -> -(1<<53) < z < 1<<53, coef)
        mats = [zeros(size(charge)) for _ in 1:5]
        pos = 0
        for i in 1:5, id in get(sectors, i-3+r, CartesianIndex{2}[])
            pos += 1
            mats[i][id] = coef[pos]*2.0^-44
        end
        @assert pos == length(coef)
        return mats
    end
    base = k == 0 ? 3 : 2
    P, A, B = unpack(p, 0), unpack(a, 1), unpack(b, k == 0 ? 2 : 1)
    mat = k == 0 ? hcat(P, A, B) : hcat(complex.(P), A .+ im .* B)
    return FiniteSpectra.Trial(n, k, base, sectors, mat)
end

function time_inputs(t)
    @assert length(t) == 7
    n, order, mult, coeff, q, a, b = t
    n, order = parse(Int, n), parse(Int, order)
    m = parse.(Int, mult)
    @assert n in (16, 24, 36) && order in (2, 6)
    @assert 3 <= length(m) <= 6 && all(x -> 1 <= x <= 8, m)
    @assert sum((2j-1)*y for (j, y) in enumerate(m)) <= 121
    X = PaperVTrials.trial(m, parse.(Int, coeff))
    charged = [charged_trial(n, k, v) for (k, v) in zip((0, n+1, 1), (q, a, b))]
    return (; n, order, m, X, charged)
end

function measure_time(t)
    (; n, order, m, X, charged) = time_inputs(t)
    s = singlet_bounds(n, m, X; order)
    upper = [last(FiniteSpectra.trial_interval(g))+n*SHIFT for g in charged]
    return [s..., upper...]
end

function time_comparison(n, bounds)
    i = only(i for i in 2:length(Scalar.PATH) if
             Scalar.PATH[i-1][1] == n == Scalar.PATH[i][1])
    _, b, _, incoming = Scalar.PATH[i-1]
    _, c, _, target = Scalar.PATH[i]
    total = n == 16 ? RationalBig(28097//10000) : incoming
    v = thermal(total, b, c, bounds)
    return (; n, b, c, total, target, coupled = v.coupled)
end

"""Measure the singlet and three charged trials, then store a conditional thermal step."""
function save_time(path, t)
    n = time_inputs(t).n
    x = measure_time(t)
    bounds = [round_down(x[1], 10^8)-DELTA; round_up.(x[2:end], 10^8).+DELTA]
    step = time_comparison(n, bounds)
    config = Dict("n" => string(n), "shift" => string(SHIFT))
    meta = study_metadata(config)
    data = Dict("format" => TIME_FORMAT, "metadata" => meta, "trial" => t,
                "payload_sha256" => bytes2hex(sha256(JSON3.write(t))),
                "bounds" => string.(bounds), "coupled_upper" => string(step.coupled))
    write_result(path, data)
    return step
end

"""Replay a thermal comparison, optionally including all matrix product contractions."""
function check_time(path, n; full = false)
    data = read_result(path)
    meta = data["metadata"]
    @assert data["format"] == TIME_FORMAT && meta["certified"] === false
    @assert meta["config"] == Dict("n" => string(n), "shift" => string(SHIFT))
    verify_model_metadata(meta, ROOT; dirs = DIRS, files = FILES)
    t = data["trial"]
    @assert time_inputs(t).n == n
    @assert data["payload_sha256"] == bytes2hex(sha256(JSON3.write(t)))
    bounds = parse_rational.(data["bounds"])
    @assert length(bounds) == 6
    step = time_comparison(n, bounds)
    @assert step.coupled == parse_rational(data["coupled_upper"])
    if full
        x = measure_time(t)
        @assert first(bounds) <= first(x) && all(x[2:end] .<= bounds[2:end])
    end
    return step
end
